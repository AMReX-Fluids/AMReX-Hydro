// The surface tension: ComputeCurvature, ComputeSurfaceForce

#include "test_util.H"

#include <hydro_plic_curvature_K.H>
#include <hydro_plic_surface_tension.H>

#include <AMReX_MultiFabUtil.H>
#include <AMReX_Print.H>

#include <limits>
#include <utility>

namespace plic_test {

namespace {

using Faces = Array<MultiFab, AMREX_SPACEDIM>;

constexpr Real radius = 0.2_rt;

using Point = GpuArray<Real, 3>;

// Off the symmetry points of the grid
constexpr Point drop_center{0.51_rt, 0.493_rt, 0.487_rt};

//! The drop of center c and radius r, or the ring between it and the radius r_inner
void fill_drop (MultiFab& F, Geometry const& geom, Point const& c, Real r = radius, Real r_inner = -1.0_rt)
{
    const auto gd = geom.data();
    auto const& F_ma = F.arrays();
    ParallelFor(F, F.nGrowVect(), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        F_ma[box_no](i, j, k) = PLIC::smooth_cell_fraction(i, j, k, gd,
            [=] (Real x, Real y, Real z) noexcept {
                amrex::ignore_unused(z);
                const Real d = std::sqrt(AMREX_D_TERM((x - c[0]) * (x - c[0]), + (y - c[1]) * (y - c[1]),
                                                      + (z - c[2]) * (z - c[2])));
                return amrex::min(r - d, d - r_inner);
            }, 4);
    });
    Gpu::streamSynchronize();
}

//! F = f(i, j, k), periodic over n cells. f is a device lambda.
template <typename Fn>
void fill_cells (MultiFab& F, int n, Fn const& f)
{
    auto const& F_ma = F.arrays();
    ParallelFor(F, F.nGrowVect(), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        F_ma[box_no](i, j, k) = f((i + n) % n, (j + n) % n, (k + n) % n);
    });
    Gpu::streamSynchronize();
}

Faces make_faces (BoxArray const& ba, DistributionMapping const& dm)
{
    Faces f;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        f[dir].define(convert(ba, IntVect::TheDimensionVector(dir)), dm, 1, 0);
    }
    return f;
}

//! A level of n^dim cells with sigma = 1, and F and kappa to fill
struct Level {
    Geometry geom;
    BoxArray ba;
    DistributionMapping dm;
    MultiFab F, kappa, sigma;

    Level (int n, IntVect const& periodic, int max_size)
        : geom(unit_geometry(n, periodic)), ba(geom.Domain())
    {
        ba.maxSize(max_size);
        dm.define(ba);
        F.define(ba, dm, 1, PLIC::nGrowCurvature());
        kappa.define(ba, dm, 1, 1);
        sigma.define(ba, dm, 1, 1);
        sigma.setVal(1.0_rt);
    }
};

const Real exact_curvature = static_cast<Real>(AMREX_SPACEDIM - 1) / radius;

// The mean and the largest relative error of the curvature over the mixed cells of region
std::pair<Real, Real> curvature_error (Level const& l, Box const& region)
{
    const Real exact = exact_curvature;
    auto const& F_ma = l.F.const_arrays();
    auto const& K_ma = l.kappa.const_arrays();
    auto r = ParReduce(TypeList<ReduceOpSum, ReduceOpSum, ReduceOpMax>{}, TypeList<Real, Real, Real>{}, l.F, IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<Real, Real, Real>
        {
            if (!region.contains(i, j, k) || !PLIC::is_mixed(F_ma[box_no](i, j, k))) {
                return {0.0_rt, 0.0_rt, 0.0_rt};
            }
            const Real e = nan_as_max(std::abs(K_ma[box_no](i, j, k) / exact - 1.0_rt));
            return {e, 1.0_rt, e};
        });
    Real sum[2] = {amrex::get<0>(r), amrex::get<1>(r)};
    Real emax = amrex::get<2>(r);
    ParallelDescriptor::ReduceRealSum(sum, 2);
    ParallelDescriptor::ReduceRealMax(emax);
    return {sum[0] / sum[1], emax};
}

Real curvature_error (int n)
{
    Level l(n, IntVect(1), 16);
    fill_drop(l.F, l.geom, drop_center);
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom, uniform_bc(BCType::int_dir));
    return curvature_error(l, l.geom.Domain()).first;
}

void check_curvature ()
{
    const Real e1 = curvature_error(32);
    const Real e2 = curvature_error(64);
    const Real order = std::log2(e1 / e2);
    Print() << "  curvature of a drop: mean relative error " << e1 << ", " << e2 << ", order " << order << "\n";
    check(e2 < 0.02_rt && order > 1.5_rt, "the curvature of a drop converges at second order");
}

// A ripple of a plane increases its area, so its curvature must work against it: sum(kappa dF) > 0, or the
// surface tension drives the ripple. The planes include those along the diagonals, where the interface of
// a neighbor column lies the furthest away.
void check_ripples ()
{
    constexpr int n = 24;
    constexpr int nq = 4;
    constexpr Real amplitude = 1.0e-3_rt;
    const Point normals[] = {{0.0_rt, 0.0_rt, 1.0_rt}, {1.0_rt, 0.0_rt, 0.0_rt}, {1.0_rt, 0.35_rt, 0.2_rt},
                             {1.0_rt, 1.0_rt, 0.0_rt}, {1.0_rt, 0.9_rt, 0.8_rt}, {1.0_rt, 1.0_rt, 1.0_rt},
                             {1.0_rt, 0.7_rt, 0.45_rt}};
    Level l(n, IntVect(1), n);
    MultiFab dF(l.ba, l.dm, 1, l.F.nGrow());
    Box region = l.geom.Domain();
    region.grow(-n / 4);
    for (auto const& m : normals) {
#if (AMREX_SPACEDIM == 2)
        if (m[2] == 1.0_rt && m[0] != 1.0_rt) {
            continue;
        }
#endif
        const auto gd = l.geom.data();
        Real worst = std::numeric_limits<Real>::max();
        for (int q = 1; q < AMREX_D_TERM((nq + 1), * (nq + 1), * (nq + 1)); ++q) {
            const int qx = q % (nq + 1);
            const int qy = (q / (nq + 1)) % (nq + 1);
            const int qz = q / ((nq + 1) * (nq + 1));
            const Real a = static_cast<Real>(M_PI) / nq;
            const Point w{a * static_cast<Real>(qx), a * static_cast<Real>(qy), a * static_cast<Real>(qz)};
            auto const& F_ma = l.F.arrays();
            auto const& d_ma = dF.arrays();
            ParallelFor(l.F, l.F.nGrowVect(), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
                const Real F0 = PLIC::smooth_cell_fraction(i, j, k, gd, [=] (Real x, Real y, Real z) noexcept {
                    amrex::ignore_unused(z);
                    return -(AMREX_D_TERM(m[0] * (x - 0.507_rt), + m[1] * (y - 0.493_rt), + m[2] * (z - 0.499_rt)));
                }, 1);
                const Real phase = 0.3_rt + w[0] * static_cast<Real>(i) + w[1] * static_cast<Real>(j)
                                   + w[2] * static_cast<Real>(k);
                // Within the bounds of F, and of the cells that end the columns
                const Real room = amrex::min(F0, 1.0_rt - F0);
                const Real d = (room > 2.0_rt * amplitude) ? amplitude * std::cos(phase) : 0.0_rt;
                d_ma[box_no](i, j, k) = region.contains(i, j, k) ? d : 0.0_rt;
                F_ma[box_no](i, j, k) = F0 + d_ma[box_no](i, j, k);
            });
            Gpu::streamSynchronize();
            PLIC::ComputeCurvature(l.kappa, l.F, l.geom, uniform_bc(BCType::int_dir));
            const Real d2 = MultiFab::Dot(dF, 0, 1, 0);
            const Real work = MultiFab::Dot(l.kappa, 0, dF, 0, 1, 0) * l.geom.CellSize(0);
            worst = amrex::min(worst, work / d2);
        }
        Print() << "  ripples of the plane (" << m[0] << ", " << m[1] << ", " << m[2] << "): least work " << worst << "\n";
        check(worst > 0.0_rt, "the surface tension opposes the ripples of a plane");
    }
}

// A height column that crosses the interface more than once is not a height: a flat interface below a
// sliver of liquid in the gas has no curvature from the heights, nor a height point, in that column
void check_sliver ()
{
    const Box bx(IntVect(-PLIC::hf_half), IntVect(PLIC::hf_half));
    FArrayBox fab(bx, 1, The_Pinned_Arena());
    auto const& F = fab.array();
    for (const Real sliver : {0.0_rt, 0.4_rt}) {
        LoopOnCpu(bx, [&] (int i, int j, int k) noexcept {
            F(i, j, k) = (j < 0) ? 1.0_rt : ((j == 0) ? 0.5_rt : 0.0_rt);
        });
        fab(IntVect(AMREX_D_DECL(0, 2, 0))) = sliver;
        Real kappa = 0.0_rt, z = 0.0_rt, s = 0.0_rt;
        const bool curv = PLIC::height_curvature(0, 0, 0, 1, fab.const_array(), bx, 1.0_rt, kappa);
        const bool point = PLIC::height_point(0, 0, 0, 1, fab.const_array(), bx, z, s);
        if (sliver > 0.0_rt) {
            check(!curv && !point, "a column with a sliver of liquid above the interface is not a height");
        } else {
            check(curv && point && std::abs(kappa) < roundoff_tol && std::abs(z) < roundoff_tol,
                  "the heights of a flat interface");
        }
    }
}

// A drop on the low x wall, at 90 degrees or not: the cells next to the wall have the curvature of those
// inside, not of the ghost cells extended from the planes. With a symmetry plane they have their own.
void check_wall_curvature ()
{
    constexpr int n = 64;
    for (const Real offset : {0.0_rt, 0.4_rt, -0.4_rt}) {
        Level l(n, IntVect(0), 16);
        fill_drop(l.F, l.geom, {offset * radius, drop_center[1], drop_center[2]});
        const BCRec bc = uniform_bc(BCType::foextrap);
        PLIC::FillWallGhosts(l.F, l.geom, bc, "myc_height");
        PLIC::ComputeCurvature(l.kappa, l.F, l.geom, bc);
        Box layer = l.geom.Domain();
        layer.setBig(0, layer.smallEnd(0));
        const Real e = curvature_error(l, layer).second;
        Print() << "  curvature next to a wall, drop center at " << offset << " R: largest relative error " << e << "\n";
        check(e < 0.15_rt, "the curvature next to a wall");
        if (offset == 0.0_rt) {
            fill_drop(l.F, l.geom, {0.0_rt, drop_center[1], drop_center[2]});
            PLIC::ComputeCurvature(l.kappa, l.F, l.geom, uniform_bc(BCType::reflect_even));
            check(curvature_error(l, layer).second < 0.05_rt, "the curvature next to a symmetry plane");
        }
    }
}

// The curvature of small drops near a wall does not depend on the boxes
void check_curvature_layout ()
{
    constexpr int n = 32;
    Real err = 0.0_rt;
    for (int t = 0; t < 12; ++t) {
        const Real r = (1.5_rt + 0.4_rt * static_cast<Real>(t)) / n;
        const Point c{(0.3_rt * static_cast<Real>(t % 5) + 0.2_rt) / n + 0.5_rt * r,
                      0.5_rt + 0.07_rt * static_cast<Real>(t % 7) / n, 0.5_rt + 0.11_rt * static_cast<Real>(t % 4) / n};
        MultiFab ref;
        for (const int max_size : {n, 8}) {
            Level l(n, IntVect(0), max_size);
            fill_drop(l.F, l.geom, c, r);
            const BCRec bc = uniform_bc(BCType::foextrap);
            PLIC::FillWallGhosts(l.F, l.geom, bc, "myc_height");
            PLIC::ComputeCurvature(l.kappa, l.F, l.geom, bc);
            if (max_size == n) {
                ref = std::move(l.kappa);
            } else {
                MultiFab one(l.ba, l.dm, 1, 0);
                one.ParallelCopy(ref);
                MultiFab::Subtract(one, l.kappa, 0, 0, 1, 0);
                err = amrex::max(err, one.norm0() / static_cast<Real>(n));
            }
        }
    }
    check(err < roundoff_tol, "the curvature near a wall does not depend on the boxes");
}

// A flat film has no curvature, whether one or two cells thick, and a structure of one cell a bounded one
void check_thin ()
{
    constexpr int n = 16;
    Level l(n, IntVect(1), 8);
    const BCRec bc = uniform_bc(BCType::int_dir);
    for (const Real f : {0.3_rt, 0.5_rt, 0.9_rt, 1.0_rt}) {
        for (const bool gas : {false, true}) {
            fill_cells(l.F, n, [=] AMREX_GPU_DEVICE (int, int j, int) noexcept -> Real {
                const Real v = (j == 8) ? f : 0.0_rt;
                return gas ? 1.0_rt - v : v;
            });
            PLIC::ComputeCurvature(l.kappa, l.F, l.geom, bc);
            check(l.kappa.norm0() < roundoff_tol * n, "a flat film one cell thick has no curvature");
        }
    }
    fill_cells(l.F, n, [=] AMREX_GPU_DEVICE (int, int j, int) noexcept -> Real {
        return (j == 8 || j == 9) ? 0.4_rt : 0.0_rt;
    });
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom, bc);
    const Box film(IntVect(AMREX_D_DECL(0, 8, 0)), IntVect(AMREX_D_DECL(n - 1, 9, n - 1)));
    check(max_abs(l.kappa, [=] (Box const& valid, Box const&) { return Vector<Box>{valid & film}; }) < roundoff_tol * n,
          "a flat film two cells thick has no curvature");
    fill_cells(l.F, n, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> Real {
        amrex::ignore_unused(k);
        return (AMREX_D_TERM(i == 8, && j == 8, && k == 8)) ? 0.6_rt : 0.0_rt;
    });
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom, bc);
    check(std::abs(l.kappa.max(0) - static_cast<Real>((AMREX_SPACEDIM - 1) * n)) < roundoff_tol * n &&
              l.kappa.min(0) >= -roundoff_tol * n,
          "a drop of one cell has the largest curvature of the grid");
}

// Under a reflection and an exchange of axes, the curvature of a drop, and of a ring thinner than a
// cell, stays the same: no direction of the grid is preferred
void check_symmetry ()
{
    constexpr int n = 32;
    Level l(n, IntVect(1), n);
    for (const Real thickness : {0.0_rt, 0.7_rt, 1.5_rt}) {
        for (const Real rcells : {1.3_rt, 2.6_rt, 6.2_rt, 11.4_rt}) {
            const Real r = rcells / static_cast<Real>(n);
            const Real r_inner = (thickness > 0.0_rt) ? r - thickness / static_cast<Real>(n) : -1.0_rt;
            fill_drop(l.F, l.geom, {0.5_rt, 0.5_rt, 0.5_rt}, r, r_inner);
            PLIC::ComputeCurvature(l.kappa, l.F, l.geom, uniform_bc(BCType::int_dir));
            for (Symmetry const& sym : symmetries) {
                const Real err = max_over(l.kappa, valid_only,
                    [=] AMREX_GPU_DEVICE (Array4<Real const> const& a, int i, int j, int k) noexcept -> Real {
                        const IntVect iv(AMREX_D_DECL(i, j, k));
                        return std::abs(a(i, j, k) - a(sym.cell(iv, n))) / static_cast<Real>(n);
                    });
                check(err < 1.0e3_rt * roundoff_tol, "the curvature is the same after " + std::string(sym.name) + ": radius "
                          + std::to_string(rcells) + ", thickness " + std::to_string(thickness) + " cells (0: a drop)");
            }
        }
    }
}

// With a uniform curvature the force is the gradient of sigma kappa F: the projection leaves nothing
void check_balance ()
{
    Level l(32, IntVect(0), 16);
    fill_drop(l.F, l.geom, drop_center);
    l.kappa.setVal(5.0_rt);
    Faces force = make_faces(l.ba, l.dm);
    PLIC::ComputeSurfaceForce(GetArrOfPtrs(force), l.F, l.kappa, l.sigma, l.geom);
    Real err = 0.0_rt;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        const IntVect e = IntVect::TheDimensionVector(dir);
        const Real c = 5.0_rt * l.geom.InvCellSize(dir);
        auto const& F_ma = l.F.const_arrays();
        auto const& f_ma = force[dir].arrays();
        ParallelFor(force[dir], [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
            const IntVect iv(AMREX_D_DECL(i, j, k));
            f_ma[box_no](i, j, k) -= c * (F_ma[box_no](iv) - F_ma[box_no](iv - e));
        });
        Gpu::streamSynchronize();
        err = amrex::max(err, force[dir].norm0());
    }
    check(err < roundoff_tol * 5.0_rt * l.geom.InvCellSize(0), "a uniform curvature gives a gradient force");

    l.sigma.setVal(0.0_rt);
    PLIC::ComputeSurfaceForce(GetArrOfPtrs(force), l.F, l.kappa, l.sigma, l.geom);
    err = 0.0_rt;
    for (auto const& f : force) { err = amrex::max(err, f.norm0()); }
    check(err == 0.0_rt, "no force where sigma is zero");
}

// Net force on a drop with sigma linear in x, relative to that of the Marangoni term alone: zero, as
// the surface tension of a closed interface is an internal force
Real marangoni_net_force (int n)
{
    Level l(n, IntVect(0), 16);
    fill_drop(l.F, l.geom, drop_center);
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom, uniform_bc(BCType::foextrap));
    constexpr Real slope = 0.5_rt;
    const auto gd = l.geom.data();
    auto const& s_ma = l.sigma.arrays();
    ParallelFor(l.sigma, IntVect(1), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        s_ma[box_no](i, j, k) = 1.0_rt + slope * (static_cast<Real>(i) + 0.5_rt) * gd.CellSize(0);
    });
    Gpu::streamSynchronize();
    Faces force = make_faces(l.ba, l.dm);
    PLIC::ComputeSurfaceForce(GetArrOfPtrs(force), l.F, l.kappa, l.sigma, l.geom);
    const Real dv = AMREX_D_TERM(gd.CellSize(0), * gd.CellSize(1), * gd.CellSize(2));
    // The mean of (I - nn)_xx over the circle or sphere, times its area
    const Real pi = Math::pi<Real>();
    const Real exact = slope * ((AMREX_SPACEDIM == 2) ? pi * radius : 8.0_rt / 3.0_rt * pi * radius * radius);
    return std::abs(force[0].sum_unique(0, false, l.geom.periodicity())) * dv / exact;
}

// The Marangoni force of a planar interface normal to x, with sigma linear in y and off beyond a row: the
// same on every row that has a surface tension
void check_marangoni_edge ()
{
    constexpr int n = 16;
    Level l(n, IntVect(0), 8);
    fill_plane(l.F, l.geom, Plane{{AMREX_D_DECL(1.0_rt, 0.0_rt, 0.0_rt)}, 0.53_rt}, IntVect(0));
    l.kappa.setVal(0.0_rt);
    auto const& s_ma = l.sigma.arrays();
    ParallelFor(l.sigma, IntVect(1), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        s_ma[box_no](i, j, k) = (j < 11) ? 1.0_rt + 0.1_rt * static_cast<Real>(j) : 0.0_rt;
    });
    Gpu::streamSynchronize();
    Faces force = make_faces(l.ba, l.dm);
    PLIC::ComputeSurfaceForce(GetArrOfPtrs(force), l.F, l.kappa, l.sigma, l.geom);
    // grad_s(sigma) |grad F| on the y-faces: the sum over x of |grad F| is 1 / dx
    const Real dxinv = l.geom.InvCellSize(0);
    const Real exact = 0.1_rt * dxinv * dxinv;
    Real err = 0.0_rt;
    // On one box, as the boxes share faces
    const Box faces = surroundingNodes(l.geom.Domain(), 1);
    MultiFab one(BoxArray(faces), DistributionMapping(Vector<int>{0}), 1, 0);
    one.ParallelCopy(force[1]);
    const auto row = sumToLine(one, 0, 1, faces, 1);
    const Real nz = static_cast<Real>(faces.numPts()) / static_cast<Real>(n * (n + 1));
    for (int j = 1; j < n; ++j) {
        err = amrex::max(err, std::abs(row[j] / nz - ((j < 11) ? exact : 0.0_rt)) / exact);
    }
    // The interface has no gradient of sigma across it, so no force along x
    err = amrex::max(err, force[0].norm0() / exact);
    check(err < 100.0_rt * roundoff_tol, "the Marangoni force next to cells without surface tension");
}

void check_marangoni ()
{
    const Real e1 = marangoni_net_force(32);
    const Real e2 = marangoni_net_force(64);
    Print() << "  net force on a drop with a gradient of sigma: " << e1 << ", " << e2 << " of the Marangoni force\n";
    check(e2 < 0.02_rt && e2 < 0.5_rt * e1, "the forces normal and along the interface cancel over a drop");
}

} // namespace

void check_surface_tension ()
{
    check_sliver();
    check_curvature();
    check_ripples();
    check_wall_curvature();
    check_curvature_layout();
    check_thin();
    check_symmetry();
    check_balance();
    check_marangoni();
    check_marangoni_edge();
}

} // namespace plic_test
