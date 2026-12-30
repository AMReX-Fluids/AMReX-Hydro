// The surface tension: ComputeCurvature, ComputeSurfaceForce

#include "test_util.H"

#include <hydro_plic_curvature_K.H>
#include <hydro_plic_surface_tension.H>

#include <AMReX_MultiFabUtil.H>
#include <AMReX_Print.H>

namespace plic_test {

namespace {

using Faces = Array<MultiFab, AMREX_SPACEDIM>;

constexpr Real radius = 0.2_rt;

// A drop off the symmetry points of the grid
void fill_drop (MultiFab& F, Geometry const& geom)
{
    const auto gd = geom.data();
    auto const& F_ma = F.arrays();
    ParallelFor(F, F.nGrowVect(), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        F_ma[box_no](i, j, k) = PLIC::smooth_cell_fraction(i, j, k, gd,
            [=] (Real x, Real y, Real z) noexcept {
                amrex::ignore_unused(z);
                return radius - std::sqrt(AMREX_D_TERM((x - 0.51_rt) * (x - 0.51_rt),
                                                       + (y - 0.493_rt) * (y - 0.493_rt),
                                                       + (z - 0.487_rt) * (z - 0.487_rt)));
            }, 4);
    });
    Gpu::streamSynchronize();
}

Faces make_faces (BoxArray const& ba, DistributionMapping const& dm, int ngrow, Real val = 0.0_rt)
{
    Faces f;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        f[dir].define(convert(ba, IntVect::TheDimensionVector(dir)), dm, 1, ngrow);
        f[dir].setVal(val);
    }
    return f;
}

Real max_abs (Faces const& u)
{
    Real m = 0.0_rt;
    for (auto const& f : u) { m = amrex::max(m, f.norm0()); }
    return m;
}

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
        fill_drop(F, geom);
    }
};

// Mean relative error of the curvature over the mixed cells
Real curvature_error (int n)
{
    Level l(n, IntVect(1), 16);
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom);
    const Real exact = static_cast<Real>(AMREX_SPACEDIM - 1) / radius;
    auto const& F_ma = l.F.const_arrays();
    auto const& K_ma = l.kappa.const_arrays();
    auto r = ParReduce(TypeList<ReduceOpSum, ReduceOpSum>{}, TypeList<Real, Real>{}, l.F, IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<Real, Real>
        {
            if (!PLIC::is_mixed(F_ma[box_no](i, j, k))) {
                return {0.0_rt, 0.0_rt};
            }
            return {std::abs(K_ma[box_no](i, j, k) / exact - 1.0_rt), 1.0_rt};
        });
    Real sum[2] = {amrex::get<0>(r), amrex::get<1>(r)};
    ParallelDescriptor::ReduceRealSum(sum, 2);
    return sum[0] / sum[1];
}

void check_curvature ()
{
    const Real e1 = curvature_error(32);
    const Real e2 = curvature_error(64);
    const Real order = std::log2(e1 / e2);
    Print() << "  curvature of a drop: mean relative error " << e1 << ", " << e2 << ", order " << order << "\n";
    check(e2 < 0.02_rt && order > 1.5_rt, "the curvature of a drop converges at second order");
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
        const bool curv = PLIC::height_curvature(0, 0, 0, 1, fab.const_array(), 1.0_rt, kappa);
        const bool point = PLIC::height_point(0, 0, 0, 1, fab.const_array(), z, s);
        if (sliver > 0.0_rt) {
            check(!curv && !point, "a column with a sliver of liquid above the interface is not a height");
        } else {
            check(curv && point && std::abs(kappa) < roundoff_tol && std::abs(z) < roundoff_tol,
                  "the heights of a flat interface");
        }
    }
}

// With a uniform curvature the force is the gradient of sigma kappa F: the projection leaves nothing
void check_balance ()
{
    Level l(32, IntVect(0), 16);
    l.kappa.setVal(5.0_rt);
    Faces force = make_faces(l.ba, l.dm, 0);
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
    check(max_abs(force) == 0.0_rt, "no force where sigma is zero");
}

// Net force on a drop with sigma linear in x, relative to that of the Marangoni term alone: zero, as
// the surface tension of a closed interface is an internal force
Real marangoni_net_force (int n)
{
    Level l(n, IntVect(0), 16);
    PLIC::ComputeCurvature(l.kappa, l.F, l.geom);
    constexpr Real slope = 0.5_rt;
    const auto gd = l.geom.data();
    auto const& s_ma = l.sigma.arrays();
    ParallelFor(l.sigma, IntVect(1), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        s_ma[box_no](i, j, k) = 1.0_rt + slope * (static_cast<Real>(i) + 0.5_rt) * gd.CellSize(0);
    });
    Gpu::streamSynchronize();
    Faces force = make_faces(l.ba, l.dm, 0);
    PLIC::ComputeSurfaceForce(GetArrOfPtrs(force), l.F, l.kappa, l.sigma, l.geom);
    const Real dv = AMREX_D_TERM(gd.CellSize(0), * gd.CellSize(1), * gd.CellSize(2));
    // The mean of (I - nn)_xx over the circle or sphere, times its area
    const Real pi = Math::pi<Real>();
    const Real exact = slope * ((AMREX_SPACEDIM == 2) ? pi * radius : 8.0_rt / 3.0_rt * pi * radius * radius);
    return std::abs(force[0].sum_unique(0, false, l.geom.periodicity())) * dv / exact;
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
    check_balance();
    check_marangoni();
}

} // namespace plic_test
