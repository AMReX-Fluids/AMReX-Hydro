/**
 * \file hydro_plic_surface_tension.cpp
 * \addtogroup PLIC
 *  @{
 */

#include <hydro_plic_curvature_K.H>
#include <hydro_plic_surface_tension.H>

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>

using namespace amrex;

namespace PLIC {

namespace {

// Surface tension coefficient of the face between cells a and b: none if either has none
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
face_sigma (Array4<Real const> const& sigma, IntVect const& a, IntVect const& b) noexcept
{
    const Real sa = sigma(a);
    const Real sb = sigma(b);
    return (sa == 0.0_rt || sb == 0.0_rt) ? 0.0_rt : 0.5_rt * (sa + sb);
}

// The Marangoni force on the face of cell iv normal to dir, for a face with a surface tension: the
// component along dir of grad_s(sigma) |grad F|, with grad_s the gradient along the interface. The
// differences of sigma along the face are one-sided next to a cell that has none.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
marangoni_force (Array4<Real const> const& F, Array4<Real const> const& sigma, IntVect const& iv, int dir,
                 GpuArray<Real, AMREX_SPACEDIM> const& dxinv) noexcept
{
    const IntVect ivm = iv - IntVect::TheDimensionVector(dir);
    const Real F_n = dxinv[dir] * (F(iv) - F(ivm));
    // The derivative of F along direction d of the face
    const auto F_t = [&] (int d) {
        const IntVect e = IntVect::TheDimensionVector(d);
        return dxinv[d] * (0.25_rt * (F(iv + e) - F(iv - e) + F(ivm + e) - F(ivm - e)));
    };
    Real g2 = 0.0_rt;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const Real g = (d == dir) ? F_n : F_t(d);
        g2 += g * g;
    }
    const Real gn = std::sqrt(g2);
    if (gn <= pure_tol * dxinv[dir]) {
        return 0.0_rt;
    }
    const Real s_n = dxinv[dir] * (sigma(iv) - sigma(ivm));
    Real gs_g = s_n * F_n;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (d == dir) {
            continue;
        }
        const IntVect e = IntVect::TheDimensionVector(d);
        Real sum = 0.0_rt;
        int n = 0;
        const IntVect cells[2] = {ivm, iv};
        for (auto const& c : cells) {
            const Real sp = sigma(c + e);
            const Real sm = sigma(c - e);
            const int np = static_cast<int>(sp != 0.0_rt);
            const int nm = static_cast<int>(sm != 0.0_rt);
            if (np + nm > 0) {
                sum += ((np ? sp : sigma(c)) - (nm ? sm : sigma(c))) / static_cast<Real>(np + nm);
                ++n;
            }
        }
        if (n > 0) {
            gs_g += F_t(d) * dxinv[d] * sum / static_cast<Real>(n);
        }
    }
    return gn * (s_n - gs_g * F_n / g2);
}

// The kind of the curvature that ComputeCurvature finds in a cell by itself, 0 away from the interface
constexpr Real from_heights = 1.0_rt;
constexpr Real from_thin = 2.0_rt;   // a structure one cell thick
constexpr Real unresolved = -1.0_rt; // none

// The mean of the curvatures K (component 0, of the kind in component 1) of the cells within r cells of
// (i,j,k), but not within r - 1, where the caller found none: of the height-function curvatures of the
// cells whose interface faces the same way as its own, of normal m, and next to a pure cell of those of
// the thin structures too
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
neighbor_curvature (int i, int j, int k, int r, Array4<Real const> const& F, Array4<Real const> const& K,
                    Real const (&m)[3], Real& kappa) noexcept
{
    const bool pure = !is_mixed(F(i, j, k));
    const bool any_side = (m[0] == 0.0_rt && m[1] == 0.0_rt && m[2] == 0.0_rt);
    const auto counts = [&] (int ii, int jj, int kk) {
        const Real kind = K(ii, jj, kk, 1);
        if (kind != from_heights || any_side) {
            return kind == from_heights || (kind == from_thin && pure);
        }
        Real mn[3];
        myc_normal(ii, jj, kk, F, mn[0], mn[1], mn[2]);
        return m[0] * mn[0] + m[1] * mn[1] + m[2] * mn[2] > facing_tol;
    };
    Real sum = 0.0_rt;
    int n = 0;
    const int rk = (AMREX_SPACEDIM == 3) ? r : 0;
    for (int kk = k - rk; kk <= k + rk; ++kk) {
        for (int jj = j - r; jj <= j + r; ++jj) {
            for (int ii = i - r; ii <= i + r; ++ii) {
                const bool inner = amrex::max(std::abs(ii - i), std::abs(jj - j), std::abs(kk - k)) < r;
                if (!inner && K.contains(ii, jj, kk) && counts(ii, jj, kk)) {
                    sum += K(ii, jj, kk, 0);
                    ++n;
                }
            }
        }
    }
    if (n == 0) {
        return false;
    }
    kappa = sum / static_cast<Real>(n);
    return true;
}

// Whether mf has the boxes of F and ngrow ghost cells in every direction (nGrow() is that of the first)
bool matches (MultiFab const& mf, MultiFab const& F, int ngrow)
{
    return mf.boxArray() == F.boxArray() && mf.DistributionMap() == F.DistributionMap() &&
           mf.nGrowVect().allGE(IntVect(ngrow));
}

void check_cubic (Geometry const& geom)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        AMREX_D_TERM(true, && almostEqual(geom.CellSize(0), geom.CellSize(1), 10),
                     && almostEqual(geom.CellSize(0), geom.CellSize(2), 10)),
        "PLIC: the surface tension requires cubic cells");
}

} // namespace

int nGrowCurvature ()
{
    // The height columns of the second ghost layer, and the parabolic fits of the valid cells, which
    // read the planes of the first ghost layer
    return amrex::max(hf_half + hf_shift + 2, HeightFunctionMYC::stencil + 1);
}

void ComputeCurvature (MultiFab& kappa, MultiFab const& F, Geometry const& geom, BCRec const& bcrec)
{
    BL_PROFILE("PLIC::ComputeCurvature()");
    CheckMesh(F, geom);
    check_cubic(geom);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(F.nGrowVect().allGE(IntVect(nGrowCurvature())) && matches(kappa, F, 1),
                                     "PLIC::ComputeCurvature: kappa needs the boxes of F and 1 ghost cell, and F "
                                     "PLIC::nGrowCurvature() ghost cells");
    const Real dxinv = geom.InvCellSize(0);
    const Real kappa_max = static_cast<Real>(AMREX_SPACEDIM - 1) * dxinv;
    const Box data = DataBox(geom, bcrec);

    // The curvature that a cell has by itself (component 0) and its kind (1), in the valid cells and the
    // two ghost layers that the neighbor averages read. Computed there rather than exchanged: a cell
    // beyond the domain has no box to take it from.
    MultiFab khf(kappa.boxArray(), kappa.DistributionMap(), 2, 2);
    auto const& F_ma = F.const_arrays();
    auto const& khf_ma = khf.arrays();
    ParallelFor(khf, IntVect(2), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        auto const& Fa = F_ma[box_no];
        Real kap = 0.0_rt;
        Real kind = 0.0_rt;
        if (interface_band(i, j, k, Fa)) {
            if (cell_height_curvature(i, j, k, Fa, data, dxinv, kap)) {
                kind = from_heights;
            } else {
                const LineScan scan = scan_lines(i, j, k, Fa);
                kap = scan.thin ? thin_structure_curvature(scan) * dxinv : 0.0_rt;
                kind = scan.thin ? from_thin : unresolved;
            }
        }
        khf_ma[box_no](i, j, k, 0) = kap;
        khf_ma[box_no](i, j, k, 1) = kind;
    });
    Gpu::streamSynchronize();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(kappa, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& gbx = mfi.growntilebox(1);
        const Box& vbx = mfi.validbox();
        auto const& Fa = F.const_array(mfi);
        auto const& K = khf.const_array(mfi);
        auto const& kap_arr = kappa.array(mfi);
        ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real kap = K(i, j, k, 0);
            if (K(i, j, k, 1) == unresolved) {
                Real m[3];
                myc_normal(i, j, k, Fa, m[0], m[1], m[2]);
                // The fit comes first: the neighbors of a ripple of the grid scale have the opposite
                // curvature, and their average would drive it. Not next to a wall, where the fit has
                // points on one side only. It reads planes in the 3^dim stencil: valid cells only
                const auto fit = [&] () {
                    return vbx.contains(i, j, k) && parabolic_curvature(i, j, k, Fa, data, dxinv, kap);
                };
                const IntVect iv(AMREX_D_DECL(i, j, k));
                const bool inside = data.contains(amrex::grow(Box(iv, iv), 1));
                if (!(inside && fit()) &&
                    !neighbor_curvature(i, j, k, 1, Fa, K, m, kap) &&
                    !neighbor_curvature(i, j, k, 2, Fa, K, m, kap) &&
                    (inside || !fit()))
                {
                    kap = normal_divergence_curvature(i, j, k, Fa, dxinv);
                }
            }
            kap_arr(i, j, k) = Clamp(kap, -kappa_max, kappa_max);
        });
    }
    Gpu::streamSynchronize();
    kappa.FillBoundary(0, 1, IntVect(1), geom.periodicity());
}

void ComputeSurfaceForce (FacePtrs const& force, MultiFab const& F, MultiFab const& kappa,
                          MultiFab const& sigma, Geometry const& geom)
{
    BL_PROFILE("PLIC::ComputeSurfaceForce()");
    CheckMesh(F, geom);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(F.nGrowVect().allGE(IntVect(1)) && matches(kappa, F, 1) && matches(sigma, F, 1),
                                     "PLIC::ComputeSurfaceForce: F, kappa and sigma need the same boxes and 1 "
                                     "ghost cell");
    auto const& F_ma = F.const_arrays();
    auto const& kappa_ma = kappa.const_arrays();
    auto const& sigma_ma = sigma.const_arrays();
    const auto dxinv = geom.InvCellSizeArray();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        const IntVect ed = IntVect::TheDimensionVector(dir);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(force[dir]->boxArray() == convert(F.boxArray(), ed) &&
                                             force[dir]->DistributionMap() == F.DistributionMap(),
                                         "PLIC::ComputeSurfaceForce: the force must be on the faces of the boxes of F");
        auto const& force_ma = force[dir]->arrays();
        ParallelFor(*force[dir], [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            const IntVect iv(AMREX_D_DECL(i, j, k));
            const IntVect ivm = iv - ed;
            auto const& Fa = F_ma[box_no];
            auto const& K = kappa_ma[box_no];
            const bool mm = is_mixed(Fa(ivm));
            const bool mp = is_mixed(Fa(iv));
            const Real kf = (mm == mp) ? 0.5_rt * (K(ivm) + K(iv)) : (mm ? K(ivm) : K(iv));
            const Real sf = face_sigma(sigma_ma[box_no], ivm, iv);
            Real f = sf * dxinv[dir] * kf * (Fa(iv) - Fa(ivm));
            if (sf != 0.0_rt) {
                f += marangoni_force(Fa, sigma_ma[box_no], iv, dir, dxinv);
            }
            force_ma[box_no](iv) = f;
        });
    }
    Gpu::streamSynchronize();
}

} // namespace PLIC
/** @}*/
