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

// Gradient of F on the face of cell iv normal to dir, and its square norm
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
face_gradient (Array4<Real const> const& F, IntVect const& iv, int dir,
               GpuArray<Real, AMREX_SPACEDIM> const& dxinv, Real (&g)[AMREX_SPACEDIM]) noexcept
{
    const IntVect ivm = iv - IntVect::TheDimensionVector(dir);
    Real g2 = 0.0_rt;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const IntVect e = IntVect::TheDimensionVector(d);
        g[d] = dxinv[d] * ((d == dir) ? F(iv) - F(ivm)
                                      : 0.25_rt * (F(iv + e) - F(iv - e) + F(ivm + e) - F(ivm - e)));
        g2 += g[d] * g[d];
    }
    return g2;
}

// The same for sigma, without the differences with the cells that have none
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
face_sigma_gradient (Array4<Real const> const& sigma, IntVect const& iv, int dir,
                     GpuArray<Real, AMREX_SPACEDIM> const& dxinv, Real (&g)[AMREX_SPACEDIM]) noexcept
{
    const auto diff = [&] (IntVect const& a, IntVect const& b) {
        const Real sa = sigma(a);
        const Real sb = sigma(b);
        return (sa == 0.0_rt || sb == 0.0_rt) ? 0.0_rt : sa - sb;
    };
    const IntVect ivm = iv - IntVect::TheDimensionVector(dir);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const IntVect e = IntVect::TheDimensionVector(d);
        g[d] = dxinv[d] * ((d == dir) ? diff(iv, ivm) : 0.25_rt * (diff(iv + e, iv - e) + diff(ivm + e, ivm - e)));
    }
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
    // The height columns of the first ghost layer, and the parabolic fits of the valid cells, which
    // read the planes of the first ghost layer
    return HeightFunctionMYC::stencil + 1;
}

void ComputeCurvature (MultiFab& kappa, MultiFab const& F, Geometry const& geom)
{
    BL_PROFILE("PLIC::ComputeCurvature()");
    CheckMesh(F, geom);
    check_cubic(geom);
    AMREX_ALWAYS_ASSERT(F.nGrow() >= nGrowCurvature() && kappa.nGrow() >= 1);
    const Real dxinv = geom.InvCellSize(0);

    // Height-function curvature (component 0) and whether it is defined (1), in the valid and first
    // ghost cells, exchanged out to two ghost cells for the neighbor averages
    MultiFab khf(kappa.boxArray(), kappa.DistributionMap(), 2, 2);
    khf.setVal(0.0_rt);
    auto const& F_ma = F.const_arrays();
    auto const& khf_ma = khf.arrays();
    ParallelFor(khf, IntVect(1), [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept {
        auto const& Fa = F_ma[box_no];
        Real kap = 0.0_rt;
        const bool valid = interface_band(i, j, k, Fa) && cell_height_curvature(i, j, k, Fa, dxinv, kap);
        khf_ma[box_no](i, j, k, 0) = valid ? kap : 0.0_rt;
        khf_ma[box_no](i, j, k, 1) = valid ? 1.0_rt : 0.0_rt;
    });
    Gpu::streamSynchronize();
    khf.FillBoundary(geom.periodicity());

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
            if (!interface_band(i, j, k, Fa)) {
                kap_arr(i, j, k) = 0.0_rt;
                return;
            }
            if (K(i, j, k, 1) > 0.5_rt) {
                kap_arr(i, j, k) = K(i, j, k, 0);
                return;
            }
            // Average of the height-function curvatures within r cells
            const auto neighbor_average = [&] (int r, Real& avg) {
                Real sum = 0.0_rt;
                int n = 0;
#if AMREX_SPACEDIM == 3
                for (int kk = -r; kk <= r; ++kk) {
#else
                {
                    constexpr int kk = 0;
#endif
                    for (int jj = -r; jj <= r; ++jj) {
                        for (int ii = -r; ii <= r; ++ii) {
                            if (K.contains(i + ii, j + jj, k + kk) &&
                                K(i + ii, j + jj, k + kk, 1) > 0.5_rt)
                            {
                                sum += K(i + ii, j + jj, k + kk, 0);
                                ++n;
                            }
                        }
                    }
                }
                if (n == 0) {
                    return false;
                }
                avg = sum / static_cast<Real>(n);
                return true;
            };
            Real kap = 0.0_rt;
            // The fit reads planes in the 3^dim stencil: valid cells only
            if (!neighbor_average(1, kap) && !neighbor_average(2, kap) &&
                (!vbx.contains(i, j, k) || !parabolic_curvature(i, j, k, Fa, dxinv, kap)))
            {
                kap = normal_divergence_curvature(i, j, k, Fa, dxinv);
            }
            kap_arr(i, j, k) = kap;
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
    AMREX_ALWAYS_ASSERT(F.nGrow() >= 1 && kappa.nGrow() >= 1 && sigma.nGrow() >= 1);
    auto const& F_ma = F.const_arrays();
    auto const& kappa_ma = kappa.const_arrays();
    auto const& sigma_ma = sigma.const_arrays();
    const auto dxinv = geom.InvCellSizeArray();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        const IntVect ed = IntVect::TheDimensionVector(dir);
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
            // Marangoni: grad_s(sigma) |grad F|
            Real g[AMREX_SPACEDIM];
            const Real g2 = face_gradient(Fa, iv, dir, dxinv, g);
            const Real gn = std::sqrt(g2);
            if (sf != 0.0_rt && gn > pure_tol * dxinv[dir]) {
                Real gs[AMREX_SPACEDIM];
                face_sigma_gradient(sigma_ma[box_no], iv, dir, dxinv, gs);
                const Real gs_g = AMREX_D_TERM(gs[0] * g[0], + gs[1] * g[1], + gs[2] * g[2]);
                f += gn * (gs[dir] - gs_g * g[dir] / g2);
            }
            force_ma[box_no](iv) = f;
        });
    }
    Gpu::streamSynchronize();
}

} // namespace PLIC
/** @}*/
