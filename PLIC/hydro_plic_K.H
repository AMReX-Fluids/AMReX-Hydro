/**
 * \file hydro_plic_K.H
 *
 * Geometric kernels of the piecewise-linear interface calculation (PLIC).
 *
 * The interface in a cell is the plane m.x = alpha in unit-cube cell coordinates, with the liquid
 * on the side m.x <= alpha (m points out of the liquid). The volume <-> plane-constant relations
 * are the analytic ones of Scardovelli & Zaleski (JCP 164, 2000).
 *
 * Derived from Kynema-SGF (formerly AMR-Wind),
 * src/equation_systems/vof, BSD 3-Clause License, Copyright (c) 2020, Alliance for Energy
 * Innovation and Regents of the University of California. Changes: 2D variants, per-face flux
 * evaluation, AMReX-Hydro conventions, normal schemes as template parameters.
 *
 * \addtogroup PLIC
 *  @{
 */

#ifndef HYDRO_PLIC_K_H
#define HYDRO_PLIC_K_H

#include <AMReX_Algorithm.H>
#include <AMReX_Array4.H>
#include <AMReX_Geometry.H>
#include <AMReX_REAL.H>
#include <cmath>
#include <limits>

namespace PLIC {

using namespace amrex::literals;

// Cells within this of 0 or 1 count as pure. It must stay well above the noise in F: otherwise a
// cell flips between mixed and pure from one neighbour to the next, which breaks the symmetry of
// the flow. The noise is about 1e-11 in double precision.
#ifdef AMREX_USE_FLOAT
static constexpr amrex::Real pure_tol = 1.0e-4_rt;
#else
static constexpr amrex::Real pure_tol = 1.0e-8_rt;
#endif

/** \brief Whether a cell with volume fraction f holds the interface. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool is_mixed(const amrex::Real f) noexcept {
    return f > pure_tol && f < 1.0_rt - pure_tol;
}

/** \brief a, b and c in ascending order, as lo <= mid <= hi. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void sort3(const amrex::Real a,
                                                    const amrex::Real b,
                                                    const amrex::Real c,
                                                    amrex::Real& lo,
                                                    amrex::Real& mid,
                                                    amrex::Real& hi) noexcept {
    lo = amrex::min(a, b);
    hi = amrex::max(a, b);
    mid = c;
    if (mid < lo) {
        amrex::Swap(lo, mid);
    } else if (mid > hi) {
        amrex::Swap(mid, hi);
    }
}

/**
 * \brief The root of the cubic of volume_intercept in its two upper volume ranges, in the
 *        trigonometric form of Scardovelli & Zaleski, without the constant offset of the range.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real trig_root(const amrex::Real p,
                                                               const amrex::Real q) noexcept {
    const amrex::Real p12 = std::sqrt(amrex::max(0.0_rt, p));
    const amrex::Real pp = p * p12;
    const amrex::Real teta =
        std::acos((pp > 0.0_rt) ? amrex::Clamp(q / pp, -1.0_rt, 1.0_rt) : 1.0_rt) / 3.0_rt;
    const amrex::Real cs = std::cos(teta);
    return p12 * (std::sqrt(3.0_rt * (1.0_rt - cs * cs)) - cs);
}

// Cells searched along a wall, on either side of a wall ghost cell, for the plane it extends (see
// wall_contact_planes). With a >= b the slopes of the interface relative to the wall:
//  - a cell R layers inside the wall reads no ghost cells (R = 4 for myc_height), and the interface
//    reaches one within R/a + 1 cells: found for a >= R / (wall_nsearch - 1);
//  - nearer the wall, the MYC plane is exact while its 3-cell columns hold the interface,
//    1/2 + 2a + b <= 3/2: for 2a + b <= 1.
// Together they cover every angle for wall_nsearch >= 2R + 1 = 9 (asserted after HeightFunctionMYC;
// with a tilt the estimate needs about 9.5, but 9 is exact over random planes in Tests/PLIC). Each
// cell more costs FillWallGhosts about 10% on the CPU and 5% on the GPU.
static constexpr int wall_nsearch = 9;

/**
 * \brief Analytic plane constant alpha such that the region
 *        m1*x1 + m2*x2 + m3*x3 <= alpha of the unit cube has volume volF.
 *        Requires m1,m2,m3 >= 0 and m1+m2+m3 = 1.  Any one (2D) or two
 *        (grid-aligned) coefficients may be zero.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real volume_intercept(const amrex::Real b1,
                                                                      const amrex::Real b2,
                                                                      const amrex::Real b3,
                                                                      const amrex::Real volF) {
    constexpr amrex::Real tiny = std::numeric_limits<amrex::Real>::epsilon();

    amrex::Real m1, m2, m3;
    sort3(b1, b2, b3, m1, m2, m3);

    // Volume at the breakpoints V1 < V2 < V3
    const amrex::Real m12 = m1 + m2;
    const amrex::Real pr = 6.0_rt * m1 * m2 * m3;
    // Without a corner region (m1 = 0, a 2D or grid-aligned plane), V1 = 0
    const amrex::Real V1 = (pr > 0.0_rt) ? m1 * m1 * m1 / pr : 0.0_rt;
    const amrex::Real V2 = V1 + 0.5_rt * (m2 - m1) / (m3 + tiny);
    amrex::Real V3 = 0.0_rt;
    if (m3 < m12) {
        // cut_volume at alpha = m3, without cancellation (m1 > 0)
        const amrex::Real t2 = m3 - m2;
        V3 = (3.0_rt * m3 * (m3 - m1) + m1 * m1 - t2 * t2 * (t2 / m1)) / (6.0_rt * m2 * m3);
    } else {
        V3 = 0.5_rt * m12 / (m3 + tiny);
    }

    // Use symmetry to work with ch <= 1/2
    const amrex::Real ch = amrex::min(volF, 1.0_rt - volF);

    amrex::Real alpha = 0.0_rt;
    if (ch < V1) {
        alpha = std::cbrt(pr * ch);
    } else if (ch < V2) {
        alpha = 0.5_rt * (m1 + std::sqrt(m1 * m1 + 8.0_rt * m2 * m3 * (ch - V1)));
    } else if (ch < V3) {
        const amrex::Real p = 2.0_rt * m1 * m2;
        const amrex::Real q = 1.5_rt * m1 * m2 * (m12 - 2.0_rt * m3 * ch);
        alpha = trig_root(p, q) + m12;
    } else if (m12 < m3) {
        alpha = m3 * ch + 0.5_rt * m12;
    } else {
        const amrex::Real p = m1 * (m2 + m3) + m2 * m3 - 0.25_rt;
        const amrex::Real q = 1.5_rt * m1 * m2 * m3 * (0.5_rt - ch);
        alpha = trig_root(p, q) + 0.5_rt;
    }

    if (volF > 0.5_rt) {
        alpha = 1.0_rt - alpha;
    }
    return alpha;
}

/**
 * \brief Liquid volume fraction of the sub-box [r0, r0+dr0] x [0,1] x [0,1]
 *        of the unit cube cut by m1*x1 + m2*x2 + m3*x3 <= alpha.  The
 *        result is normalized by the sub-box volume dr0.  Coefficients may
 *        have any sign; m3 = 0 gives the 2D result.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real cut_volume(const amrex::Real m1,
                                                                const amrex::Real m2,
                                                                const amrex::Real m3,
                                                                const amrex::Real alpha,
                                                                const amrex::Real r0,
                                                                const amrex::Real dr0) {
    constexpr amrex::Real tiny = std::numeric_limits<amrex::Real>::epsilon();

    // Move origin to r0, then reflect so that all coefficients are positive
    amrex::Real al = alpha - m1 * r0;
    al += amrex::max(0.0_rt, -m1 * dr0) + amrex::max(0.0_rt, -m2) + amrex::max(0.0_rt, -m3);

    // Normalize to the unit cube: n1*y1 + n2*y2 + n3*y3 = al, sum(n) = 1
    const amrex::Real tmp = amrex::max(tiny, std::abs(m1) * dr0 + std::abs(m2) + std::abs(m3));
    const amrex::Real n1 = std::abs(m1) / tmp;
    const amrex::Real n2 = std::abs(m2) / tmp;
    const amrex::Real n3 = std::abs(m3) / tmp;
    al = amrex::max(0.0_rt, amrex::min(1.0_rt, al / tmp));
    const amrex::Real a = amrex::min(al, 1.0_rt - al);

    amrex::Real b1, b2, b3;
    sort3(n1 * dr0, n2, n3, b1, b2, b3);
    // Components below eps^2 change the volume by less than that, and would underflow
    constexpr amrex::Real negligible = tiny * tiny;
    if (b2 < negligible) {
        b2 = 0.0_rt;
    }
    if (b1 < negligible) {
        b1 = 0.0_rt;
    }
    const amrex::Real b12 = b1 + b2;

    // Scardovelli & Zaleski (JCP 2000), as arranged by Kawano (C&F 2016). Between b2 and b12
    // (where b1 > 0), the cubic is divided through by b1 to avoid cancellation for small b1.
    amrex::Real v = 0.0_rt;
    if (a > 0.0_rt) {
        if (a < b1) {
            v = a * a * a / (6.0_rt * b1 * b2 * b3);
        } else if (a < b2) {
            v = a * (a - b1) / (2.0_rt * b2 * b3) + b1 * b1 / (6.0_rt * b2 * b3);
        } else if (a < amrex::min(b12, b3)) {
            const amrex::Real t2 = a - b2;
            v = (3.0_rt * a * (a - b1) + b1 * b1 - t2 * t2 * (t2 / b1)) / (6.0_rt * b2 * b3);
        } else if (b3 < b12) {
            const amrex::Real t2 = a - b2;
            const amrex::Real t3 = a - b3;
            v = (3.0_rt * a * (a - b1) + b1 * b1 - t2 * t2 * (t2 / b1) - t3 * t3 * (t3 / b1)) /
                (6.0_rt * b2 * b3);
        } else {
            v = (a - 0.5_rt * b12) / b3;
        }
    }

    return (al <= 0.5_rt) ? v : 1.0_rt - v;
}

/**
 * \brief The mean of f(x, y, z) at the centers of the nsub^dim sub-cells of cell (i,j,k).
 */
template <typename Fn>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
subcell_mean(const int i,
             const int j,
             const int k,
             amrex::GeometryData const& geomdata,
             const int nsub,
             Fn const& f) {
    const amrex::Real* prob_lo = geomdata.ProbLo();
    const amrex::Real* dx = geomdata.CellSize();
    AMREX_ASSERT(nsub > 0);
    const amrex::Real h = 1.0_rt / static_cast<amrex::Real>(nsub);
    amrex::Real sum = 0.0_rt;
#if AMREX_SPACEDIM == 3
    for (int kk = 0; kk < nsub; ++kk) {
        const amrex::Real z =
            prob_lo[2] +
            (static_cast<amrex::Real>(k) + (static_cast<amrex::Real>(kk) + 0.5_rt) * h) * dx[2];
#else
    amrex::ignore_unused(k);
    {
        const amrex::Real z = 0.0_rt;
#endif
        for (int jj = 0; jj < nsub; ++jj) {
            const amrex::Real y =
                prob_lo[1] +
                (static_cast<amrex::Real>(j) + (static_cast<amrex::Real>(jj) + 0.5_rt) * h) * dx[1];
            for (int ii = 0; ii < nsub; ++ii) {
                const amrex::Real x = prob_lo[0] + (static_cast<amrex::Real>(i) +
                                                    (static_cast<amrex::Real>(ii) + 0.5_rt) * h) *
                                                       dx[0];
                sum += f(x, y, z);
            }
        }
    }
    return sum / static_cast<amrex::Real>(AMREX_D_TERM(nsub, *nsub, *nsub));
}

//! Liquid volume fraction of the unit cell under the plane m.x = alpha of any scale norm = sum|m| > 0
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
unit_cell_fraction(const amrex::Real (&m)[3], const amrex::Real alpha, const amrex::Real norm) {
    return amrex::Clamp(
        cut_volume(m[0] / norm, m[1] / norm, m[2] / norm, alpha / norm, 0.0_rt, 1.0_rt), 0.0_rt,
        1.0_rt);
}

/**
 * \brief Liquid volume fraction of cell (i,j,k) for an implicit surface
 *        phi(x) > 0 inside the liquid, by midpoint sampling on nsub^dim
 *        sub-cells.  Intended for problem initialization.
 */
template <typename Phi>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
cell_fraction(const int i,
              const int j,
              const int k,
              amrex::GeometryData const& geomdata,
              Phi const& phi,
              const int nsub = 8) {
    return subcell_mean(i, j, k, geomdata, nsub, [&] (amrex::Real x, amrex::Real y, amrex::Real z) {
        return (phi(x, y, z) > 0.0_rt) ? 1.0_rt : 0.0_rt;
    });
}

/**
 * \brief Liquid volume fraction of cell (i,j,k) for a smooth implicit surface phi(x) > 0 inside the
 *        liquid: phi is linearized on each of the nsub^dim sub-cells (central-difference gradient),
 *        and the fraction of the sub-cell below the plane is exact (cut_volume). The error is
 *        O(kappa h) relative per cut sub-cell and varies smoothly along the interface, whereas the
 *        sampling noise of cell_fraction, O(1/nsub^2) per cell, is amplified by 1/dx in the
 *        height-function curvature. Intended for the initialization of curved interfaces with
 *        surface tension.
 */
template <typename Phi>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
smooth_cell_fraction(const int i,
                     const int j,
                     const int k,
                     amrex::GeometryData const& geomdata,
                     Phi const& phi,
                     const int nsub = 8) {
    const amrex::Real* dx = geomdata.CellSize();
    const amrex::Real s = 1.0_rt / static_cast<amrex::Real>(nsub);
    const amrex::Real h[3] = {AMREX_D_DECL(s * dx[0], s * dx[1], s * dx[2])};
    return subcell_mean(i, j, k, geomdata, nsub, [&] (amrex::Real x, amrex::Real y, amrex::Real z) {
        const amrex::Real pc = phi(x, y, z);
        // Gradient by central differences over a fraction of the sub-cell, well above the round-off
        // of the coordinates
        constexpr amrex::Real eps = (sizeof(amrex::Real) == 4) ? 0.5_rt : 1.0e-3_rt;
        amrex::Real m[3] = {0.0_rt, 0.0_rt, 0.0_rt};
        m[0] = -(phi(x + eps * h[0], y, z) - phi(x - eps * h[0], y, z)) / (2.0_rt * eps);
        m[1] = -(phi(x, y + eps * h[1], z) - phi(x, y - eps * h[1], z)) / (2.0_rt * eps);
#if AMREX_SPACEDIM == 3
        m[2] = -(phi(x, y, z + eps * h[2]) - phi(x, y, z - eps * h[2])) / (2.0_rt * eps);
#endif
        // phi > 0  <=>  m.xi < pc + (m0 + m1 + m2) / 2, xi in the unit sub-cell, with m = -h grad phi
        const amrex::Real norm = std::abs(m[0]) + std::abs(m[1]) + std::abs(m[2]);
        if (norm <= std::abs(pc) * 1.0e-12_rt || norm == 0.0_rt) {
            return (pc > 0.0_rt) ? 1.0_rt : 0.0_rt;
        }
        return unit_cell_fraction(m, pc + 0.5_rt * (m[0] + m[1] + m[2]), norm);
    });
}

/**
 * \brief True if cell (i,j,k) is within nband cells of the interface.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
interface_band(const int i,
               const int j,
               const int k,
               amrex::Array4<amrex::Real const> const& F,
               const int nband = 1) {
    amrex::Real Fmax = 0.0_rt;
    amrex::Real Fmin = 1.0_rt;
#if AMREX_SPACEDIM == 3
    for (int kk = -nband; kk <= nband; ++kk) {
#else
    {
        constexpr int kk = 0;
#endif
        for (int jj = -nband; jj <= nband; ++jj) {
            for (int ii = -nband; ii <= nband; ++ii) {
                const amrex::Real f = F(i + ii, j + jj, k + kk);
                if (is_mixed(f)) {
                    return true;
                }
                Fmax = amrex::max(Fmax, f);
                Fmin = amrex::min(Fmin, f);
            }
        }
    }
    // Interface lying exactly on a cell face
    return (Fmax - Fmin) > 0.5_rt;
}

/**
 * \brief Exact liquid volume fraction of cell (i,j,k) for the half space
 *        n.x <= d (physical coordinates, n need not be normalized).
 *        Intended for problem initialization.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
plane_fraction(const int i,
               const int j,
               const int k,
               amrex::GeometryData const& geomdata,
               const amrex::Real n[AMREX_SPACEDIM],
               const amrex::Real d) {
    const amrex::Real* prob_lo = geomdata.ProbLo();
    const amrex::Real* dx = geomdata.CellSize();
    const int idx[3] = {i, j, k};
    amrex::Real m[3] = {0.0_rt, 0.0_rt, 0.0_rt};
    amrex::Real alpha = d;
    amrex::Real norm = 0.0_rt;
    for (int a = 0; a < AMREX_SPACEDIM; ++a) {
        m[a] = n[a] * dx[a];
        alpha -= n[a] * (prob_lo[a] + static_cast<amrex::Real>(idx[a]) * dx[a]);
        norm += std::abs(m[a]);
    }
    if (norm <= std::numeric_limits<amrex::Real>::min()) {
        return (alpha >= 0.0_rt) ? 1.0_rt : 0.0_rt;
    }
    return unit_cell_fraction(m, alpha, norm);
}

/**
 * \brief Liquid volume fraction of cell c under the plane (m, alpha) given in the unit-cube
 *        coordinates of cell ref.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real plane_volume_in(const amrex::IntVect& c,
                                                                     const amrex::IntVect& ref,
                                                                     const amrex::Real* m,
                                                                     const amrex::Real alpha) {
    amrex::Real alpha_c = alpha;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        alpha_c -= m[d] * static_cast<amrex::Real>(c[d] - ref[d]);
    }
    return cut_volume(m[0], m[1], m[2], alpha_c, 0.0_rt, 1.0_rt);
}

/**
 * \brief Volume fraction of the ghost cell g beyond the wall, from the plane (m, alpha) of cell ref
 *        (see wall_contact_planes). The ghost takes the change of the plane's volume from the wall
 *        cell ref: the same as the plane's volume at g for a planar interface, and the value of
 *        the wall cell where the plane does not vary across the wall, whichever cell the plane comes
 *        from, so that a flow uniform normal to the wall stays uniform.
 *
 * \param F_w volume fraction of the wall cell
 * \param V_w plane_volume_in(ref, ref, m, alpha), the same for every ghost cell of the wall cell
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real wall_ghost_fraction(const amrex::IntVect& g,
                                                                         const amrex::IntVect& ref,
                                                                         const amrex::Real* m,
                                                                         const amrex::Real alpha,
                                                                         const amrex::Real F_w,
                                                                         const amrex::Real V_w) {
    const amrex::Real V_g = plane_volume_in(g, ref, m, alpha);
    return amrex::Clamp(F_w + V_g - V_w, 0.0_rt, 1.0_rt);
}

/**
 * \brief Liquid fraction of the half segment from the center of cell (i,j,k) to the center of its
 *        face in direction dir on side sgn (+1 high, -1 low), from the plane of the cell.
 *
 * \param plane the PLIC plane of each mixed cell (m_x, m_y, m_z, alpha)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
half_segment_fraction(const int i,
                      const int j,
                      const int k,
                      const int dir,
                      const int sgn,
                      amrex::Array4<amrex::Real const> const& F,
                      amrex::Array4<amrex::Real const> const& plane) {
    const amrex::Real Fc = F(i, j, k);
    if (Fc <= pure_tol) {
        return 0.0_rt;
    }
    if (Fc >= 1.0_rt - pure_tol) {
        return 1.0_rt;
    }
    const amrex::Real m[3] = {plane(i, j, k, 0), plane(i, j, k, 1), plane(i, j, k, 2)};
    const amrex::Real alpha = plane(i, j, k, 3);
    // psi = m.x - alpha < 0 in the liquid, linear along the half segment
    const amrex::Real psi_c = 0.5_rt * (m[0] + m[1] + m[2]) - alpha;
    const amrex::Real psi_f = psi_c + 0.5_rt * static_cast<amrex::Real>(sgn) * m[dir];
    if (psi_c <= 0.0_rt && psi_f <= 0.0_rt) {
        return 1.0_rt;
    }
    if (psi_c > 0.0_rt && psi_f > 0.0_rt) {
        return 0.0_rt;
    }
    const amrex::Real t = psi_c / (psi_c - psi_f);
    return (psi_c <= 0.0_rt) ? t : 1.0_rt - t;
}

/**
 * \brief Liquid fraction of the segment joining the centers of the cells on either side of the low
 *        face of (i,j,k) in direction dir. Exact for a planar interface, which makes
 *        rho_face * g a discrete gradient (hydrostatic balance) when
 *        rho_face = rho_g + (rho_l - rho_g) * this.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
face_segment_fraction(const int i,
                      const int j,
                      const int k,
                      const int dir,
                      amrex::Array4<amrex::Real const> const& F,
                      amrex::Array4<amrex::Real const> const& plane) {
    const amrex::IntVect iv(AMREX_D_DECL(i, j, k));
    const auto m = (iv - amrex::IntVect::TheDimensionVector(dir)).dim3();
    return 0.5_rt * (half_segment_fraction(m.x, m.y, m.z, dir, 1, F, plane) +
                     half_segment_fraction(i, j, k, dir, -1, F, plane));
}

/**
 * \brief Mixture property (density, viscosity) of a cell with liquid fraction F: the volume average
 *        of the phase values
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real mixture(const amrex::Real F,
                                                             const amrex::Real liq,
                                                             const amrex::Real gas) noexcept {
    return gas + (liq - gas) * amrex::Clamp(F, 0.0_rt, 1.0_rt);
}

/**
 * \brief The density of one phase on a box, as the kernels read it: a value, or a cell-centered field
 *        (see PhaseDensity, whose const_array gives it)
 */
struct PhaseDensityArray
{
    AMREX_GPU_HOST_DEVICE PhaseDensityArray (amrex::Real a_value) noexcept : value(a_value) {}
    AMREX_GPU_HOST_DEVICE PhaseDensityArray (amrex::Array4<amrex::Real const> const& a_field) noexcept
        : field(a_field) {}

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real operator() (int i, int j, int k) const noexcept
    {
        return field ? field(i, j, k) : value;
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real operator() (amrex::IntVect const& iv) const noexcept
    {
        return field ? field(iv) : value;
    }

    amrex::Real value = 0.0;
    amrex::Array4<amrex::Real const> field;
};

} // namespace PLIC

#endif
/** @}*/
