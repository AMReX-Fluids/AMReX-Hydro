/**
 * \file hydro_plic_surface_tension.H
 *
 * Surface tension on the MAC faces, for a balanced-force projection: the interface curvature and the
 * surface force.
 *
 * Requires Cartesian coordinates and cubic cells, and has no embedded boundary support.
 *
 * \addtogroup PLIC
 *  @{
 */

#ifndef HYDRO_PLIC_SURFACE_TENSION_H
#define HYDRO_PLIC_SURFACE_TENSION_H

#include <hydro_plic.H>

namespace PLIC {

/** \brief The ghost cells of F that ComputeCurvature reads. */
[[nodiscard]] int nGrowCurvature ();

/**
 * \brief Interface curvature, the sum of the principal curvatures, positive for a drop (liquid inside)
 *        so that p_l - p_g = sigma kappa, in the cells of PLIC::interface_band and zero elsewhere.
 *
 * In order of preference: the height-function curvature (cell_height_curvature), second-order; that of
 * a film, filament or drop one cell thick (thin_structure_curvature); the
 * average of the height-function curvatures of the 3^dim, then 5^dim, neighbors that have one and face the
 * same way; a least-squares paraboloid through
 * the height and PLIC points of the 3^dim cells (parabolic_curvature; Popinet, JCP 228, 2009);
 * the divergence of the normal, for structures too small for the rest. All are limited to
 * (dim - 1) / dx, the curvature of a drop of a radius of one cell. The ghost cells that other boxes
 * of the level hold take their values, so that a face sees one curvature from either side.
 *
 * Where FillWallGhosts extends the interface (walls and outflows), no curvature is taken across the
 * domain face: a cell next to it takes that of its neighbors inside, first-order. The contact angle is free.
 *
 * \param kappa  output, 1 component, in the valid and first ghost cells: at least 1 ghost cell,
 *               on the boxes of F
 * \param F      volume fraction, with nGrowCurvature() filled ghost cells
 * \param geom   geometry of this level, with cubic cells
 * \param bcrec  boundary condition of F, as for FillWallGhosts
 */
void ComputeCurvature (amrex::MultiFab& kappa, amrex::MultiFab const& F, amrex::Geometry const& geom,
                       amrex::BCRec const& bcrec);

/**
 * \brief Surface force per unit volume on the faces, sigma kappa_f (F_i - F_{i-1}) / dx plus the
 *        gradient of sigma along the interface, grad_s(sigma) |grad F|. The first is in the
 *        balanced-force form (Francois et al., JCP 213, 2006): the two-point gradient of the face
 *        pressure gradient of a MAC projection, which balances it exactly for a uniform sigma kappa.
 *
 * kappa_f is taken from the mixed cells on either side: their average when both are, or when none is,
 * and that of the mixed one otherwise. The second (Marangoni) is zero for a uniform sigma.
 *
 * \param force  output, on the faces of the boxes of F, 1 component
 * \param F      volume fraction, with 1 filled ghost cell
 * \param kappa  curvature, from ComputeCurvature, with 1 ghost cell
 * \param sigma  surface tension coefficient at the cell centers, with 1 filled ghost cell. A face has
 *               the average of its two cells, and no force if either is zero: set it to zero in the
 *               cells where the surface tension is off, next to an outflow for instance. Its gradient
 *               leaves those cells out, with one-sided differences next to them.
 *               F, kappa and sigma are on the same boxes.
 * \param geom   geometry of this level
 */
void ComputeSurfaceForce (FacePtrs const& force, amrex::MultiFab const& F, amrex::MultiFab const& kappa,
                          amrex::MultiFab const& sigma, amrex::Geometry const& geom);

} // namespace PLIC

#endif
/** @}*/
