/**
 * \file hydro_plic.H
 *
 * Geometric volume-of-fluid transport with a piecewise-linear interface calculation (PLIC), for any
 * AMReX-based solver.
 *
 * The interface in each mixed cell is a plane, fitted to the volume fractions F (the liquid fraction
 * of each cell) around it. The reconstruction, how the normal of the plane is computed, is selected
 * by name: "youngs", "myc" or "myc_height". Like Godunov, MOL and BDS, the library provides spatial
 * operators and leaves the update, the ghost cells and the synchronization of the levels to the
 * solver.
 *
 * Requires Cartesian coordinates, and has no embedded boundary support.
 *
 * \addtogroup PLIC
 *  @{
 */

#ifndef HYDRO_PLIC_H
#define HYDRO_PLIC_H

#include <hydro_plic_K.H>

#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_BCRec.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <limits>
#include <string>

namespace PLIC {

/** \brief Pointers to a face-centered quantity, one MultiFab per direction. */
using FacePtrs = amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM>;

/**
 * \brief The ghost cells of F that the operators of this library read, with the given
 *        reconstruction. Allocate and fill at least this many.
 */
[[nodiscard]] int nGrowF (std::string const& reconstruction);

/**
 * \brief Abort unless the mesh is supported: Cartesian coordinates and no embedded boundaries.
 */
void CheckMesh (amrex::MultiFab const& F, amrex::Geometry const& geom);

/**
 * \brief Fit the plane of each mixed cell, and zero the others.
 *
 * \param plane           4 components (m_x, m_y, m_z, alpha), in unit-cube cell coordinates, with the
 *                        liquid on the side m.x <= alpha and sum|m| = 1
 * It takes no Geometry, so does not check the mesh: call CheckMesh first.
 *
 * \param F               volume fraction, one component, with its ghost cells filled
 * \param ngrow           ghost layers of plane to fit
 * \param reconstruction  "youngs", "myc" or "myc_height"
 */
void FitPlanes (amrex::MultiFab& plane, amrex::MultiFab const& F, int ngrow,
                std::string const& reconstruction);

/**
 * \brief Fluxes and edge states of the volume fraction on the faces of bx, from the unsplit geometric
 *        fluxes of Owkes & Desjardins (JCP 270, 2014), for the solver's MFIter loop as
 *        Godunov::ComputeEdgeState is.
 *
 * The flux through a face is the liquid inside its flux volume, the region bounded by the face and
 * its corners traced back along the flow over dt, divided by dt: F^{n+1} = F^n - dt div(flux)
 * conserves the liquid volume to round-off and, as the flux volumes tile, keeps F in [0,1] up to
 * round-off, without clipping. The flux volumes of a cell hold dt times the discrete divergence of
 * the face velocities, so the scheme adds none of its own: where it is positive F stays in [0,1],
 * and where it is negative in a cell that holds liquid F can exceed 1. The exception is a face whose traced face has almost no extent normal
 * to it: its flux volume is held near the face and falls short of the Courant number, and its liquid
 * is the Courant number times the liquid fraction of what remains. A cell full of one phase stays
 * full there, but next to the interface F can leave [0,1] by more than round-off.
 * The edge state is the liquid fraction of the flux volume, in [0,1], so that flux = edge state * u
 * (times the face area if fluxes_are_area_weighted), and the upwind F where u = 0. Where shear folds
 * the flux volume onto itself, so that its net volume nearly cancels, the fraction is held to [0,1]
 * and the flux, which is what conserves F, can differ from edge state * u.
 *
 * Faces shared by boxes, and periodic images, get the same flux to the bit, given the same face
 * velocities and ghost cells. On several levels, the coarse faces under fine faces take the fine
 * fluxes (average_down_faces with one time step, or refluxing with subcycling), and the interface
 * must stay away from coarse/fine boundaries, as the flux volumes do not tile across them: tag the
 * cells of PLIC::interface_band for refinement.
 *
 * \param bx              cells whose faces get fluxes, cell-centered and in the domain of geom. Every
 *                        face of bx is written, so in a tiled MFIter loop two tiles write the faces
 *                        between them (the same values, as with Godunov::ComputeEdgeState): with
 *                        OpenMP, give each tile its own face arrays, or loop without tiling.
 * \param flux_x          output flux on the x faces of bx (likewise y, z)
 * \param face_x          output edge state on the x faces of bx (likewise y, z)
 * \param F               volume fraction at t^n, with nGrowF(reconstruction) filled ghost cells
 * \param umac            face velocity at t^{n+1/2}, with the discrete divergence the solver intends
 *                        (zero after an incompressible projection; see the docs for S != 0), with one
 *                        filled ghost layer (likewise vmac, wmac). No ghost face beyond a domain face that is not
 *                        periodic is read: there the faces on the domain boundary stand in for them,
 *                        whatever the boundary condition. The face Courant number must be below 1, on
 *                        the ghost faces too: checked in every build, here or by CheckCourantNumber.
 * \param geom            geometry of the level
 * \param dt              the time step, positive
 * \param reconstruction  "youngs", "myc" or "myc_height"
 * \param fluxes_are_area_weighted  multiply the fluxes by the face area
 * \param check_courant   check the face Courant numbers that bx reads. The check waits for the GPU, so
 *                        that the boxes of an MFIter loop do not overlap: a solver on GPUs checks the
 *                        level once with CheckCourantNumber, before its loop, and passes false.
 */
void ComputeEdgeStateAndFluxes (amrex::Box const& bx,
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& flux_x,
                                             amrex::Array4<amrex::Real> const& flux_y,
                                             amrex::Array4<amrex::Real> const& flux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& face_x,
                                             amrex::Array4<amrex::Real> const& face_y,
                                             amrex::Array4<amrex::Real> const& face_z),
                                amrex::Array4<amrex::Real const> const& F,
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                             amrex::Array4<amrex::Real const> const& vmac,
                                             amrex::Array4<amrex::Real const> const& wmac),
                                amrex::Geometry const& geom, amrex::Real dt,
                                std::string const& reconstruction,
                                bool fluxes_are_area_weighted = false,
                                bool check_courant = true);

/**
 * \brief Overwrite the fluxes from ComputeEdgeStateAndFluxes on the faces where a corrective velocity
 *        u_flux differs from umac (bit for bit), as in a multilevel synchronization: the edge state
 *        times u_flux there. The edge states are upwinded by umac: where umac is zero or of the other
 *        sign, the flux takes instead the F of the upwind cell of u_flux, held to [0,1], so that it
 *        never draws on the downwind cell. The edge states are not changed. Decided face by face, so
 *        that the boxes sharing a face agree on its flux; a direction whose u_flux is the umac array
 *        itself is skipped.
 *
 * \param flux_x  fluxes on the x faces of bx, from ComputeEdgeStateAndFluxes, or the edge states
 *                times umac (likewise y, z)
 * \param face_x  edge states on the x faces of bx, upwinded by umac, as from ComputeEdgeStateAndFluxes
 *                (likewise y, z)
 * \param F       volume fraction at t^n, with one filled ghost cell
 * \param umac    the face velocity the fluxes were computed with (likewise vmac, wmac)
 * \param uflux   the corrective face velocity (likewise vflux, wflux)
 * \param geom    geometry of the level
 * \param fluxes_are_area_weighted  as passed to ComputeEdgeStateAndFluxes
 * \param iconserv  optional, on the device: where iconserv[0] is -1 (HydroUtils with
 *                  knownFaceState) the fluxes are given and are kept
 */
void CorrectiveFluxes (amrex::Box const& bx,
                       AMREX_D_DECL(amrex::Array4<amrex::Real> const& flux_x,
                                    amrex::Array4<amrex::Real> const& flux_y,
                                    amrex::Array4<amrex::Real> const& flux_z),
                       AMREX_D_DECL(amrex::Array4<amrex::Real const> const& face_x,
                                    amrex::Array4<amrex::Real const> const& face_y,
                                    amrex::Array4<amrex::Real const> const& face_z),
                       amrex::Array4<amrex::Real const> const& F,
                       AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                    amrex::Array4<amrex::Real const> const& vmac,
                                    amrex::Array4<amrex::Real const> const& wmac),
                       AMREX_D_DECL(amrex::Array4<amrex::Real const> const& uflux,
                                    amrex::Array4<amrex::Real const> const& vflux,
                                    amrex::Array4<amrex::Real const> const& wflux),
                       amrex::Geometry const& geom,
                       bool fluxes_are_area_weighted = false,
                       int const* iconserv = nullptr);

/**
 * \brief Abort unless the face Courant number, |u| dt/dx, is below 1 on every face that
 *        ComputeEdgeStateAndFluxes reads for the boxes of the level: their faces and one ghost face
 *        beyond them. One wait for the GPU and one reduction over the ranks, for a solver that then
 *        calls ComputeEdgeStateAndFluxes with check_courant false. Collective.
 *
 * \param umac  face velocity normal to x at t^{n+1/2}, with one filled ghost layer (likewise vmac, wmac)
 * \param geom  geometry of the level
 * \param dt    the time step
 */
void CheckCourantNumber (AMREX_D_DECL(amrex::MultiFab const& umac,
                                     amrex::MultiFab const& vmac,
                                     amrex::MultiFab const& wmac),
                        amrex::Geometry const& geom, amrex::Real dt);

/**
 * \brief Mass and momentum fluxes on the faces of bx, from the same flux volumes as
 *        ComputeEdgeStateAndFluxes, for momentum advected in conservative form with a large density
 *        ratio (Rudman, IJNMF 28, 1998).
 *
 * Each piece of a flux volume near the interface carries the density of its phase and the velocity of
 * the cell it lies in. Away from the interface the flux volume is in one phase, and carries the
 * density of the upwind cell and vel_face. With constant phase densities and
 * rho^n = PLIC::mixture(F^n, rho_l, rho_g), the solver updates
 *
 *     rho^{n+1} = rho^n - dt div(mflux),   (rho u)^{n+1} = (rho u)^n - dt div(pflux)
 *
 * and rho^{n+1} is the mixture density of the F^{n+1} of ComputeEdgeStateAndFluxes, to round-off, so
 * that a uniform velocity stays uniform across the interface whatever the density ratio. Where a flux
 * volume falls short of its Courant number, where shear folds it onto itself, the mass is that of its
 * liquid flux and the rest of the Courant number in gas. The momentum is the mass times the mean
 * velocity of the pieces, so that a uniform velocity stays uniform whatever the densities. The fluxes
 * follow the conventions of ComputeEdgeStateAndFluxes, and are the same to the bit on faces shared
 * by boxes.
 *
 * Each phase density is a value or a field, as for SharpFaceDensity (pass PhaseDensity::const_array).
 * With fields, a flux volume carries its liquid at the mean liquid density of its pieces, held within
 * the liquid densities of the cells they lie in, and likewise its gas. Uniform fields give the fluxes
 * of their values, to the bit. With fields that vary, rho^{n+1} is the density the solver's phase
 * densities are carried at, not the mixture density of F^{n+1} and its own new phase densities, which
 * a low Mach solver gets from its equation of state: the difference is the solver's to handle.
 *
 * \param bx              cells whose faces get fluxes
 * \param mflux_x         output mass flux on the x faces of bx, 1 component (likewise y, z)
 * \param pflux_x         output momentum flux on the x faces of bx, AMREX_SPACEDIM components
 * \param F               volume fraction at t^n, as given to ComputeEdgeStateAndFluxes
 * \param vel             cell-centered velocity at t^n, AMREX_SPACEDIM components from component 0
 *                        (offset an Array4 for another component), with one filled ghost layer
 * \param vel_face_x      velocity on the x faces of bx, AMREX_SPACEDIM components, used away from the
 *                        interface: an upwind value, or the edge state of the solver's velocity scheme
 * \param umac            face velocity, as given to ComputeEdgeStateAndFluxes (likewise vmac, wmac)
 * \param geom            geometry of the level
 * \param dt              the time step, positive
 * \param rho_l           liquid density at t^n, a value or a field with one filled ghost layer
 * \param rho_g           gas density at t^n, likewise
 * \param reconstruction  as given to ComputeEdgeStateAndFluxes
 * \param fluxes_are_area_weighted  multiply the fluxes by the face area
 * \param check_courant   as for ComputeEdgeStateAndFluxes
 */
void ComputeMassMomentumFluxes (amrex::Box const& bx,
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& mflux_x,
                                             amrex::Array4<amrex::Real> const& mflux_y,
                                             amrex::Array4<amrex::Real> const& mflux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& pflux_x,
                                             amrex::Array4<amrex::Real> const& pflux_y,
                                             amrex::Array4<amrex::Real> const& pflux_z),
                                amrex::Array4<amrex::Real const> const& F,
                                amrex::Array4<amrex::Real const> const& vel,
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& vel_face_x,
                                             amrex::Array4<amrex::Real const> const& vel_face_y,
                                             amrex::Array4<amrex::Real const> const& vel_face_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                             amrex::Array4<amrex::Real const> const& vmac,
                                             amrex::Array4<amrex::Real const> const& wmac),
                                amrex::Geometry const& geom, amrex::Real dt,
                                PhaseDensityArray const& rho_l, PhaseDensityArray const& rho_g,
                                std::string const& reconstruction, bool fluxes_are_area_weighted = false,
                                bool check_courant = true);

/**
 * \brief The value of the momentum flux of a face away from the interface left for
 *        FarFieldMomentumFluxes: a quiet NaN, so that a face it does not fill (a smaller box, or a
 *        missed call) shows up in the momentum update rather than passing silently.
 *
 * FarFieldMomentumFluxes takes any NaN in the first component of pflux for the mark: a NaN computed
 * on a face near the interface, from unfilled ghost cells of vel for instance, is overwritten there
 * rather than reaching the momentum update. A debug build asserts that the fluxes near the interface
 * are not NaN.
 */
inline constexpr amrex::Real far_field_mark = std::numeric_limits<amrex::Real>::quiet_NaN();

/**
 * \brief The fluxes of ComputeEdgeStateAndFluxes and of ComputeMassMomentumFluxes from one set of cuts
 *        of the flux volumes, for a solver that advances the volume fraction before it has the face
 *        velocity of its momentum scheme.
 *
 * The cuts are most of the cost of both, and depend only on F, umac and dt. This gives the liquid
 * fluxes and edge states, the mass fluxes on all faces and the momentum fluxes near the interface,
 * where they come from the cuts. The momentum flux of the faces away from the interface, which
 * carries the solver's face velocity, is marked with far_field_mark: fill it later with
 * FarFieldMomentumFluxes, in between the solver may update F in place. The results are then those
 * of the two separate calls, to the bit.
 *
 * \param mflux_x  output mass flux on the x faces of bx, 1 component (likewise y, z)
 * \param pflux_x  output momentum flux on the x faces of bx, AMREX_SPACEDIM components, set near the
 *                 interface and marked away from it
 * \param vel      cell-centered velocity at t^n, as for ComputeMassMomentumFluxes
 *
 * The other parameters are those of ComputeEdgeStateAndFluxes and ComputeMassMomentumFluxes.
 */
void ComputeEdgeStateAndFluxes (amrex::Box const& bx,
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& flux_x,
                                             amrex::Array4<amrex::Real> const& flux_y,
                                             amrex::Array4<amrex::Real> const& flux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& face_x,
                                             amrex::Array4<amrex::Real> const& face_y,
                                             amrex::Array4<amrex::Real> const& face_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& mflux_x,
                                             amrex::Array4<amrex::Real> const& mflux_y,
                                             amrex::Array4<amrex::Real> const& mflux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& pflux_x,
                                             amrex::Array4<amrex::Real> const& pflux_y,
                                             amrex::Array4<amrex::Real> const& pflux_z),
                                amrex::Array4<amrex::Real const> const& F,
                                amrex::Array4<amrex::Real const> const& vel,
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                             amrex::Array4<amrex::Real const> const& vmac,
                                             amrex::Array4<amrex::Real const> const& wmac),
                                amrex::Geometry const& geom, amrex::Real dt,
                                PhaseDensityArray const& rho_l, PhaseDensityArray const& rho_g,
                                std::string const& reconstruction, bool fluxes_are_area_weighted = false,
                                bool check_courant = true);

/**
 * \brief The fluxes of ComputeEdgeStateAndFluxes and of ComputeMassMomentumFluxes from one set of cuts
 *        of the flux volumes, for a solver that has the face velocity of its momentum scheme already.
 *
 * The same as the two separate calls, to the bit, at the cost of one: the momentum flux of the faces
 * away from the interface carries vel_face, as in ComputeMassMomentumFluxes.
 *
 * The parameters are those of ComputeEdgeStateAndFluxes and ComputeMassMomentumFluxes.
 */
void ComputeEdgeStateAndFluxes (amrex::Box const& bx,
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& flux_x,
                                             amrex::Array4<amrex::Real> const& flux_y,
                                             amrex::Array4<amrex::Real> const& flux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& face_x,
                                             amrex::Array4<amrex::Real> const& face_y,
                                             amrex::Array4<amrex::Real> const& face_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& mflux_x,
                                             amrex::Array4<amrex::Real> const& mflux_y,
                                             amrex::Array4<amrex::Real> const& mflux_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real> const& pflux_x,
                                             amrex::Array4<amrex::Real> const& pflux_y,
                                             amrex::Array4<amrex::Real> const& pflux_z),
                                amrex::Array4<amrex::Real const> const& F,
                                amrex::Array4<amrex::Real const> const& vel,
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& vel_face_x,
                                             amrex::Array4<amrex::Real const> const& vel_face_y,
                                             amrex::Array4<amrex::Real const> const& vel_face_z),
                                AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                             amrex::Array4<amrex::Real const> const& vmac,
                                             amrex::Array4<amrex::Real const> const& wmac),
                                amrex::Geometry const& geom, amrex::Real dt,
                                PhaseDensityArray const& rho_l, PhaseDensityArray const& rho_g,
                                std::string const& reconstruction, bool fluxes_are_area_weighted = false,
                                bool check_courant = true);

/**
 * \brief The momentum flux mflux * vel_face on the faces of bx away from the interface, which the
 *        ComputeEdgeStateAndFluxes overload with mass and momentum fluxes marks with far_field_mark.
 *
 * The faces are those marked in pflux, so it needs no volume fraction: the solver may have updated F
 * since. The faces near the interface are left as they are. Marked faces that
 * CorrectiveMassMomentumFluxes corrected are filled at their corrected mass flux. Any NaN in the
 * first component of pflux counts as the mark (see far_field_mark).
 *
 * \param pflux_x     momentum flux on the x faces of bx, completed in place (likewise y, z)
 * \param mflux_x     mass flux on the x faces of bx, from ComputeEdgeStateAndFluxes
 * \param vel_face_x  velocity on the x faces of bx, AMREX_SPACEDIM components, as for
 *                    ComputeMassMomentumFluxes
 */
void FarFieldMomentumFluxes (amrex::Box const& bx,
                             AMREX_D_DECL(amrex::Array4<amrex::Real> const& pflux_x,
                                          amrex::Array4<amrex::Real> const& pflux_y,
                                          amrex::Array4<amrex::Real> const& pflux_z),
                             AMREX_D_DECL(amrex::Array4<amrex::Real const> const& mflux_x,
                                          amrex::Array4<amrex::Real const> const& mflux_y,
                                          amrex::Array4<amrex::Real const> const& mflux_z),
                             AMREX_D_DECL(amrex::Array4<amrex::Real const> const& vel_face_x,
                                          amrex::Array4<amrex::Real const> const& vel_face_y,
                                          amrex::Array4<amrex::Real const> const& vel_face_z));

/**
 * \brief The counterpart of CorrectiveFluxes for the mass and momentum fluxes: overwrite them on the
 *        faces where a corrective velocity u_flux differs from umac (bit for bit), so that they carry
 *        the volume fraction flux of CorrectiveFluxes.
 *
 * There the mass flux is (rho_l fe + rho_g (1 - fe)) u_flux, with fe the liquid fraction of
 * CorrectiveFluxes and the phase densities of the upwind cell of u_flux. With constant phase
 * densities, rho^{n+1} is then the mixture density of the F^{n+1} of the corrected fluxes, to
 * round-off, as without a correction. Decided face by face, as CorrectiveFluxes; a direction whose
 * u_flux is the umac array itself is skipped. Call it with the same umac and u_flux as
 * CorrectiveFluxes, on the fluxes from the same cuts, and before F is updated: it reads F at t^n.
 *
 * Where u_flux has the sign of umac the mass comes from where it did, and the momentum flux keeps
 * its velocity, pflux / mflux, at the new mass: near the interface the mean velocity of the pieces
 * of the flux volume, away from it vel_face. Otherwise (u_flux reversed, or umac zero) the momentum
 * flux is the mass flux times vel in the upwind cell of u_flux. A face that the
 * ComputeEdgeStateAndFluxes overload without vel_face marked with far_field_mark stays marked, so
 * that FarFieldMomentumFluxes, after F is updated, fills it at the corrected mass flux.
 *
 * \param mflux_x     mass flux on the x faces of bx, from the mass and momentum fluxes, corrected in
 *                    place (likewise y, z)
 * \param pflux_x     momentum flux on the x faces of bx, AMREX_SPACEDIM components, likewise, or
 *                    marked with far_field_mark away from the interface
 * \param face_x      edge states on the x faces of bx, upwinded by umac, from ComputeEdgeStateAndFluxes
 * \param F           volume fraction at t^n, with one filled ghost cell
 * \param vel         cell-centered velocity at t^n, AMREX_SPACEDIM components, with one filled
 *                    ghost layer, as for ComputeMassMomentumFluxes
 * \param umac        the face velocity the fluxes were computed with (likewise vmac, wmac)
 * \param uflux       the corrective face velocity (likewise vflux, wflux)
 * \param geom        geometry of the level
 * \param rho_l       liquid density at t^n, a value or a field with one filled ghost layer
 * \param rho_g       gas density at t^n, likewise
 * \param fluxes_are_area_weighted  as passed to the flux functions
 */
void CorrectiveMassMomentumFluxes (amrex::Box const& bx,
                                   AMREX_D_DECL(amrex::Array4<amrex::Real> const& mflux_x,
                                                amrex::Array4<amrex::Real> const& mflux_y,
                                                amrex::Array4<amrex::Real> const& mflux_z),
                                   AMREX_D_DECL(amrex::Array4<amrex::Real> const& pflux_x,
                                                amrex::Array4<amrex::Real> const& pflux_y,
                                                amrex::Array4<amrex::Real> const& pflux_z),
                                   AMREX_D_DECL(amrex::Array4<amrex::Real const> const& face_x,
                                                amrex::Array4<amrex::Real const> const& face_y,
                                                amrex::Array4<amrex::Real const> const& face_z),
                                   amrex::Array4<amrex::Real const> const& F,
                                   amrex::Array4<amrex::Real const> const& vel,
                                   AMREX_D_DECL(amrex::Array4<amrex::Real const> const& umac,
                                                amrex::Array4<amrex::Real const> const& vmac,
                                                amrex::Array4<amrex::Real const> const& wmac),
                                   AMREX_D_DECL(amrex::Array4<amrex::Real const> const& uflux,
                                                amrex::Array4<amrex::Real const> const& vflux,
                                                amrex::Array4<amrex::Real const> const& wflux),
                                   amrex::Geometry const& geom,
                                   PhaseDensityArray const& rho_l, PhaseDensityArray const& rho_g,
                                   bool fluxes_are_area_weighted = false);

/**
 * \brief Overwrite the ghost cells of F beyond the domain faces where F is extrapolated, by extending
 *        the planes of the interior interface. At a wall the interface then meets the wall at whatever
 *        angle it has: a free contact line. Extrapolated values impose 90 degrees instead, and the
 *        inconsistent normals near the wall unbalance gravity at a tilted interface. At an outflow the
 *        interface continues smoothly. The result does not depend on the box layout, or on the order
 *        of the faces. A ghost cell beyond several (an edge or a corner) is filled from the ghost
 *        cells beyond all but one of them, each face extending its planes across itself only, and
 *        takes the mean over the faces that extend a plane to it: for a planar interface the plane,
 *        and for an interface uniform along a face, the value of the ghost cell next to it.
 *
 * The planes are extended beyond the wall cells within wall_nsearch cells, along the face, of the
 * interface; beyond the others a ghost cell takes the value of its wall cell, or, beyond several
 * faces, the mean of the ghost cells next to it across each of them. At a shallow angle the
 * extended plane would cross the ghost layers further from the contact line than that, where no
 * reconstruction stencil of an interface cell reaches. The search reads no cell beyond a face whose
 * ghost cells are kept, and a ghost cell beyond a wall and such a face keeps its value.
 *
 * The boundary condition of F on each non-periodic domain face selects what happens there (that of
 * a periodic direction is not read):
 *  - foextrap, hoextrap, hoextrapcc: the ghost cells are overwritten (a wall or an outflow);
 *  - ext_dir, ext_dir_cc: the ghost cells are kept, as the volume fraction that flows in;
 *  - reflect_even: the ghost cells are kept, as the mirror image of a symmetry plane (90 degrees);
 *  - direction_dependent: the ghost cells are kept (inflow or outflow, face by face);
 *  - int_dir: nothing to do;
 *  - reflect_odd is not a valid condition for a volume fraction, and aborts.
 *
 * \param F               volume fraction, one component, with all its ghost cells filled, including
 *                        those beyond the domain (first-order extrapolation is enough at foextrap,
 *                        hoextrap and hoextrapcc faces) and at coarse/fine boundaries
 * \param geom            geometry of this level
 * \param bcrec           boundary condition of F, as for its ghost cells
 * \param reconstruction  "youngs", "myc" or "myc_height"
 */
void FillWallGhosts (amrex::MultiFab& F, amrex::Geometry const& geom, amrex::BCRec const& bcrec,
                     std::string const& reconstruction);

/**
 * \brief The domain, grown by ngrow cells across the faces whose ghost cells FillWallGhosts keeps: the
 *        cells of F that hold data, rather than an extension of the interface.
 */
[[nodiscard]] amrex::Box DataBox (amrex::Geometry const& geom, amrex::BCRec const& bcrec, int ngrow);

/**
 * \brief The density of one phase: a value, or a cell-centered field. SharpFaceDensity takes it as is;
 *        the per-box mass and momentum fluxes take its const_array.
 *
 * The field is the density of that phase, not the mixture density: it is defined in every cell,
 * extended across the interface by the solver (a low Mach solver may give the gas density from its
 * temperature and composition everywhere). It has the layout of the F given to SharpFaceDensity and
 * one filled ghost layer, and a face takes the arithmetic mean of the two cells beside it. A phase
 * density that varies along gravity is then balanced exactly away from the interface; on a face cut
 * by the interface rho_face is off by at most |grad rho| h / 8, as the phase's part of the segment
 * between the cell centers has its mean density at its own middle rather than at the face.
 */
struct PhaseDensity
{
    PhaseDensity (amrex::Real a_value) noexcept : value(a_value) {}
    PhaseDensity (amrex::MultiFab const& a_field) noexcept : field(&a_field) {}
    // It keeps a pointer to the field: not to a temporary
    PhaseDensity (amrex::MultiFab&& a_field) = delete;

    //! The density on the box of mfi, for the per-box functions
    [[nodiscard]] PhaseDensityArray const_array (amrex::MFIter const& mfi) const noexcept
    {
        return field ? PhaseDensityArray(field->const_array(mfi)) : PhaseDensityArray(value);
    }

    amrex::Real value = 0.0;
    amrex::MultiFab const* field = nullptr;
};

/**
 * \brief Face density rho_g + (rho_l - rho_g) * <face_segment_fraction>, with the average over the
 *        given volume fractions, and each phase density a value or a field (PhaseDensity). For a
 *        planar interface normal to gravity it makes rho_face * g a discrete gradient, which is the
 *        hydrostatic balance of a balanced-force projection (Francois et al., JCP 213, 2006). Each
 *        face gets one value. On several AMR levels, call it on each: the MAC projection averages the
 *        coefficients of a fine level down onto the coarse faces it covers.
 *
 * \param rho_face        output, on the faces of the boxes of F with its DistributionMapping; its
 *                        ghost faces, if any, are left as they are
 * \param F               the volume fractions to average, e.g. at t^n and t^{n+1} for t^{n+1/2}, with
 *                        nGrowF(reconstruction) filled ghost cells
 * \param geom            geometry of this level
 * \param rho_l           liquid density, a value or a field
 * \param rho_g           gas density, a value or a field
 * \param reconstruction  "youngs", "myc" or "myc_height"
 */
void SharpFaceDensity (FacePtrs const& rho_face,
                       amrex::Vector<amrex::MultiFab const*> const& F,
                       amrex::Geometry const& geom,
                       PhaseDensity const& rho_l, PhaseDensity const& rho_g,
                       std::string const& reconstruction);

} // namespace PLIC

#endif
/** @}*/
