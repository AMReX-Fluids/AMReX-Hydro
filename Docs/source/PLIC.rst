.. include:: CustomCommands.rst

.. _plic:

Volume of fluid with PLIC
=========================

The ``PLIC`` directory provides geometric volume-of-fluid transport with a piecewise-linear
interface calculation, for any AMReX-based solver. The interface in a cell is the plane
:math:`\mathbf{m} \cdot \mathbf{x} = \alpha` in unit-cube cell coordinates, with the liquid on the
side :math:`\mathbf{m} \cdot \mathbf{x} \le \alpha`, and the plane is fixed by the volume fraction
:math:`F` of the cell through the analytic relations of Scardovelli & Zaleski (JCP 164, 2000).

Like Godunov, MOL and BDS, the library provides spatial operators and leaves the update of
:math:`F`, its ghost cells and the synchronization of the levels to the solver. It requires
Cartesian coordinates and does not support embedded boundaries; ``PLIC::CheckMesh`` aborts on
either. The reconstruction is selected by name, as ``advection_type`` is in
``HydroUtils::ComputeFluxesOnBoxFromState``, which also advects :math:`F` with
``advection_type = "PLIC"``.

What the solver provides
------------------------

:math:`F` needs ``PLIC::nGrowF(reconstruction)`` filled ghost cells. They should

- use ``amrex::cell_cons_interp`` at coarse/fine boundaries, which keeps :math:`F` in :math:`[0,1]`;
- be filled with the ``BCRec`` of :math:`F`, as for any other scalar, and then passed with that
  ``BCRec`` to ``PLIC::FillWallGhosts``.

``PLIC::FillWallGhosts`` reads the boundary condition of each domain face:

.. list-table::
   :header-rows: 1

   * - ``BCType``
     - Boundary
     - Ghost cells
   * - ``int_dir``
     - periodic
     - left alone
   * - ``foextrap``, ``hoextrap``, ``hoextrapcc``
     - wall or outflow
     - overwritten: the planes of the interior interface are extended through the face
   * - ``ext_dir``, ``ext_dir_cc``
     - inflow
     - kept, as the volume fraction that flows in
   * - ``reflect_even``
     - symmetry
     - kept, as the mirror image: the interface meets the plane at 90 degrees
   * - ``direction_dependent``
     - inflow or outflow, face by face
     - kept
   * - ``reflect_odd`` or any other
     - --
     - aborts

At a wall the extension gives a free contact line: the interface meets the wall at whatever angle it
has, while extrapolated values would impose 90 degrees. At an outflow it continues the interface
smoothly. The planes are extended beyond the wall cells within ``PLIC::wall_nsearch`` cells, along
the face, of the interface, and beyond the others a ghost cell takes the value of its wall cell (at
an edge or a corner, the mean of the ghost cells next to it across each face it lies beyond): at
a shallow angle the extended plane would cross the ghost layers further from the contact line, where
no reconstruction stencil of an interface cell reaches. A ghost value depends on cells further along
the wall than one box holds, so ``FillWallGhosts`` works on a whole level, and its result does not
depend on the box layout. Nor does it depend on the order of the faces. The ghost cells are filled in
phases, by the number of faces they lie beyond: a ghost cell beyond several (at an edge or a corner)
is filled from the ghost cells beyond all but one of them, each face extending its planes across
itself only, and takes the mean over the faces that extend a plane to it. For a planar interface
that is the plane, and for an interface uniform along a face (a 2D flow extruded through a 3D
domain), the value of the ghost cell next to it, so that the interface stays uniform at the edges.

Projection
----------

The solver owns the projection, for which ``PLIC::SharpFaceDensity`` gives a face density that
balances gravity for a planar interface (Francois et al., JCP 213, 2006): with
:math:`\rho_f = \rho_g + (\rho_l - \rho_g)\, \phi_f`, where :math:`\phi_f` is the liquid fraction
of the segment joining the cell centers on either side of the face, :math:`\rho_f \mathbf{g}` is a
discrete gradient. Its inverse is the face coefficient of ``Hydro::MacProjector``.

Each phase density is a value or a cell-centered field (``PLIC::PhaseDensity``), for a low Mach solver
whose gas density follows its temperature and composition. A field is the density of that phase, not
the mixture density: the solver defines it in every cell, extended across the interface, with one
filled ghost layer, and a face takes the arithmetic mean of the two cells beside it. A phase density
that varies along gravity is then balanced exactly away from the interface, and to
:math:`|\nabla\rho|\, h / 8` on the faces the interface cuts. On several AMR
levels it is called on each level; the projection averages the coefficients of a fine level down
onto the coarse faces it covers.

Advection
---------

``PLIC::ComputeEdgeStateAndFluxes`` gives the fluxes and edge states of :math:`F` on the faces of a
box, with the unsplit geometric fluxes of Owkes & Desjardins (JCP 270, 2014). It is called in the
solver's own ``MFIter`` loop, as ``Godunov::ComputeEdgeState`` is, and its fluxes follow the same
convention as those of ``HydroUtils::ComputeFluxesOnBoxFromState``: a flux is the edge state times
the face velocity, times the face area if ``fluxes_are_area_weighted``, and the solver updates

.. math::

   F^{n+1} = F^n - \Delta t \, \nabla \cdot \mathbf{flux}.

The flux through a face is the liquid inside its flux volume, the region bounded by the face and its
corners traced back along the flow over :math:`\Delta t`, divided by :math:`\Delta t`. The update
then conserves the liquid volume to round-off and, as the flux volumes tile, keeps :math:`F` in
:math:`[0,1]` up to round-off, without clipping. The exception is a face whose traced face has almost
no extent normal to it: its flux volume is held near the face and falls short of the Courant number,
and its liquid is the Courant number times the liquid fraction of what remains. A cell full of one
phase stays full there, but next to the interface :math:`F` can leave :math:`[0,1]` by more than
round-off. The edge state is the liquid fraction of the flux volume, held to :math:`[0,1]`:
where shear folds the flux volume onto itself, so that its net volume nearly cancels, the flux can
differ from the edge state times the face velocity, and it is the flux that conserves :math:`F`.

Each flux depends only on data around its face, so the boxes sharing a face, and periodic images,
get the same flux to the bit. With one time step on all levels, a solver

#. computes the fluxes of each box of each level;
#. averages the fine fluxes onto the coarse faces under them (``amrex::average_down_faces``);
#. updates :math:`F` on each level, averages it down, and fills its ghost cells.

A subcycling solver advances each level on its own, and refluxes with the same fluxes: with rates,
the time factor of the ``FluxRegister`` is :math:`\Delta t`, as for any other scalar.

The face velocities must be at :math:`t^{n+1/2}`, discretely divergence-free and the same on faces
shared by boxes (as after a MAC projection), with one filled ghost layer, and the face Courant number
below 1. That is checked in every build, box by box. The check waits for the GPU, so that the boxes
of the loop do not overlap: on GPUs, check the level once with ``PLIC::CheckCourantNumber`` before
the loop and pass ``check_courant = false``. No ghost face beyond a domain face that is not periodic
is read, whatever its boundary condition (an inflow profile in those ghost faces is not seen): the
faces on the domain boundary stand in for them.

.. note::

   Keep the interface on the finest level, by tagging the cells for which ``PLIC::interface_band``
   holds: flux volumes do not tile across coarse/fine boundaries, which must stay in pure cells. With
   subcycling, the reflux corrections then fall in pure cells too.

Through ``HydroUtils``
~~~~~~~~~~~~~~~~~~~~~~

A solver that advects its scalars with ``HydroUtils::ComputeFluxesOnBoxFromState`` can advect
:math:`F` with the same call and ``advection_type = "PLIC"``, with ``ncomp = 1``, ``iconserv = 1``
and ``is_velocity = false``. It uses the ``myc_height`` reconstruction:

- on the faces where ``u_flux`` equals ``u_mac`` bit for bit (every face, with the overloads without
  ``u_flux``),
  it gives the edge states and the geometric fluxes of ``PLIC::ComputeEdgeStateAndFluxes``, to the
  bit;
- on the faces where a corrective ``u_flux`` differs, even by round-off, the fluxes are PLIC's edge states times
  ``u_flux``. PLIC's edge states are upwinded by ``u_mac``: where ``u_mac`` is zero or of the other
  sign, the flux takes instead the :math:`F` of the upwind cell of ``u_flux``, held to [0,1], so that
  it never draws on the downwind cell, unlike the other schemes, as :math:`F` must stay in [0,1].
  The face arrays keep PLIC's edge states. The choice is made face by face, so the boxes sharing a
  face get the same flux. A solver that calls PLIC directly gets the same fluxes from
  ``PLIC::CorrectiveFluxes``;
- with ``knownFaceState``, the face arrays are the edge states (``iconserv = 1``) or the fluxes
  (``iconserv = -1``, copied). Any other ``iconserv`` aborts. With edge states, the fluxes get the
  same correction as above where ``u_flux`` differs from ``u_mac``, so pass the ``u_mac`` that
  they were computed with. Unlike the other schemes, a corrective ``u_flux`` then needs ``u_mac``
  and :math:`F` with one filled ghost cell, whatever ``iconserv``.

:math:`F` needs ``PLIC::nGrowF("myc_height")`` ghost cells, filled by ``PLIC::FillWallGhosts``,
which carry the boundary conditions in place of the ``BCRec`` arguments; ``qnph``, ``divu``, the
forcing ``fq``, the ``godunov_*`` flags, ``limiter_type`` and ``allow_inflow_on_outflow`` are not
read. The reconstruction is always ``myc_height``: a solver that advects :math:`F` this way must
pass ``"myc_height"`` to ``PLIC::FillWallGhosts`` and ``PLIC::SharpFaceDensity`` too, or the wall
ghost cells and the face density come from other normals than the fluxes (or ``F`` has too few
ghost cells). To call PLIC directly with another reconstruction, use
``PLIC::ComputeEdgeStateAndFluxes``.

On GPUs, check the Courant number of each level once with ``PLIC::CheckCourantNumber`` before the
``MFIter`` loop: optimized GPU builds do not check it box by box, as that waits for the GPU, and
neither do they check that ``iconserv`` is 1, or -1 with ``knownFaceState`` (other values are then
treated as 1). A face Courant number above 1 makes the flux volumes read beyond the data, so a GPU
solver that skips ``PLIC::CheckCourantNumber`` must bound its time step some other way. CPU builds
and debug builds check both, box by box.
``HydroUtils::ComputeConvectiveTerm`` accepts ``"PLIC"`` and adds nothing, as :math:`F` is advected
in conservative form. ``"PLIC"`` aborts with embedded boundaries, and
``HydroUtils::ExtrapVelToFaces`` does not accept it.

.. note::

   With GNUmake, add the ``PLIC`` directory to the build, which defines ``HYDRO_USE_PLIC``; without
   it ``"PLIC"`` aborts. The name of the build directory does not depend on it, so after adding
   ``PLIC`` to an existing build, run ``make clean`` to rebuild ``Utils``.

Momentum
--------

With a large density ratio, momentum advected in conservative form must move with the mass that
carries it, or the small errors of a gas cell that receives liquid momentum grow into spurious
velocities at the interface (Rudman, IJNMF 28, 1998). ``PLIC::ComputeMassMomentumFluxes`` gives the mass
and momentum fluxes of the same flux volumes as ``PLIC::ComputeEdgeStateAndFluxes``, called in the
same ``MFIter`` loop with the same arguments: each piece of a flux volume near the interface carries
the density of its phase and the velocity of the cell it lies in, and away from the interface the
flux carries a face velocity given by the solver, such as the upwind value or the edge state of its
velocity scheme. With constant phase densities and :math:`\rho^n` the mixture density of
:math:`F^n` (``PLIC::mixture``), the solver updates

.. math::

   \rho^{n+1} = \rho^n - \Delta t \, \nabla \cdot \mathbf{mflux}, \qquad
   (\rho \mathbf{u})^{n+1} = (\rho \mathbf{u})^n - \Delta t \, \nabla \cdot \mathbf{pflux},

and :math:`\rho^{n+1}` is then the mixture density of :math:`F^{n+1}` to round-off. Where shear
folds a flux volume onto itself, so that it falls short of its Courant number, the mass is that of
its liquid flux and the rest of the Courant number in gas. The momentum is the mass times the mean
velocity of the pieces, so that a uniform velocity stays uniform whatever their densities. The
velocity needs one filled ghost layer.
The fluxes follow the conventions of ``PLIC::ComputeEdgeStateAndFluxes``, and are averaged down or
refluxed in the same way.

Where a corrective face velocity ``u_flux`` differs from ``umac``, as in a multilevel
synchronization, ``PLIC::CorrectiveFluxes`` (or ``HydroUtils`` with ``u_flux``) rewrites the volume
fraction fluxes, and the mass and momentum fluxes must follow, or :math:`\rho^{n+1}` is no longer the
mixture density of :math:`F^{n+1}` on those faces. ``PLIC::CorrectiveMassMomentumFluxes`` does that,
with the same ``umac`` and ``u_flux``: the mass flux is
:math:`(\rho_l f_e + \rho_g (1 - f_e))\, u_{flux}`, with :math:`f_e` the liquid fraction of
``PLIC::CorrectiveFluxes`` and the phase densities of the upwind cell of ``u_flux``. Where
``u_flux`` has the sign of ``umac`` the momentum flux keeps its velocity at the new mass: the mean
velocity of the pieces near the interface, ``vel_face`` away from it. Where ``u_flux`` is reversed,
or ``umac`` is zero, it is the mass flux times the cell velocity ``vel`` of the upwind cell of
``u_flux``, the cell the mass comes from. It reads :math:`F^n` and the uncorrected fluxes, so call
it, like ``PLIC::CorrectiveFluxes``, once, before :math:`F` is updated.

Called separately, the two functions cut the flux volumes twice, and the cuts are most of their cost.
They depend only on :math:`F^n`, the face velocities and :math:`\Delta t`, so an overload of
``PLIC::ComputeEdgeStateAndFluxes`` gives all the fluxes from one set of cuts, with the arguments of
both, ``vel_face`` after ``vel``. A solver that advances the volume fraction before it has the face
velocity of its momentum scheme can also cut them once, in two calls:

.. code-block:: cpp

   // With the volume fraction: liquid fluxes, mass fluxes, and momentum fluxes near the interface
   PLIC::ComputeEdgeStateAndFluxes(bx, AMREX_D_DECL(fx, fy, fz), AMREX_D_DECL(ex, ey, ez),
                                   AMREX_D_DECL(mx, my, mz), AMREX_D_DECL(px, py, pz),
                                   F, vel, AMREX_D_DECL(umac, vmac, wmac), geom, dt,
                                   rho_l, rho_g, reconstruction);

   // Later, with the face velocity: the momentum fluxes away from the interface
   PLIC::FarFieldMomentumFluxes(bx, AMREX_D_DECL(px, py, pz), AMREX_D_DECL(mx, my, mz),
                                AMREX_D_DECL(vfx, vfy, vfz));

The first call marks the momentum fluxes of the faces away from the interface with
``PLIC::far_field_mark``, a quiet NaN, and ``FarFieldMomentumFluxes`` fills the marked faces, so
the solver may update :math:`F` in place in between. The fluxes are then those of the two separate
calls, to the bit. Call it on the same boxes as the first: a face left marked carries the NaN into
the momentum update. With a corrective velocity, call ``PLIC::CorrectiveMassMomentumFluxes`` between
the two, before :math:`F` is updated: the marked faces stay marked, and ``FarFieldMomentumFluxes``
fills them at their corrected mass fluxes.

``FarFieldMomentumFluxes`` takes any NaN in the first component of a momentum flux for the mark. A NaN
computed near the interface, from unfilled ghost cells of ``vel`` for instance, is then overwritten
rather than reaching the momentum update; a debug build asserts that there is none.

Each phase density is a value or a field, as for ``PLIC::SharpFaceDensity``: pass
``PhaseDensity::const_array(mfi)``. A field needs one filled ghost layer. A flux volume then carries
its liquid at the mean liquid density of its pieces, held within the liquid densities of the cells
they lie in, and likewise its gas; away from the interface it carries the density of the upwind cell.
Uniform fields give the fluxes of their values, to the bit. With fields that vary, as in a low Mach
solver, :math:`\rho^{n+1}` is the density at which the old phase densities are carried, not the
mixture of :math:`F^{n+1}` and the solver's new phase densities, which come from its equation of
state; how to reconcile the two is the solver's choice.

Reconstructions
---------------

``PLIC::FitPlanes`` fits the plane of each mixed cell, from the normal of the selected
reconstruction and the volume fraction of the cell:

=============== ===================================================================================
``youngs``      Youngs' finite-difference normal.
``myc``         Mixed Youngs-Centered normal (Aulisa et al., JCP 225, 2007).
``myc_height``  The height-function normal along the dominant direction of the Mixed
                Youngs-Centered normal, which is exact for a planar interface, and the latter where
                the heights are not defined. The most accurate of the three.
=============== ===================================================================================

On a structure one cell thick (a film, a gap, a filament or a drop), where the neighbors of a mixed
cell on both sides along some line are pure in the same phase, the gradient of :math:`F` is null or
noise. There every reconstruction takes the principal direction of the Hessian of :math:`F`
instead, which lies across the structure.

The geometric kernels in ``hydro_plic_K.H`` and ``hydro_plic_normals_K.H`` derive from Kynema-SGF
(formerly AMR-Wind), under its BSD 3-Clause License; the headers keep its copyright notice.

Adding a normal
---------------

A normal runs inside device kernels, so it is a template parameter rather than a virtual function.
Write a struct in ``hydro_plic_normals_K.H``, as described there, and give it a name in
``PLIC::dispatch_normal``, which every operator of the library selects its normal with.

Verification
------------

``Tests/PLIC`` checks the plane geometry, the normals, the plane fit, the wall ghost cells, the face
density and the momentum fluxes to round-off. It is also a small AMR solver over the library, with a
prescribed, discretely divergence-free velocity from a vector potential, and inputs for Zalesak's
disk, the single vortex, the 3D deformation field and a contact line. A run fails when its checks do
not hold. See its README for the expected results.
