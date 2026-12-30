.. include:: CustomCommands.rst

.. _plic:

Volume of fluid with PLIC
=========================

The ``PLIC`` directory provides geometric volume-of-fluid (VOF) transport with a piecewise-linear
interface calculation (PLIC), for any AMReX-based solver of two-phase flow. The two phases are
called liquid and gas. The state is the volume fraction :math:`F`, the fraction of each cell that
holds liquid, and it obeys

.. math::
   :label: plic-vof

   \frac{\partial F}{\partial t} + \nabla \cdot (\U F) = F \, \nabla \cdot \U,

whose right side vanishes for a divergence-free velocity, and where the liquid is incompressible
(:ref:`plic-divergence`). Discretized with cell averages, :math:`F` should keep three
properties that ordinary advection schemes lose: it should stay in :math:`[0,1]`, the liquid volume
should be conserved to round-off, and the interface should stay sharp, one cell thick, whatever the
distance it travels. Geometric VOF keeps all three by computing each flux as the exact volume of
liquid that crosses the face in a time step, from a reconstruction of the interface in every cell
it cuts.

Like Godunov, MOL and BDS, the library provides spatial operators and leaves the update of
:math:`F`, its ghost cells and the synchronization of the levels to the solver. In each time step
it

#. extends the interface through the walls into the ghost cells of :math:`F`
   (:ref:`plic-walls`);
#. reconstructs the interface in each mixed cell as a plane, from the volume fractions around it
   (:ref:`plic-reconstruction`);
#. computes the liquid crossing each face as the liquid inside the face's flux volume, the region
   swept through it over the step, with the unsplit scheme of :cite:`OwkesDesjardins2014`
   (:ref:`plic-advection`);
#. optionally gives the mass and momentum fluxes of the same flux volumes, for momentum in
   conservative form at a large density ratio :cite:`Rudman1998` (:ref:`plic-momentum`), and a face
   density for the projection that balances gravity at the interface :cite:`Francois2006`
   (:ref:`plic-projection`);
#. optionally gives the interface curvature and the surface tension force
   (:ref:`plic-surface-tension`).

These algorithms are in the PLIC namespace. For API documentation, see
`Doxygen: PLIC Namespace`_.

.. _`Doxygen: PLIC Namespace`: https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html

PLIC requires Cartesian coordinates and does not support embedded boundaries; ``PLIC::CheckMesh``
aborts on either. A solver that advects its scalars with ``HydroUtils`` can advect :math:`F` with
``advection_type = "PLIC"`` (:ref:`plic-hydroutils`). See :ref:`plic-limitations` for what the
library does not do.

.. note::

   With GNUmake, add the ``PLIC`` directory to the build, which defines ``HYDRO_USE_PLIC``; without
   it ``"PLIC"`` aborts in ``HydroUtils``. The name of the build directory does not depend on it, so
   after adding ``PLIC`` to an existing build, run ``make clean`` to rebuild ``Utils``. With CMake,
   ``PLIC`` is always built.


Notation
--------

The operators work in cell units: cell :math:`(i,j,k)` is the unit cube
:math:`[i,i+1]\times[j,j+1]\times[k,k+1]`, and a face velocity :math:`u` becomes its Courant number
:math:`c = u \, \Delta t / \Delta x_d` for a face normal to direction :math:`d`. In 2D the mesh is
one cell thick in :math:`z`, so that one set of kernels serves both dimensions.

The interface in a cell is the plane

.. math::
   :label: plic-plane

   \mathbf{m} \cdot \mathbf{x} = \alpha, \qquad \sum_d |m_d| = 1,

in the unit-cube coordinates :math:`\mathbf{x}` of the cell, with the liquid on the side
:math:`\mathbf{m} \cdot \mathbf{x} \le \alpha`: the normal :math:`\mathbf{m}` points out of the
liquid. A cell is *mixed* if :math:`\epsilon_p < F < 1 - \epsilon_p`, and *pure* otherwise. The
tolerance :math:`\epsilon_p` is :math:`10^{-8}` in double precision and :math:`10^{-4}` in single
precision, well above the noise that advection leaves in :math:`F`.

The reconstruction, which selects how :math:`\mathbf{m}` is computed, is passed by name, as
``advection_type`` is in ``HydroUtils``: ``"youngs"``, ``"myc"`` or ``"myc_height"``.


.. _plic-reconstruction:

Reconstruction (API ref. `PLIC::FitPlanes <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
--------------------------------------------------------------------------------------------------------------------------

In each mixed cell, a normal :math:`\mathbf{m}` is estimated from the volume fractions around the
cell, and the constant :math:`\alpha` is then fixed so that the plane holds the volume fraction of
the cell. ``PLIC::FitPlanes`` stores the plane of each mixed cell as four components
:math:`(m_x, m_y, m_z, \alpha)`, and zeros in pure cells. The flux and density operators fit their
own planes, so a solver needs ``FitPlanes`` only to inspect or reuse them.

Volume and plane constant
~~~~~~~~~~~~~~~~~~~~~~~~~

Reflecting the cell so that every component of :math:`\mathbf{m}` is non-negative, and sorting them
as :math:`m_1 \le m_2 \le m_3`, the liquid volume under the plane is the piecewise cubic of
:cite:`ScardovelliZaleski2000`,

.. math::
   :label: plic-volume

   \begin{aligned}
   V(\alpha) = \frac{1}{6 m_1 m_2 m_3} \Big[ \, \alpha^3
     &- \sum_{d=1}^{3} H(\alpha - m_d)\,(\alpha - m_d)^3 \\
     &+ \sum_{d=1}^{3} H(\alpha - m_{\max} + m_d)\,(\alpha - m_{\max} + m_d)^3 \, \Big],
   \end{aligned}

with :math:`H` the Heaviside function and :math:`m_{\max} = m_1 + m_2 + m_3 = 1`, for
:math:`0 \le \alpha \le 1/2`; the symmetry :math:`V(1 - \alpha) = 1 - V(\alpha)` gives the other
half. The library evaluates :math:`V` and its inverse :math:`\alpha(F)` in the closed forms of
:cite:`ScardovelliZaleski2000`, arranged as in :cite:`Kawano2016` so that they stay accurate when
one or two components of :math:`\mathbf{m}` vanish (a 2D or grid-aligned interface) or are tiny:
each range of :math:`F` between the breakpoints of :eq:`plic-volume` has its own expression, a
cube root, a square root or the trigonometric root of a cubic. Undoing the reflection, the plane constant in the cell
frame is

.. math::

   \alpha = \alpha(F) + \sum_d \min(0, m_d).

The same relations give the liquid in any sub-box of a cell, which the wall ghost cells and the
face density use.

Normals
~~~~~~~

=============== ======= ============================================================================
Name            Reads   Normal
=============== ======= ============================================================================
``youngs``      1 cell  Youngs' finite-difference gradient :cite:`Youngs1982`.
``myc``         1 cell  Mixed Youngs-Centered :cite:`Aulisa2007`.
``myc_height``  4 cells Height functions along the dominant direction of the MYC normal, and the
                        MYC normal where the heights are not defined. Exact for a planar interface;
                        the most accurate of the three.
=============== ======= ============================================================================

**Youngs.** :math:`\mathbf{m} = -\nabla F`, from weighted differences over the
:math:`3 \times 3 (\times 3)` block of the cell. In 2D,

.. math::

   m_x = (F_{i-1,j-1} + 2 F_{i-1,j} + F_{i-1,j+1}) - (F_{i+1,j-1} + 2 F_{i+1,j} + F_{i+1,j+1}),

and likewise :math:`m_y`; in 3D the weights are 1, 2 and 4 for the corner, edge and face neighbours
of each side. It is robust but not exact, even for a plane.

**Mixed Youngs-Centered (MYC).** Each direction :math:`d` gives a centered candidate: the interface
as a height along :math:`d`, :math:`m_d = \pm 1` toward the side with less liquid, and each
tangential component :math:`m_t` half the difference of the sums of :math:`F` over the 3-cell lines
along :math:`d` on either side of the cell. After :math:`L^1` normalization the candidate whose
height component is largest is kept, as the one whose direction is closest to the normal, unless the
largest component of the Youngs normal is smaller, an interface far from any grid plane, which
Youngs fits better. Candidates that tie, to round-off, are averaged, so that no direction is
preferred and the symmetries of the interface are kept. MYC is exact for a plane at small slopes
relative to its height direction.

**Height functions** (``myc_height``). For the direction :math:`d` of the largest component of the
MYC normal, the heights of the interface are the sums of :math:`F` over 7-cell columns along
:math:`d`, through the cell and its tangential neighbours, centered on the row
:math:`r \in \{-1, 0, 1\}` where the column through the cell crosses the interface. Their
centered differences give the normal,

.. math::
   :label: plic-height

   H_{\mathbf{i}} = \sum_{s=-3}^{3} F_{\mathbf{i} + (r + s)\,\mathbf{e}_d}, \qquad
   m_t = \frac{1}{2}\left(H_{\mathbf{i} - \mathbf{e}_t} - H_{\mathbf{i} + \mathbf{e}_t}\right),
   \qquad m_d = \sigma,

with :math:`\sigma = +1` if the liquid lies on the low side of the columns and :math:`-1` otherwise.
This is exact for a planar interface whose slopes relative to :math:`d` are at most 1, which holds
for the dominant direction. A column is a height only if it runs from pure liquid to pure gas, with
:math:`F` monotone in between, in the orientation of the center column; where one is not (a thin or
strongly curved structure), the MYC normal is kept. Where the MYC components tie, the normals of
the tied directions are averaged, and the MYC normal is kept unless the heights hold along each.
Columns that reach 4 cells from the cell make the stencil wider than the other schemes'.

**Thin structures.** On a structure one cell thick (a film, a gap, a filament or a drop), where the
neighbours of a mixed cell on both sides along some line are pure in the same phase, the gradient
of :math:`F` is null or noise. There every reconstruction takes the eigenvector of the largest
eigenvalue, in magnitude, of the Hessian of :math:`F` from central differences, which lies across
the structure; a cell counts as such where its depth below its pure neighbours along a line exceeds
8 times the change of :math:`F` across it along any line, which keeps the gradient at the tips of
drops down to a radius of 0.6 cells. Eigenvectors are oriented by a fixed reference direction, so
that the cells along a structure agree.

Ghost cells
~~~~~~~~~~~

An operator reads one more cell than its normal, for the planes of the first ghost layer, so
:math:`F` needs ``PLIC::nGrowF(reconstruction)`` filled ghost cells: 2 for ``youngs`` and ``myc``,
5 for ``myc_height``. They should

- use ``amrex::cell_cons_interp`` at coarse/fine boundaries, which keeps :math:`F` in :math:`[0,1]`;
- be filled with the ``BCRec`` of :math:`F`, as for any other scalar, and then passed with that
  ``BCRec`` to ``PLIC::FillWallGhosts``.


.. _plic-walls:

Wall ghost cells (API ref. `PLIC::FillWallGhosts <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
-----------------------------------------------------------------------------------------------------------------------------------------

Extrapolated ghost cells beyond a wall make the interface meet the wall at 90 degrees, and the
inconsistent normals near the wall unbalance gravity at a tilted interface. ``PLIC::FillWallGhosts``
overwrites them by extending the planes of the interior interface through the wall instead, which
gives a free contact line: the interface meets the wall at whatever angle it has. At an outflow it
continues the interface smoothly. It reads the boundary condition of each domain face:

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

**The plane of a wall cell.** For each wall cell :math:`w`, the cells within
``PLIC::wall_nsearch`` :math:`= 9` cells of it along the wall are searched, nearest first by their
distance in cells, for an interface plane, in three tiers:

#. the planes of the selected reconstruction in mixed cells from 1 to its stencil width inside the
   wall layer, whose stencil reads no ghost cells;
#. failing those (an interface below about 26.6 degrees from the wall, or near another wall, for
   ``myc_height``), the MYC planes of mixed cells below the wall layer, which are exact there;
#. failing those (an interface that runs inside the wall layer near the contact line, below about
   :math:`\arctan(1/9)`), a one-sided height function in the wall layer: with the layer inside it
   pure, the volume fraction of a wall cell is the height of the interface at its center, measured
   from the wall, and centered differences of those heights along the wall give the slopes.

All the equally near cells of the first tier that gives one contribute their plane, moved into the
coordinates of :math:`w` and summed, so that no direction along the wall is preferred.

**The ghost value.** A ghost cell :math:`g` beyond :math:`w` takes the change of the plane's volume
from :math:`w`,

.. math::
   :label: plic-wall-ghost

   F_g = \min\big(1, \max\big(0,\; F_w + V_g - V_w\big)\big),

with :math:`V_g` and :math:`V_w` the liquid of the plane in :math:`g` and :math:`w`. That is the
volume of the plane in :math:`g` for a planar interface, and the value of the wall cell where the
plane does not vary across the wall, so that a flow uniform normal to the wall stays uniform. A wall
cell with no plane within the search gives its ghost cells its own value: at a shallow angle the
extended plane would cross the ghost layers further from the contact line, where no reconstruction
stencil of an interface cell reaches.

**Edges and corners.** The ghost cells are filled in phases by the number of walls they lie beyond:
faces, then edges, then corners. In each phase a wall extends its planes across itself only, from its
wall cells filled in the phase before, and a ghost cell beyond several walls takes the mean over
those that extend a plane to it. For a planar interface that is the plane, and for an interface
uniform along a wall (a 2D flow extruded through a 3D domain) the value of the ghost cell next to it,
so that the interface stays uniform at the edges.

A ghost value depends on cells further along the wall than one box holds, so ``FillWallGhosts``
works on a whole level, on a copy of the boxes that touch a wall extended through it. Its result
depends neither on the box layout nor on the order of the faces.


.. _plic-advection:

Advection (API ref. `PLIC::ComputeEdgeStateAndFluxes <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
----------------------------------------------------------------------------------------------------------------------------------------------

``PLIC::ComputeEdgeStateAndFluxes`` gives the fluxes and edge states of :math:`F` on the faces of a
box, with the unsplit geometric fluxes of :cite:`OwkesDesjardins2014`. It is called in the solver's
own ``MFIter`` loop, as ``Godunov::ComputeEdgeState`` is, and its fluxes follow the same convention
as those of ``HydroUtils::ComputeFluxesOnBoxFromState``: a flux is the edge state times the face
velocity, times the face area if ``fluxes_are_area_weighted``, and the solver updates

.. math::
   :label: plic-update

   F^{n+1} = F^n - \Delta t \, \nabla \cdot \mathbf{flux}.

Every face of the box is written, so in a tiled ``MFIter`` loop two tiles write the faces between
them (the same values): with OpenMP, give each tile its own face arrays, or loop without tiling.

Flux volumes
~~~~~~~~~~~~

The liquid crossing a face over the step is the liquid inside its *flux volume*, the region swept
through the face: bounded by the face, by its corners traced back along the flow over
:math:`\Delta t`, and by the surfaces joining the two. It is built in four steps.

**Tracing the mesh nodes.** Each mesh node :math:`\mathbf{x}_n` near the interface is traced back
over the step by the midpoint rule, in cell units,

.. math::
   :label: plic-trace

   \mathbf{x}_n' = \mathbf{x}_n - \mathbf{c}\big(\mathbf{x}_n - \tfrac{1}{2}\mathbf{c}(\mathbf{x}_n)\big),

where :math:`\mathbf{c}(\mathbf{x})` is the velocity in Courant numbers, each component the
multilinear interpolation of the face velocities normal to it. A node reads the faces up to one
beyond it in each direction, and none beyond a domain face that is not periodic, whose faces on the
boundary stand in for them. The arithmetic is relative to the node, so every box that holds it, and
its periodic images, get the same position to the bit.

**The flux volume as tetrahedra.** For the face with corners :math:`a, b, c, e`, counterclockwise
about the face normal, and traced corners :math:`a', b', c', e'`, the boundary of the flux volume
is triangulated: the face, the traced face, and the four side surfaces between them. Its signed
volume is the sum of the 8 tetrahedra joining corner :math:`a` to the outward triangles that do not
touch it. The diagonal of each side surface joins the traced lower node of its mesh edge to the
upper node, which depends only on the mesh edge, so that neighbouring faces share the side surface
exactly and the flux volumes tile without gaps or overlaps. This replaces the tabulated partition of
:cite:`OwkesDesjardins2014`; any closed oriented triangulation gives the right signed volume,
including flux volumes that cross themselves.

**Matching the face velocity.** The traced corners alone give a volume close to, but not equal to,
the Courant number :math:`c` of the face. Two tetrahedra are added from an apex :math:`o` over the
centroid of the traced face to its two triangles; their volume is linear in the normal coordinate
of :math:`o`, which is solved for so that the total signed volume is exactly :math:`c`
:cite:`OwkesDesjardins2014`. The volumes swept through the faces of a cell then add up to
:math:`\Delta t` times the discrete divergence of the face velocities, whatever it is: the method
adds no divergence of its own, and the update :eq:`plic-update` keeps a pure cell pure wherever that
divergence is zero, as it is everywhere after an incompressible MAC projection. The apex is held within one cell of the face. Where the
traced face has almost no extent normal to the face, as under strong shear, the apex would lie far
beyond, and the flux volume falls short of :math:`c`; its liquid is then taken as :math:`c` times
the liquid fraction of what remains, so that a face in pure liquid still carries :math:`c`.

**Cutting.** Each tetrahedron is cut along the mesh planes into pieces that each lie in one cell,
with an explicit stack for GPUs. The liquid of a piece in a pure cell is all or none of its volume;
in a mixed cell, the piece is cut by the cell's plane in closed form: with one vertex on the liquid
side, the liquid is the volume of the tetrahedron times the product of the fractions of the three
edges from that vertex up to the plane; with one vertex on the gas side, the rest; with two on each
side, the prism between them. The signed sum over all pieces is the liquid :math:`L` crossing the
face, as a volume in cell units.

A Courant number below 1 keeps each flux volume within the cells around its face, which bounds the
cuts. The cuts are most of the cost, and are skipped where they are not needed: a face neither of
whose cells lies within one cell of a mixed cell carries :math:`c` if its upwind cell is liquid and
nothing otherwise, as does a flux volume whose bounding box lies in pure cells of one phase.

Fluxes and edge states
~~~~~~~~~~~~~~~~~~~~~~

From the liquid :math:`L` and the Courant number :math:`c` of a face normal to direction :math:`d`,

.. math::
   :label: plic-flux

   \mathrm{flux} = \frac{\Delta x_d}{\Delta t} \, L \; (\times A_d), \qquad
   F_{\mathrm{edge}} = \begin{cases}
     \min\big(1, \max(0, L/c)\big), & c \ne 0, \\
     F_{\mathrm{up}}, & c = 0,
   \end{cases}

with :math:`F_{\mathrm{up}}` the volume fraction of the upwind cell, held to :math:`[0,1]`, so that
:math:`\mathrm{flux} = F_{\mathrm{edge}} \, u` wherever :math:`L/c` lies in :math:`[0,1]`. Where
shear folds a flux volume onto itself, so that its net volume nearly cancels, :math:`L/c` can leave
:math:`[0,1]`: the edge state is held to it, and it is the flux, not the edge state times
:math:`u`, that conserves :math:`F`.

**Properties.** The update :eq:`plic-update` conserves the liquid volume to round-off and, as the
flux volumes tile, keeps :math:`F` in :math:`[0,1]` up to round-off, without clipping. The exception
is a face whose flux volume falls short of its Courant number: a cell full of one phase stays full
there, but next to the interface :math:`F` can leave :math:`[0,1]` by more than round-off. Each flux
depends only on data around its face, computed in coordinates relative to the face, so boxes
sharing a face, and periodic images, get the same flux to the bit.

**Requirements.** The face velocities must be at :math:`t^{n+1/2}`, with the discrete divergence
the solver intends (zero, or that of :ref:`plic-divergence`) and the same on faces shared by boxes
(as after a MAC projection), with one filled ghost layer, and the
face Courant number :math:`|u| \Delta t / \Delta x_d` below 1 on the faces of the box and its first
ghost faces. That is checked in every build, box by box. The check waits for the GPU, so that the
boxes of the loop do not overlap: on GPUs, check the level once with ``PLIC::CheckCourantNumber``
before the loop and pass ``check_courant = false``. The time step must be positive. No ghost face
beyond a domain face that is not periodic is read, whatever its boundary condition, so an inflow
profile in those ghost faces is not seen: the faces on the domain boundary stand in for them.

.. _plic-divergence:

Non-zero divergence
~~~~~~~~~~~~~~~~~~~

A low Mach solver projects onto :math:`\nabla \cdot \U = S`, from heating, composition or phase
change, rather than zero. The fluxes need no change. Each flux volume holds exactly the Courant
number of its face, so the flux volumes of a cell add up to :math:`\Delta t \, S`, the discrete
divergence that the projection imposed, and as they tile, :eq:`plic-update` gives each cell the
liquid of the region that the flow carries into it over the step. Then:

- the liquid volume is conserved to round-off, whatever :math:`S`;
- with an incompressible liquid, the usual case, :math:`S = 0` in the liquid, where :eq:`plic-vof`
  has no source: pure liquid cells stay pure, pure gas cells stay empty whatever :math:`S`, and gas
  that expands or contracts in a mixed cell moves the interface through the fluxes, with no source
  term in :eq:`plic-update`;
- where :math:`S > 0` the region carried into a cell is smaller than the cell, and :math:`F` stays in
  :math:`[0,1]` up to round-off, in mixed cells too. Where :math:`S < 0` in a cell that holds
  liquid, it is larger, and :math:`F` can exceed 1 by more than round-off: the library does not
  clip it;
- a liquid that dilates itself, at a rate :math:`S_l` per unit liquid volume, gains volume that no
  flux carries: the solver adds :math:`\Delta t \, F \, S_l` to :eq:`plic-update`.

The mass and momentum fluxes (:ref:`plic-momentum`) need no change either, as they carry the mass
of the same flux volumes. With constant phase densities, :math:`\rho^{n+1}` then falls short of the
mixture density of :math:`F^{n+1}` by :math:`\Delta t \, \rho_g S` where the gas dilates: the change
of the gas density, which the solver's equation of state gives, as for phase densities that vary.
``HydroUtils`` does not read ``divu`` for ``"PLIC"``, as the fluxes do not need it.

AMR and time stepping
~~~~~~~~~~~~~~~~~~~~~

With one time step on all levels, a solver

#. computes the fluxes of each box of each level;
#. averages the fine fluxes onto the coarse faces under them (``amrex::average_down_faces``);
#. updates :math:`F` on each level with :eq:`plic-update`, averages it down, and fills its ghost
   cells.

A subcycling solver advances each level on its own, and refluxes with the same fluxes: with rates,
the time factor of the ``FluxRegister`` is :math:`\Delta t`, as for any other scalar.

.. note::

   Keep the interface on the finest level, by tagging the cells for which ``PLIC::interface_band``
   holds: flux volumes do not tile across coarse/fine boundaries, which must stay in pure cells. With
   subcycling, the reflux corrections then fall in pure cells too.

.. _plic-corrective:

Corrective velocities (API ref. `PLIC::CorrectiveFluxes <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A multilevel synchronization may advect with a corrective face velocity :math:`u_{\mathrm{flux}}` that
differs from the :math:`u^{\mathrm{MAC}}` the flux volumes were traced with. ``PLIC::CorrectiveFluxes``
rewrites the fluxes on the faces where the two differ, bit for bit, as
:math:`\mathrm{flux} = f_e \, u_{\mathrm{flux}} \, (\times A_d)`, with

.. math::
   :label: plic-corrective

   f_e = \begin{cases}
     F_{\mathrm{edge}}, & u^{\mathrm{MAC}} u_{\mathrm{flux}} > 0, \\
     F_{\mathrm{up}}, & \text{otherwise},
   \end{cases}

where :math:`F_{\mathrm{up}}` is the volume fraction of the upwind cell of
:math:`u_{\mathrm{flux}}`, held to :math:`[0,1]`. The edge states are upwinded by :math:`u^{\mathrm{MAC}}`,
so where :math:`u_{\mathrm{flux}}` has the other sign, or :math:`u^{\mathrm{MAC}}` is zero, the flux takes
the upwind cell of :math:`u_{\mathrm{flux}}` instead: it never draws
on the downwind cell, as :math:`F` must stay in :math:`[0,1]`. The edge states are not changed. The
choice is made face by face, so the boxes sharing a face get the same flux, and a direction whose
:math:`u_{\mathrm{flux}}` is the :math:`u^{\mathrm{MAC}}` array itself is skipped.

.. _plic-hydroutils:

Through ``HydroUtils``
~~~~~~~~~~~~~~~~~~~~~~

A solver that advects its scalars with ``HydroUtils::ComputeFluxesOnBoxFromState`` can advect
:math:`F` with the same call and ``advection_type = "PLIC"``, with ``ncomp = 1``, ``iconserv = 1``
and ``is_velocity = false``. It uses the ``myc_height`` reconstruction:

- on the faces where ``u_flux`` equals ``u_mac`` bit for bit (every face, with the overloads without
  ``u_flux``), it gives the edge states and the geometric fluxes of
  ``PLIC::ComputeEdgeStateAndFluxes``, to the bit;
- on the faces where a corrective ``u_flux`` differs, even by round-off, the fluxes are those of
  ``PLIC::CorrectiveFluxes`` (:ref:`plic-corrective`), unlike the other schemes, which take the
  edge state times ``u_flux`` whatever its sign. The face arrays keep PLIC's edge states;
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
ghost cells and the face density come from other normals than the fluxes (or :math:`F` has too few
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
``HydroUtils::ExtrapVelToFaces`` does not accept it: the velocity is predicted with another scheme.


.. _plic-projection:

Face density (API ref. `PLIC::SharpFaceDensity <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
-----------------------------------------------------------------------------------------------------------------------------------

The solver owns the projection, whose face coefficient for a variable density is
:math:`1/\rho_f` (see :ref:`mac_proj`). With the mixture density of :math:`F` averaged to the faces,
:math:`\rho_f \mathbf{g}` is not a discrete gradient across a tilted interface, and the projection
cannot balance gravity there: a fluid at rest acquires spurious currents. ``PLIC::SharpFaceDensity``
gives instead

.. math::
   :label: plic-face-density

   \rho_f = \rho_g + (\rho_l - \rho_g) \, \phi_f,

where :math:`\phi_f` is the liquid fraction of the segment joining the centers of the two cells
beside the face, from the plane of each cell for its half. Along a half segment
:math:`\psi = \mathbf{m}\cdot\mathbf{x} - \alpha` is linear, negative in the liquid, so its liquid
fraction follows from the values of :math:`\psi` at the cell center and at the face; a pure cell
gives 0 or 1. For a planar interface :math:`\phi_f` is exact, and :math:`\rho_f \mathbf{g}` is then
a discrete gradient: the hydrostatic balance of a balanced-force projection :cite:`Francois2006`.
Over several volume fractions, such as :math:`F^n` and :math:`F^{n+1}` for :math:`t^{n+1/2}`,
:math:`\phi_f` is their mean. Each face gets one value, synchronized across boxes and periodic
images, as the projection operator must be conservative and symmetric. On several AMR levels it is
called on each level; the projection averages the coefficients of a fine level down onto the
coarse faces it covers.

Each phase density is a value or a cell-centered field (``PLIC::PhaseDensity``), for a low Mach
solver whose gas density follows its temperature and composition. A field is the density of that
phase, not the mixture density: the solver defines it in every cell, extended across the interface,
with one filled ghost layer, and a face takes the arithmetic mean of the two cells beside it. A
phase density that varies along gravity is then balanced exactly away from the interface, and to
:math:`|\nabla\rho|\, h / 8` on the faces the interface cuts, as the phase's part of the segment has
its mean density at its own middle rather than at the face.


.. _plic-surface-tension:

Surface tension
---------------

The library gives the interface curvature and the surface force on the MAC faces. As for the rest of
the library, the solver owns the time integration. The curvature requires cubic cells.

Curvature (API ref. `PLIC::ComputeCurvature <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``PLIC::ComputeCurvature`` gives the sum :math:`\kappa` of the principal curvatures, positive for a
drop, in the cells around the interface. Each cell takes the first of these that is defined:

#. the curvature of the height function, second-order, trying the directions from the one closest to
   the interface normal, with the mean over directions equally close. The rows of each column follow
   the interface by up to one cell;
#. on a structure one cell thick, a fixed curvature: zero for a film, whose two sides cancel, and that
   of a radius of one cell for a filament or a drop;
#. that of a least-squares parabola, or paraboloid in 3D, through the interface points of the
   :math:`3^d` cells around it :cite:`Popinet2009`: the heights where there are enough of them, and
   points of the reconstructed planes otherwise;
#. the average of the height-function curvatures of its neighbors whose interface faces the same way,
   over :math:`3^d` cells, then :math:`5^d`;
#. the divergence of the interface normal, for structures too small for the others.

The average comes after the parabola because the neighbors of a ripple of the grid scale have the
opposite curvature, so that the surface tension would drive the ripple. Next to a wall or outflow, where
the parabola has points on one side only, it comes first.

The curvature is limited to :math:`(d - 1) / \Delta x`, that of a drop of a radius of one cell. The
ghost cells that ``PLIC::FillWallGhosts`` fills hold planes, which have no curvature: next to such a
wall or outflow, a cell takes the curvature of its neighbors inside the domain, first-order. The angle
at which the interface meets the wall is not imposed. The ghost cells that ``FillWallGhosts`` keeps, such as
those of a symmetry plane, are used as they are.

The height functions of a circle are defined in most cells from about 5 cells per radius; those of a
sphere are not in about a tenth of the cells at 13, near the diagonals of the grid. The volume fraction needs
``PLIC::nGrowCurvature()`` filled ghost cells. The curvature amplifies noise in :math:`F` by
:math:`1/\Delta x`: initialize it with ``PLIC::smooth_cell_fraction`` rather than by sampling.

Surface force (API ref. `PLIC::ComputeSurfaceForce <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The force per unit volume on a face is

.. math::
   :label: plic-surface-force

   \mathbf{f} = \sigma \kappa \nabla F + \nabla_s \sigma \, |\nabla F|, \qquad
   \nabla_s = (\mathbf{I} - \mathbf{n}\mathbf{n}) \cdot \nabla, \qquad
   \mathbf{n} = \nabla F / |\nabla F|.

The first term uses the two-point difference of :math:`F` that the projection uses for the pressure, so
that a pressure jump :math:`\sigma\kappa` balances it exactly where :math:`\sigma\kappa` is uniform
:cite:`Francois2006`. The curvature of a face is the mean of its two cells if both or neither are
mixed, and that of the mixed one otherwise. The balance needs the projection and the force to share the
same faces: a solver adds :math:`\tau\mathbf{f}/\rho_f` to the face velocity before the MAC
projection, with the :math:`\rho_f` of that projection.

The second term is the Marangoni force, along the interface, of a surface tension that varies with the
temperature or the composition. It vanishes when :math:`\sigma` is uniform. The coefficient is a
cell-centered field, zero in the cells where the surface tension is off.

An explicit force limits the time step to that of the shortest capillary wave
:cite:`Brackbill1992`,

.. math::
   :label: plic-capillary-dt

   \Delta t < C \sqrt{\frac{(\rho_l + \rho_g) \, \Delta x^3}{\sigma}},

with a constant :math:`C` that depends on the time integration.

Form :eq:`plic-surface-force` balances the pressure, but the forces on a closed interface do not sum to
zero exactly, as noted in :cite:`Popinet2009`: a moving drop slowly gains or loses momentum, by an amount
that vanishes with the resolution.


.. _plic-momentum:

Mass and momentum (API ref. `PLIC::ComputeMassMomentumFluxes <https://amrex-fluids.github.io/amrex-hydro/Doxygen/html/namespacePLIC.html>`__)
-----------------------------------------------------------------------------------------------------------------------------------------------

With a large density ratio, momentum advected in conservative form must move with the mass that
carries it. A gas cell next to the interface that receives liquid momentum with a gas mass, or the
reverse, gets a velocity error of the order of the density ratio, which grows into spurious
velocities at the interface :cite:`Rudman1998`. ``PLIC::ComputeMassMomentumFluxes`` gives the mass
and momentum fluxes of the same flux volumes as ``PLIC::ComputeEdgeStateAndFluxes``, called in the
same ``MFIter`` loop with the same arguments. With constant phase densities and :math:`\rho^n` the
mixture density of :math:`F^n` (``PLIC::mixture``), the solver updates

.. math::
   :label: plic-mass-momentum

   \rho^{n+1} = \rho^n - \Delta t \, \nabla \cdot \mathbf{mflux}, \qquad
   (\rho \U)^{n+1} = (\rho \U)^n - \Delta t \, \nabla \cdot \mathbf{pflux},

and, for a divergence-free velocity, :math:`\rho^{n+1}` is then the mixture density of
:math:`F^{n+1}` to round-off, so a uniform velocity stays uniform across the interface whatever the density ratio.

**Near the interface.** Each piece of a flux volume lies in one cell and carries, besides its liquid
volume :math:`l_p` and gas volume :math:`g_p`, the phase densities :math:`\rho_{l,p}, \rho_{g,p}`
and the velocity :math:`\U_p` of that cell. In cell units, the mass and momentum crossing the face
are

.. math::
   :label: plic-mass-pieces

   M = \bar\rho_l \, L + \bar\rho_g \, (c - L), \qquad
   \mathbf{P} = M \, \bar{\U}, \qquad
   \bar{\U} = \frac{\sum_p (\rho_{l,p} l_p + \rho_{g,p} g_p) \, \U_p}{\sum_p (\rho_{l,p} l_p + \rho_{g,p} g_p)},

with :math:`\bar\rho_l = \sum_p \rho_{l,p} l_p / \sum_p l_p` the mean liquid density of the pieces,
likewise :math:`\bar\rho_g`, each mean held within the densities it is taken over (the density of
the upwind cell without a piece of that phase), and each component of :math:`\bar{\U}` held within
those of the pieces. The mean is taken whatever the net volume of the pieces: where shear folds a
flux volume onto itself, liquid one way and gas the other can carry a large net mass through a face
of tiny Courant number. Where the signed masses of the pieces cancel to round-off, :math:`\bar{\U}`
is weighted by their absolute masses instead, and without a piece it is the upwind velocity. The fluxes are
:math:`\Delta x_d / \Delta t` times these, as in :eq:`plic-flux`. Weighting :math:`L` and
:math:`c - L` rather than the pieces themselves makes the mass consistent with the liquid flux where
a flux volume falls short of its Courant number; taking the momentum as the mass times a mean
velocity keeps a uniform velocity uniform whatever the densities of the pieces.

**Away from the interface.** The flux volume lies in one phase, and carries the density of the
upwind cell and a face velocity ``vel_face`` given by the solver, such as the upwind value or the
edge state of its velocity scheme: :math:`M = \rho_{\mathrm{up}} c`, :math:`\mathbf{P} = M \,
\U_{\mathrm{face}}`.

**Phase densities.** Each is a value or a field, as for ``PLIC::SharpFaceDensity``: pass
``PhaseDensity::const_array(mfi)``. A field needs one filled ghost layer. Uniform fields give the
fluxes of their values, to the bit. With fields that vary, as in a low Mach solver,
:math:`\rho^{n+1}` is the density at which the old phase densities are carried, not the mixture of
:math:`F^{n+1}` and the solver's new phase densities, which come from its equation of state; how to
reconcile the two is the solver's choice. The velocity needs ``AMREX_SPACEDIM`` components and one
filled ghost layer.

**One set of cuts.** Called separately, the two functions cut the flux volumes twice, and the cuts
are most of their cost. They depend only on :math:`F^n`, the face velocities and :math:`\Delta t`,
so an overload of ``PLIC::ComputeEdgeStateAndFluxes`` gives all the fluxes from one set of cuts,
with the arguments of both, ``vel_face`` after ``vel``. A solver that advances the volume fraction
before it has the face velocity of its momentum scheme can also cut them once, in two calls:

.. code-block:: cpp

   // With the volume fraction: the liquid and mass fluxes, and the
   // momentum fluxes near the interface
   PLIC::ComputeEdgeStateAndFluxes(bx, AMREX_D_DECL(fx, fy, fz), AMREX_D_DECL(ex, ey, ez),
                                   AMREX_D_DECL(mx, my, mz), AMREX_D_DECL(px, py, pz),
                                   F, vel, AMREX_D_DECL(umac, vmac, wmac), geom, dt,
                                   rho_l, rho_g, reconstruction);

   // Later, with the face velocity: the momentum fluxes elsewhere
   PLIC::FarFieldMomentumFluxes(bx, AMREX_D_DECL(px, py, pz), AMREX_D_DECL(mx, my, mz),
                                AMREX_D_DECL(vfx, vfy, vfz));

The first call marks the momentum fluxes of the faces away from the interface with
``PLIC::far_field_mark``, a quiet NaN, and ``PLIC::FarFieldMomentumFluxes`` fills the marked faces,
so the solver may update :math:`F` in place in between. The fluxes are then those of the two
separate calls, to the bit. Call it on the same boxes as the first: a face left marked carries the
NaN into the momentum update. With a corrective velocity, call
``PLIC::CorrectiveMassMomentumFluxes`` between the two, before :math:`F` is updated: the marked faces
stay marked, and ``PLIC::FarFieldMomentumFluxes`` fills them at their corrected mass fluxes.

``PLIC::FarFieldMomentumFluxes`` takes any NaN in the first component of a momentum flux for the
mark. A NaN computed near the interface, from unfilled ghost cells of ``vel`` for instance, is then
overwritten rather than reaching the momentum update; a debug build asserts that there is none.

**Corrective velocities.** Where ``PLIC::CorrectiveFluxes`` (or ``HydroUtils`` with ``u_flux``)
rewrites the volume fraction fluxes, the mass and momentum fluxes must follow, or
:math:`\rho^{n+1}` is no longer the mixture density of :math:`F^{n+1}` on those faces.
``PLIC::CorrectiveMassMomentumFluxes`` does that, with the same :math:`u^{\mathrm{MAC}}` and
:math:`u_{\mathrm{flux}}`: on the faces where they differ,

.. math::

   \mathrm{mflux} = \big(\rho_l f_e + \rho_g (1 - f_e)\big) \, u_{\mathrm{flux}} \; (\times A_d), \qquad
   \mathrm{pflux} = \mathrm{mflux} \; \U_c,

with :math:`f_e` from :eq:`plic-corrective` and the phase densities of the upwind cell of
:math:`u_{\mathrm{flux}}`. The velocity :math:`\U_c` is that of where the mass comes from. Where
:math:`u_{\mathrm{flux}}` has the sign of :math:`u^{\mathrm{MAC}}`, the face keeps its velocity,
:math:`\mathrm{pflux}/\mathrm{mflux}` before the correction: :math:`\bar{\U}` near the interface,
``vel_face`` away from it. A face still marked with ``PLIC::far_field_mark`` stays marked. Where
:math:`u_{\mathrm{flux}}` is reversed, or :math:`u^{\mathrm{MAC}}` is zero, :math:`\U_c` is the cell velocity ``vel``
of the upwind cell of :math:`u_{\mathrm{flux}}`. The function reads :math:`F^n` and the uncorrected fluxes, so
call it, like ``PLIC::CorrectiveFluxes``, once, before :math:`F` is updated.

All the mass and momentum functions follow the conventions of ``PLIC::ComputeEdgeStateAndFluxes``,
take its ``check_courant``, and their fluxes are averaged down or refluxed in the same way.


.. _plic-solver:

A time step
-----------

The library leaves the time integration to the solver. One step of a single-level solver that
advects :math:`F` with PLIC and projects with the face density of :ref:`plic-projection` might read:

.. code-block:: cpp

   // F at t^n, with nGrowF(reconstruction) ghost cells filled as for any scalar
   // (cell_cons_interp at coarse/fine boundaries), then extended through the walls
   PLIC::FillWallGhosts(F, geom, bcrec_F, reconstruction);

   // umac at t^{n+1/2}: predicted with Godunov, MOL or BDS, then MAC projected with the
   // coefficient 1 / rho_face from PLIC::SharpFaceDensity

   // On GPUs, check the Courant number once for the level
   PLIC::CheckCourantNumber(AMREX_D_DECL(umac[0], umac[1], umac[2]), geom, dt);

   // No tiling: every face of bx is written
   for (MFIter mfi(F); mfi.isValid(); ++mfi) {
       const Box& bx = mfi.validbox();
       PLIC::ComputeEdgeStateAndFluxes(bx,
           AMREX_D_DECL(flux[0].array(mfi), flux[1].array(mfi), flux[2].array(mfi)),
           AMREX_D_DECL(face[0].array(mfi), face[1].array(mfi), face[2].array(mfi)),
           F.const_array(mfi),
           AMREX_D_DECL(umac[0].const_array(mfi), umac[1].const_array(mfi),
                        umac[2].const_array(mfi)),
           geom, dt, reconstruction,
           /*fluxes_are_area_weighted=*/false, /*check_courant=*/false);
   }

   // F^{n+1} = F^n - dt div(flux); on several levels, average the fluxes down first

For momentum in conservative form, the same loop calls the mass and momentum overload of
``PLIC::ComputeEdgeStateAndFluxes`` instead, and the solver updates :math:`\rho` and
:math:`\rho\U` with :eq:`plic-mass-momentum`. ``Tests/PLIC`` holds a complete AMR driver over the
library, with one time step on all levels.


Extending the library
---------------------

**Adding a normal.** A normal runs inside device kernels, so it is a template parameter rather than
a virtual function. Write a struct in ``hydro_plic_normals_K.H``, as described there, and give it a
name in ``PLIC::dispatch_normal``, which every operator of the library selects its normal with. Its
``stencil`` sets ``nGrowF``; a stencil wider than one cell also needs ``reach``, which the wall fill
uses to take only planes whose stencil reads no ghost cells.

The geometric kernels in ``hydro_plic_K.H`` and ``hydro_plic_normals_K.H`` derive from Kynema-SGF
(formerly AMR-Wind), under its BSD 3-Clause License; the headers keep its copyright notice.


Verification
------------

``Tests/PLIC`` checks the plane geometry, the normals, the plane fit, the wall ghost cells, the face
density and the mass and momentum fluxes, each to round-off. It is also a small AMR solver over the
library, with a prescribed velocity from a vector potential, discretely divergence-free, to which a
band of expanding gas can be added, and inputs for Zalesak's disk :cite:`Zalesak1979`, the time-reversed single vortex :cite:`RiderKothe1998`, the
3D deformation field of :cite:`LeVeque1996`, a contact line and a non-zero divergence. Each returns to its initial shape
after one period, so the shape error is the :math:`L^1` difference from the initial volume fraction.
A run fails when its checks do not hold. With 3 levels and ``myc_height``:

========================= =========================================== ==============
Input                     Case                                        L1 shape error
========================= =========================================== ==============
``inputs.2d.vortex``      single vortex, through ``HydroUtils``       1.39e-4
``inputs.2d.zalesak``     slotted disk, one revolution                4.49e-4
``inputs.2d.wall_vortex`` circle cut by a wall, a free contact line   6.17e-4
``inputs.3d.deform``      sphere in the deformation field             5.95e-4
``inputs.2d.expand``      circle beside a band of expanding gas       1.11e-5
========================= =========================================== ==============

In ``inputs.2d.expand`` the circle, in a weaker vortex, is pushed by gas whose discrete divergence
is 1 in the band and 0 elsewhere, and which contracts again in the second half of the period: the
shape error is that without the band (1.17e-5), as the method adds no divergence of its own.
``inputs.2d.dilate`` expands both phases, on one level, so that every cell of the circle becomes
mixed: the liquid volume is conserved, and :math:`F` stays in :math:`[0,1]`, to round-off.

On uniform grids the single vortex converges at about second order (1.87e-3, 4.66e-4 and 1.39e-4
on :math:`64^2`, :math:`128^2` and :math:`256^2` cells); Zalesak's disk is limited to about first
order by its unresolved corners, as expected of PLIC schemes. In every case the liquid volume is
conserved to about 1e-15 per step, :math:`F` leaves :math:`[0,1]` by round-off only, and the results
do not depend on the box layout or the number of ranks. See ``Tests/PLIC/README.md`` for every check
and its expected result.


.. _plic-limitations:

Limitations
-----------

- **Geometry.** Cartesian coordinates only, and no embedded boundaries: neither the plane geometry
  nor the flux volumes account for cut cells or R-Z volumes.
- **AMR.** The interface must stay on the finest level, as the flux volumes do not tile across
  coarse/fine boundaries.
- **Contact lines.** At a wall the contact line is free: there is no prescribed static or dynamic
  contact angle.
- **Surface tension.** The curvature needs cubic cells. The surface force does not conserve momentum to round-off, and
  the curvature of a drop is in error by about 3% at 4 cells per radius and 15 to 30% at 2
  (:ref:`plic-surface-tension`).
- **Momentum through HydroUtils.** ``advection_type = "PLIC"`` advects :math:`F` only; a solver
  calls the mass and momentum functions directly.
- **Time step.** The face Courant number must stay below 1 on every face.
- **Compression.** Where the discrete divergence is negative in a cell that holds liquid,
  :math:`F` can exceed 1 (:ref:`plic-divergence`).
