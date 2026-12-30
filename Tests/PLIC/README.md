# PLIC

Verification of the PLIC volume-of-fluid library (`PLIC`), as a small solver would use it: an
`AmrCore` that owns the mesh and the ghost cells, with a prescribed velocity, and advances the
volume fraction with `PLIC::ComputeEdgeStateAndFluxes` in its own `MFIter` loop (`AdvectTest::Advance`
in `test_advect.cpp`). A run exits with a non-zero status when one of its checks does not hold.

```
make -j                  # DIM = 2 by default; DIM=3 for inputs.3d.deform
mpirun -np 4 ./main2d.gnu.MPI.ex inputs.kernels
mpirun -np 4 ./main2d.gnu.MPI.ex inputs.2d.vortex
```

| Input                   | Case                                                            |
|-------------------------|-----------------------------------------------------------------|
| `inputs.kernels`        | Plane geometry, normals, plane fit, wall ghost cells, face density |
| `inputs.2d.vortex`      | Circle in the time-reversed single vortex, 3 levels, through `HydroUtils` |
| `inputs.2d.zalesak`     | Zalesak's slotted disk, one revolution, 3 levels                |
| `inputs.2d.wall_vortex` | Circle cut by a wall, in the same flow, through `HydroUtils`     |
| `inputs.3d.deform`      | Sphere in LeVeque's deformation field, 3 levels, through `HydroUtils` |
| `inputs.2d.expand`      | Circle beside a band of expanding gas, 3 levels, through `HydroUtils` |
| `inputs.2d.dilate`      | Circle in a band where both phases expand, through `HydroUtils`  |
| `inputs.momentum`       | Mass and momentum fluxes, density ratio 1000                    |
| `inputs.surface`        | Curvature and surface force                                     |

The advection cases return to their initial shape at `t = prob.period`, so the shape error is the L1
difference from the initial volume fraction. `plic.reconstruction` selects the reconstruction
(default `myc_height`). Set `amr.max_level = 0` and `amr.n_cell` for a uniform grid. The `test.max_*`
parameters set the checks. With `test.use_hydroutils = 1` the test advects F as a solver would any
other scalar, through `HydroUtils::ComputeFluxesOnBoxFromState` with `advection_type = "PLIC"`, and
checks that it gives the fluxes and edge states of `PLIC::ComputeEdgeStateAndFluxes` to the bit, on
the first step and every `test.hydroutils_int` steps (default 10; 1 checks every step).
`prob.expansion_rate`, `prob.expansion_lo` and `prob.expansion_hi` add a velocity (U(x), 0, 0) whose
discrete divergence is `expansion_rate` in the cells with `expansion_lo < x < expansion_hi` and 0
elsewhere, scaled in time with the rest (its outflow leaves through the high x face, which must not be
periodic); `prob.vortex_scale` scales the single vortex.
`test.plot_file = <name>` writes the final volume fraction as a plotfile (component `vof`, every
level), e.g. `mpirun -np 4 ./main2d.gnu.MPI.ex inputs.2d.vortex test.plot_file=plt`.

`PLICTestUtils.H` holds what the test solver does around the library and a real solver would do its
own way: the prescribed velocities, the time step and the refinement tags.

## Sources

| File                | Checks                                                     |
|---------------------|------------------------------------------------------------|
| `test_geometry.cpp` | volume <-> plane relations, normals, plane fit, `FitPlanes` |
| `test_walls.cpp`    | `FillWallGhosts`                                           |
| `test_density.cpp`  | `SharpFaceDensity`                                         |
| `test_fluxes.cpp`   | the flux volumes of `ComputeEdgeStateAndFluxes`            |
| `test_advect.cpp`   | the advection cases: `ComputeEdgeStateAndFluxes` on an `AmrCore` |
| `test_momentum.cpp` | `ComputeMassMomentumFluxes`, `FarFieldMomentumFluxes`, `CorrectiveMassMomentumFluxes` |
| `test_surface_tension.cpp` | `ComputeCurvature`, `ComputeSurfaceForce` |
| `test_problems.H`   | the prescribed flows and initial shapes                    |
| `test_util.H/.cpp`  | shared helpers: planes on a level, the largest error over regions of a MultiFab |

## Expected results

`inputs.kernels` checks, each to round-off, that

- `volume_intercept` and `cut_volume` invert each other, including grid-aligned planes, and planes
  close to a diagonal of a cell face (one tiny coefficient, the other two nearly equal);
- the plane of each reconstruction holds the volume of its cell;
- the `myc_height` normal is exact for a planar interface, in every orientation (`youngs` and
  `myc` are not, and their largest normal errors are printed), and in 3D over random orientations,
  among them one at 44 degrees with a tilt, where a height column centered on the cell would miss
  the crossing of a neighboring column;
- the `myc_height` normal is exact for a planar interface on cells of aspect ratio 1:4:2;
- with pure cells overshooting [0, 1] by round-off, the `myc_height` normal stays exact for a
  planar interface, and by 1e-3 every reconstruction still gives planes that hold the volume;
- `myc_height` falls back to the `myc` normal when a height column holds a liquid sliver above a
  thin gas gap, so that it crosses the interface more than once;
- the `myc` and `myc_height` normals keep the symmetries of spheres (swapping x and y, x and z,
  mirroring in x): where centered candidates of MYC tie, MYC takes their mean, and where components
  of the MYC normal tie, `myc_height` averages the heights along each;
- on films (normal to each axis, and diagonal), gaps, filaments and drops one cell thick, symmetric
  across them or with noise along them, the plane of each reconstruction lies across the structure
  (along the principal direction of the Hessian of `F`) and holds the volume of the cell, and the
  cells of a film agree on its orientation;
- on spheres of radius 0.6 to 6 cells, no cell is taken for such a structure, and every
  reconstruction keeps its normal;
- `FitPlanes` on a level of several boxes fits the mixed cells, valid and in the first ghost layer,
  and zeroes the pure ones;
- `FillWallGhosts` continues planar interfaces through walls on every face, in every ghost cell of
  the `nGrowF` layers, edges and corners included, also when `F` has more ghost layers than the
  search reads (15 for `myc_height`), and keeps the ghost cells beyond
  `ext_dir` (inflow) and `reflect_even` (symmetry) faces as they were filled;
- on a fine level that covers part of the domain, `FillWallGhosts` continues a planar interface
  through walls near its coarse/fine boundaries, where the search reaches past the ghost cells of
  `F`;
- `FillWallGhosts` does not read the boundary condition of a periodic direction, which may be left
  unset;
- `FillWallGhosts` continues a plane through a wall near its contact line with each reconstruction
  where its plane is exact: `youngs` at 45 degrees, `myc` and `myc_height` at 45, 68, 11 and 3
  degrees (at 11, `myc_height` falls back to the MYC plane; at 3, the interface runs inside the wall
  layer and both take its one-sided height function);
- `myc_height` continues random planes through a wall near their contact line, half of them near
  27 degrees, where the search must reach past the MYC range;
- `FillWallGhosts` gives the same ghost values, exactly, with one box, boxes of 16 cells and boxes
  of 8 cells, for a curved interface meeting walls on every face, and periodic in x with the
  interface across the periodic boundary, in every ghost cell of every box (a ghost cell that
  several boxes hold is compared in each);
- `FillWallGhosts` keeps the symmetries of a curved interface meeting walls on every face (swapping x
  and y, x and z, mirroring in x), at edges and corners too, with each reconstruction: no face or
  direction along a wall is preferred; boxes that share a wall ghost cell give it the same value.
- in 3D, `FillWallGhosts` keeps a curved interface uniform in z (a cylinder along z, cut by the
  low x wall or near it) uniform in z in every ghost cell, at the edges with the z walls too.
- `SharpFaceDensity` balances gravity normal to a planar interface: the curl of `rho_face g`
  vanishes (in every component over random planes), its ghost faces are left as they are, and over
  several F it is the mean of their densities;
- with the phase densities as fields, uniform fields give the density of their values to the bit; on
  faces with no liquid the density is the mean of the gas density field of the two cells, and balances
  gravity for a gas density linear along it; across a planar interface normal to gravity such a gas
  density is balanced to |grad rho_g| h / 8 on the cut faces;
- the flux volume of a sheared face holds its Courant number, and stays in the cells around the face
  when its traced face has almost no extent normal to the face, where the apex of the correction
  would otherwise lie far off, and the liquid crossing that face in liquid is still its Courant
  number, though its flux volume falls short of it; its mass is that of its liquid, and it carries a
  uniform velocity as it is, and otherwise a velocity, and with a liquid density field a density,
  within those of the cells around it;
- with the pure cells next to a planar interface off by half `pure_tol`, which still counts them
  as pure, one step of `ComputeEdgeStateAndFluxes` moves `F` out of [0,1] by no more than that.

`inputs.momentum` advances a drop in a uniform and in a vortex flow, with a density ratio of 1000,
on one periodic level of several boxes, with the phase densities as values and as fields that vary
across the domain, and the vortex in a box with walls, and checks, to round-off, that

- with values, the density from the mass fluxes is the mixture density of the new F, and uniform
  fields at those values give the same fluxes, to the bit;
- with a corrective velocity (reversed or faster on some faces), the mass fluxes of
  `CorrectiveMassMomentumFluxes` carry the volume fraction fluxes of `CorrectiveFluxes` at the
  phase densities of the upwind cell of `u_flux`, and its momentum fluxes keep their velocity at the
  new mass, or, where `u_flux` is reversed, carry the velocity of the upwind cell of `u_flux`, to the
  bit;
- corrected on the one set of cuts without `vel_face`, and completed by `FarFieldMomentumFluxes`
  after F is updated in place, the fluxes are those corrected with `vel_face`;
- the area-weighted fluxes, corrected or not, are the fluxes times the face area;
- a uniform velocity stays uniform across the interface;
- the momentum is conserved, relative to the momentum of one cell of liquid at the largest speed;
- the fluxes from one set of cuts, completed by `FarFieldMomentumFluxes` after F is updated in place,
  are those of the separate calls, to the bit, and so are those of the one call with `vel_face`.

In every advection case the liquid volume is conserved to round-off per step (about 1e-15) and F
leaves [0,1] by round-off only. The results do not depend on the box layout or the number of ranks.

`inputs.2d.expand` pushes a circle in a weaker vortex with gas whose discrete divergence is 1 in the
band x in [1/16, 1/4] and 0 elsewhere; both reverse at half the period, so that the gas contracts
again. The liquid stays out of the band, and the shape error is that without it (1.17e-5 with
`prob.expansion_rate = 0`): the scheme adds no divergence of its own. `inputs.2d.dilate` expands both
phases, so that every cell of the circle becomes mixed, and checks the volume and the bounds only. With
`prob.expansion_hi = 0.5 prob.expansion_rate = 0.25` in `inputs.2d.expand`, the band takes in the
circle: the liquid volume is still conserved to round-off, and F stays in [0,1] while the band
expands, but leaves it by about 0.16 once it contracts, as documented.

| Input                   | L1 shape error |
|-------------------------|----------------|
| `inputs.2d.vortex`      | 1.39e-4        |
| `inputs.2d.zalesak`     | 4.49e-4        |
| `inputs.2d.wall_vortex` | 6.17e-4        |
| `inputs.3d.deform`      | 5.95e-4        |
| `inputs.2d.expand`      | 1.11e-5        |

L1 shape error on uniform grids (single vortex with `amr.fixed_dt = 0.5/n`):

| n     | Zalesak  | single vortex |
|-------|----------|---------------|
| 64²   | 2.97e-3  | 1.87e-3       |
| 128²  | 1.03e-3  | 4.66e-4       |
| 256²  | 4.69e-4  | 1.39e-4       |

Zalesak's disk is limited to about first order by the unresolved slot corners, as expected for PLIC
schemes. With the 3 levels of `inputs.2d.vortex` the error is that of the finest level.
