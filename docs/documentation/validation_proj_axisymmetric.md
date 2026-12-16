@page validation_proj_axisymmetric All Mach: Cylindrical Grids

# All-Mach projection: 2D axisymmetric and 3D cylindrical grids

**Status:** partially validated (on a 3D cylindrical grid a uniform flow across the axis and a solid-body rotation are kept to round-off, and a vortex whose core holds the axis is kept at second order; in 2D, pipe start-up agrees with the exact transient at second order; Hill's vortex translates at its exact speed within 0.2 %; the Laplace jump and the n = 2 oscillation frequency of a spherical bubble agree with theory; spurious currents are large in the gas beside the axis and the decay rate is 16 % high). **Code:** branch `ProjCylindrical`. **Examples:** `examples/2D_axisym_pipe_projection`, `examples/2D_axisym_hill_vortex_projection`, `examples/2D_axisym_oscillating_bubble_projection`, `examples/3D_cyl_offaxis_vortex_projection`. **Last run:** 2026-12-15. See also @ref validation.

## Purpose

With `cyl_coord = T` and `p = 0` the projection (`proj_method`) builds its divergence, its pressure system and its balanced-force curvature on annular cells. These checks compare it with exact solutions for a viscous flow driven by a body force, for an inviscid vortex that carries fluid through the radial faces at the axis, and for the capillary statics and dynamics of a spherical bubble.

## Setup

Each case is the example run on CPUs, with the arguments noted. The five-equation model is used throughout.

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Pipe start-up | fluid at rest in a pipe, driven by a uniform body force (`bf_x`); periodic along the axis; Re = 100 on the diameter, Mach 0.01; 32, 48, 64 and 96 cells across the radius (`--ny`) | exact transient (Bessel series) |
| Hill's vortex | Hill's spherical vortex of radius a moving along the axis at W through fluid at rest, inviscid, Mach 0.025; slip walls 5a from the axis; 16 and 32 cells per radius (`--ppr`), to t = 4a/W | exact: the velocity field translates at W without change |
| Off-axis vortex (3D) | Gaussian vortex of radius a = 0.25 centered 0.6a from the axis of a 3D cylindrical grid, with its balancing pressure, inviscid, Mach 0.1; slip wall at r = 1; 32, 48 and 64 cells across the radius (`--nr`) and twice as many around, for three turns of the fluid at the peak speed | exact: the initial state is steady; and the explicit HLLC solver (`--explicit`) |
| Static bubble | the oscillating-bubble case with `--eps 0 --periods 2`: density ratio 1000, \f$\sigma = R = 1\f$, \f$\mu_l = 0.01\f$; 16, 32 and 64 cells per radius (`--ppr`), to t = 3.6 | \f$\Delta p = 2 \sigma / R\f$ |
| Oscillating bubble | gas bubble in a liquid 1000 times denser, started as a spheroid of semi-axes \f$R (1 + 0.05)\f$ and \f$R (1 - 0.025)\f$ (the n = 2 mode); half of the bubble, 16 and 32 cells per radius, five periods | Lamb's frequency \f$\omega^2 = 24 \sigma / ((3 \rho_g + 2 \rho_l) R^3)\f$ \cite Lamb1932 and the viscous decay rate \f$\beta = 20 \nu_l / R^2\f$ |

The pipe flow is axial, so it tests the radial viscous terms and the axis but sends nothing through the radial faces. In Hill's vortex the radial velocity reaches 0.9 W and the axial velocity on the axis 2.5 W, and the field is divergence-free only with the radius in the area of the radial faces. Its center is where the axial velocity in the row of cells on the axis peaks. The pressure jump of the static bubble is the volume-averaged pressure inside r < R/2 minus that outside r > 2R. The oscillation frequency comes from the zero crossings of the difference of the semi-axes and the decay rate from its peaks. Both bubble cases use `surface_tension_model = 2` and interface compression (`int_comp = 2`).

## Results

### Pipe start-up

Largest error in the velocity profile at t = 30, \f$\max |u - u_\mathrm{exact}| / U\f$, with U the centreline speed:

| Cells across the radius | Error | Order |
| ---: | ---: | ---: |
| 32 | 2.5e-4 | |
| 48 | 1.1e-4 | 2.03 |
| 64 | 6.2e-5 | 2.02 |
| 96 | 2.7e-5 | 2.01 |

On 64 cells the error is 9.6e-5 at t = 1 and falls to the steady value by t = 20. The radial velocity stays at round-off.

### Hill's vortex

| Cells per radius | Speed of the center / W | RMS velocity error | Largest velocity error | Peak axial velocity (exact 2.5 W) |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 1.0017 | 2.5e-2 | 0.30 | 2.42 |
| 32 | 0.9979 | 1.3e-2 | 0.22 | 2.45 |

The errors are at t = 4a/W, over W, within 3a of the center; the RMS is weighted by cell volume.

- The largest error is at the surface of the vortex, where the exact vorticity is discontinuous, and in a thin wake that the vortex sheds behind it along the axis.
- The RMS error falls at first order, as expected for a field whose derivative jumps.

### Off-axis vortex on a 3D cylindrical grid

With `p > 0` the cells are wedges, the azimuthal faces of a cell are turned from its basis, and the pressure gradient at the axis reaches across it. In the grid's basis this flow is neither axisymmetric nor uniform, so the azimuthal face fluxes, the centrifugal and Coriolis terms and the gradient across the axis must cancel.

| Solver | Cells across the radius | RMS velocity error | Largest error | Peak swirl / exact | Drift of the center / a |
| :--- | ---: | ---: | ---: | ---: | ---: |
| projection | 32 | 2.2e-2 | 0.13 | 1.003 | 0.049 |
| projection | 48 | 1.0e-2 | 0.058 | 1.004 | 0.023 |
| projection | 64 | 5.7e-3 | 0.032 | 1.003 | 0.013 |
| explicit HLLC | 32 | 5.5e-3 | 0.029 | 1.000 | 0.012 |

The errors are over the peak swirl speed, after three turns; the RMS is weighted by cell volume.

- The projection's error falls at second order (order 1.94 from 32 to 48 cells and 1.96 from 48 to 64).
- At 32 cells the explicit solver is four times more accurate. Its time step is 18 times smaller.
- The pressure solve takes 28 iterations per stage at 32 cells, 39 at 48 and 46 at 64: the count grows with resolution, as the cells beside the axis become more anisotropic.

Two exact states are also in the test suite: a uniform flow across the axis stays within 1e-14 of its initial state over 20 steps, and a solid-body rotation against a slip wall leaves the wall cells' radial momentum within 1e-15 after a step (`Convergence -> Cylindrical -> uniform flow across the axis -> Projection` and `Convergence -> 3D Cylindrical -> slip wall at r = R -> solid-body rotation -> Projection`).

### Static bubble

| Cells per radius | Jump error at the end | Largest u | Largest Ca |
| ---: | ---: | ---: | ---: |
| 16 | 0.53 % | 0.49 | 4.9e-3 |
| 32 | 0.24 % | 0.18 | 1.8e-3 |
| 64 | 0.20 % | 0.11 | 1.1e-3 |

u is the largest speed over the capillary velocity \f$\sqrt{\sigma / (\rho_l R)}\f$, and Ca the capillary number of the spurious currents, \f$\mu_l \max |u| / \sigma\f$.

- The largest speed is in the gas in the row of cells on the axis, near the pole of the bubble. In the liquid it stays below 0.05 of the capillary velocity on the 16- and 32-cell grids.
- The largest Ca is 3 times that of the planar bubble at 16 cells per radius and 1.5 times at 32 (@ref validation_proj_surface_tension).

### Oscillating bubble

| Cells per radius | \f$\omega\f$ (Lamb 3.462) | \f$\beta\f$ (theory 0.200) | Volume change |
| ---: | ---: | ---: | ---: |
| 16 | 3.654 (+5.6 %) | 0.295 (+47 %) | 4.0e-4 |
| 32 | 3.463 (+0.04 %) | 0.233 (+16 %) | 4.0e-4 |

## Known limitations

- **Spurious currents are larger than on a planar grid.** They peak in the gas beside the axis, where the curvature's azimuthal term \f$n_r / r\f$ is taken on the half-width axis cell. The curvature is not smoothed or averaged, unlike that of the explicit balanced-force model.
- **The decay rate is 16 % high** at 32 cells per radius (3.9 % in the planar case); the cause was not examined.
- **Hill's vortex is compared in velocity only.** It starts at uniform pressure, and its pressure field is not checked.
- No case with gravity (a rising bubble), heat conduction or the six-equation model is included, and nothing here ran on a GPU.
- **On a 3D cylindrical grid the checks are inviscid and single-fluid.** Viscous and two-fluid runs there are covered by regression tests only, and surface tension and heat conduction are not supported. The time step is limited by the width of the cells beside the axis' filtered rings, which falls as \f$\Delta r\,\Delta\theta\f$.

## Reproduce

```
./mfc.sh run examples/2D_axisym_pipe_projection/case.py
./mfc.sh run examples/2D_axisym_hill_vortex_projection/case.py -n 4
./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16
./mfc.sh run examples/3D_cyl_offaxis_vortex_projection/case.py
./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16 -- --eps 0 --periods 2
python3 examples/2D_axisym_pipe_projection/check_pipe.py examples/2D_axisym_pipe_projection
python3 examples/2D_axisym_hill_vortex_projection/check_hill.py examples/2D_axisym_hill_vortex_projection
python3 examples/2D_axisym_oscillating_bubble_projection/check_oscillation.py examples/2D_axisym_oscillating_bubble_projection
python3 examples/2D_axisym_oscillating_bubble_projection/check_laplace.py examples/2D_axisym_oscillating_bubble_projection
python3 examples/3D_cyl_offaxis_vortex_projection/check_vortex.py examples/3D_cyl_offaxis_vortex_projection
```

Runs at other resolutions take `--ny` (pipe), `--ppr` (Hill's vortex and bubble) or `--nr` (off-axis vortex) after `--`; each needs its own copy of the case directory. Each checker exits 1 above its tolerance, and `--plot` writes the figure shown in the example's `README.md`.
