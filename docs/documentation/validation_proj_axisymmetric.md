@page validation_proj_axisymmetric All Mach: Cylindrical Grids

# All-Mach projection: 2D axisymmetric and 3D cylindrical grids

**Status:** partially validated (on a 3D cylindrical grid a uniform flow across the axis and a solid-body rotation are kept to round-off, a vortex whose core holds the axis is kept at second order, with viscosity against Taylor's decaying vortex as well, the viscous momentum rates converge at orders 1.4 to 2.0, heat conduction is second-order accurate, and a bubble off the axis keeps its Laplace jump within 1.1 % but with large spurious currents in the gas near the axis that do not fall with resolution; in 2D, pipe start-up agrees with the exact transient at second order; Hill's vortex translates at its exact speed within 0.2 %; the Laplace jump and the n = 2 oscillation frequency of a spherical bubble agree with theory; spurious currents are large in the gas beside the axis and the decay rate is 16 % high). **Code:** branch `ProjCylindrical`. **Examples:** `examples/2D_axisym_pipe_projection`, `examples/2D_axisym_hill_vortex_projection`, `examples/2D_axisym_oscillating_bubble_projection`, `examples/3D_cyl_offaxis_vortex_projection`, `examples/3D_cyl_static_bubble_projection`, `examples/3D_cyl_viscous_mms`, `examples/2D_axisym_conduction_convergence`, `examples/3D_cyl_azimuthal_conduction_convergence`. **Last run:** 2026-12-16. See also @ref validation.

## Purpose

With `cyl_coord = T` and `p = 0` the projection (`proj_method`) builds its divergence, its pressure system and its balanced-force curvature on annular cells. These checks compare it with exact solutions for a viscous flow driven by a body force, for an inviscid vortex that carries fluid through the radial faces at the axis, and for the capillary statics and dynamics of a spherical bubble. On 3D cylindrical grids they cover the transport and the pressure solve across the axis, viscosity, heat conduction and both surface tension models.

## Setup

Each case is the example run on CPUs, with the arguments noted. The five-equation model is used throughout.

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Pipe start-up | fluid at rest in a pipe, driven by a uniform body force (`bf_x`); periodic along the axis; Re = 100 on the diameter, Mach 0.01; 32, 48, 64 and 96 cells across the radius (`--ny`) | exact transient (Bessel series) |
| Hill's vortex | Hill's spherical vortex of radius a moving along the axis at W through fluid at rest, inviscid, Mach 0.025; slip walls 5a from the axis; 16 and 32 cells per radius (`--ppr`), to t = 4a/W | exact: the velocity field translates at W without change |
| Off-axis vortex (3D) | Gaussian vortex of radius a = 0.25 centered 0.6a from the axis of a 3D cylindrical grid, with its balancing pressure, inviscid, Mach 0.1; slip wall at r = 1; 32, 48 and 64 cells across the radius (`--nr`) and twice as many around, for three turns of the fluid at the peak speed | exact: the initial state is steady; and the explicit HLLC solver (`--explicit`) |
| Decaying vortex (3D) | the off-axis vortex with viscosity, Re = 100 on its peak speed and radius (`--re 100`); 32 and 48 cells across the radius | Taylor's vortex, \f$v = \Omega s (a/\delta)^4 e^{-s^2/\delta^2}\f$, \f$\delta^2 = a^2 + 4 \nu t\f$; and the explicit solver |
| Viscous operator | manufactured velocity fields on 2D axisymmetric and 3D cylindrical grids (`examples/3D_cyl_viscous_mms`, `run_mms.py --proj`), N = 32 and 64 | exact momentum rates |
| Heat conduction | a gas at rest at uniform pressure with a radial temperature profile (`examples/2D_axisym_conduction_convergence`) and with one that varies around the axis (`examples/3D_cyl_azimuthal_conduction_convergence`), each with `PROJ=1`; one step | exact rate of change of the energy |
| Static bubble (3D) | the static bubble with its center 0.5 R from the axis of a 3D cylindrical grid, and on it; 12 cells per radius and 96 around; both surface tension models; one capillary time | \f$\Delta p = 2 \sigma / R\f$ |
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
| 16 | 1.0020 | 2.5e-2 | 0.30 | 2.42 |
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

### Viscosity

The momentum rates of the manufactured fields, relative to the largest exact rate (max norm):

| Field | Component | N = 32 | N = 64 | Order |
| :--- | :--- | ---: | ---: | ---: |
| axial shear, 3D | x | 1.1e-3 | 2.7e-4 | 2.0 |
| Taylor-Couette (hoop stress), 3D | \f$\theta\f$ | 1.5e-2 | 3.8e-3 | 2.0 |
| all components, 3D | x | 8.8e-4 | 3.3e-4 | 1.4 |
| all components, 3D | r | 1.3e-3 | 3.2e-4 | 2.0 |
| all components, 3D | \f$\theta\f$ | 2.8e-3 | 7.9e-4 | 1.8 |
| radial, 2D axisymmetric | r | 1.5e-3 | 5.3e-4 | 1.5 |

The decaying vortex after three turns, when its peak swirl has fallen to 0.53 of the initial:

| Solver | Cells across the radius | RMS velocity error | Largest error | Peak swirl / exact | Drift of the center / a | Time steps |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| projection | 32 | 6.9e-3 | 0.031 | 1.004 | 0.028 | 308 |
| projection | 48 | 3.2e-3 | 0.014 | 1.004 | 0.013 | 730 |
| explicit HLLC | 32 | 1.2e-3 | 0.0052 | 1.006 | 0.0038 | 6355 |

- The projection's error falls at order 1.9, and the decay of the peak is within 0.4 % of exact.
- The projection puts no viscous heating into the pressure, so the energy rates of the manufactured fields do not match (as on a Cartesian grid).

### Heat conduction

| Case | Grid | Error in the axis cell | Bulk L2 error |
| :--- | :--- | ---: | ---: |
| flat rate, 2D axisymmetric | 50 and 100 radial cells | 1e-6 | 1e-6 |
| r-dependent rate, 2D axisymmetric | 50 radial cells | 1.3e-4 | 2.3e-4 |
| | 100 | 3.2e-5 | 5.8e-5 |
| azimuthal, 3D | 32 cells around | | 5.4e-4 |
| | 64 | | 1.3e-4 |

All converge at second order. Before the gradient on the first radial face of the 2D grid was scaled to the place of the face (@ref equations), the heat into the axis cell was 25 % high.

### Static bubble on a 3D cylindrical grid

| Model | Offset / R | Jump error | Largest u at the end | Largest u in the liquid | Drift of the bubble / R |
| :--- | ---: | ---: | ---: | ---: | ---: |
| balanced force | 0 | 1.0 % | 0.13 | 0.044 | 1e-13 |
| balanced force | 0.5 | 1.1 % | 2.3 | 0.15 | 0.008 |
| stress tensor | 0.5 | 1.7 % | 9.0 | 0.79 | 0.054 |

- On the axis the bubble stays axisymmetric to round-off, and matches the 2D axisymmetric grid at this resolution (jump error 0.9 %, u up to 0.9).
- Off the axis the gas moves at up to 2.3 capillary velocities where the surface is nearest the axis. Switching the azimuthal filter off does not change this.
- At 16 cells per radius (to t = 0.3) the jump error falls to 0.25 % and the drift to 0.002 R, but the currents do not fall: 3.5 in the gas and 0.20 in the liquid.
- The stress tensor model is not balanced with the pressure gradient: its currents in the gas reach 7 capillary velocities on the 2D axisymmetric grid at this resolution too.

### Static bubble

| Cells per radius | Jump error at the end | Largest u | Largest Ca |
| ---: | ---: | ---: | ---: |
| 16 | 0.53 % | 0.48 | 4.8e-3 |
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
- No case with gravity (a rising bubble) or the six-equation model is included, the heat conduction checks are of one step, and nothing here ran on a GPU.
- **A surface that passes near the axis of a 3D cylindrical grid drives large spurious currents in the gas** (2.3 capillary velocities at 12 cells per radius, against 0.13 for the same bubble on the axis), and they do not fall at 16 cells per radius. The curvature estimate scatters more in the rings beside the axis, whose cells are much longer along r than around; the cause was not isolated further, and no run is longer than one capillary time.
- **The capillary stress tensor model** (`surface_tension_model = 1`) keeps the Laplace jump but drives gas currents of several capillary velocities on 2D axisymmetric and 3D cylindrical grids alike; the balanced-force model is the one to use with the projection.
- **No viscous heating** reaches the pressure with the projection.
- **On a 3D cylindrical grid** the time step is limited by the width of the cells beside the axis' filtered rings, which falls as \f$\Delta r\,\Delta\theta\f$.

## Reproduce

```
./mfc.sh run examples/2D_axisym_pipe_projection/case.py
./mfc.sh run examples/2D_axisym_hill_vortex_projection/case.py -n 4
./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16
./mfc.sh run examples/3D_cyl_offaxis_vortex_projection/case.py
./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16 -- --eps 0 --periods 2
./mfc.sh run examples/3D_cyl_offaxis_vortex_projection/case.py -- --re 100
./mfc.sh run examples/3D_cyl_static_bubble_projection/case.py
python3 examples/3D_cyl_viscous_mms/run_mms.py --case C3 -N 32 64 --proj
PROJ=1 NR=100 BAMP=0.4 ./mfc.sh run examples/2D_axisym_conduction_convergence/case.py
PROJ=1 NP=64 ./mfc.sh run examples/3D_cyl_azimuthal_conduction_convergence/case.py
python3 examples/2D_axisym_pipe_projection/check_pipe.py examples/2D_axisym_pipe_projection
python3 examples/2D_axisym_hill_vortex_projection/check_hill.py examples/2D_axisym_hill_vortex_projection
python3 examples/2D_axisym_oscillating_bubble_projection/check_oscillation.py examples/2D_axisym_oscillating_bubble_projection
python3 examples/2D_axisym_oscillating_bubble_projection/check_laplace.py examples/2D_axisym_oscillating_bubble_projection
python3 examples/3D_cyl_offaxis_vortex_projection/check_vortex.py examples/3D_cyl_offaxis_vortex_projection
```

Runs at other resolutions take `--ny` (pipe), `--ppr` (Hill's vortex and bubble) or `--nr` (off-axis vortex) after `--`; each needs its own copy of the case directory. Each checker exits 1 above its tolerance, and `--plot` writes the figure shown in the example's `README.md`.
