# Off-Axis Gaussian Vortex (3D cylindrical, all-Mach pressure projection)

A validation of the all-Mach pressure projection on a 3D cylindrical grid (`cyl_coord = T`, `p > 0`). A Gaussian vortex with
the pressure that balances it is a steady solution of the Euler equations wherever its center is. Here the center is 0.6 vortex
radii from the axis of the grid, so the fluid of the core circles through the axis. In the grid's basis the flow is neither
axisymmetric nor uniform: the azimuthal faces, the centrifugal and Coriolis terms and the pressure gradient across the axis all
act, and they must cancel. The fluid is a stiffened gas at Mach 0.1, and the initial state is an analytic expression in
`case.py`.

```shell
./mfc.sh run examples/3D_cyl_offaxis_vortex_projection/case.py
```

`result.png` shows the validation result at 32 cells across the radius and 64 around, after the fluid at the radius of the peak
speed has gone round three times: the speed in a plane normal to the axis for the projection and for the explicit HLLC solver
(`--explicit`), and the swirl speed about the vortex center in every cell against the exact profile.

<img src='result.png' height='MAX_HEIGHT'/>

| Solver | Cells across the radius | RMS velocity error | Largest error | Peak swirl / exact | Drift of the center / a |
| :--- | ---: | ---: | ---: | ---: | ---: |
| projection | 32 | 2.2e-2 | 0.13 | 1.003 | 0.049 |
| projection | 48 | 1.0e-2 | 0.058 | 1.004 | 0.023 |
| projection | 64 | 5.7e-3 | 0.032 | 1.003 | 0.013 |
| explicit HLLC | 32 | 5.5e-3 | 0.029 | 1.000 | 0.012 |

The errors are over the peak swirl speed. The projection's error falls at second order. At 32 cells the explicit solver is
four times more accurate, with a time step 18 times smaller.

**With viscosity.** `--re RE` gives the fluid the viscosity \f$\nu = v_{max} a / RE\f$. The vortex is then Taylor's decaying vortex, an exact
solution of the Navier-Stokes equations, \f$v(s, t) = \Omega s (a/\delta)^4 e^{-s^2/\delta^2}\f$ with
\f$\delta^2 = a^2 + 4 \nu t\f$: it spreads and slows while its center stays where it is. At RE = 100 the peak swirl falls to
0.53 of its initial value in three turns. `result_viscous.png` shows the projection at 48 and 32 cells across the radius.

<img src='result_viscous.png' height='MAX_HEIGHT'/>

| Solver | Cells across the radius | RMS velocity error | Largest error | Peak swirl / exact | Drift of the center / a | Time steps |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| projection | 32 | 6.9e-3 | 0.031 | 1.004 | 0.028 | 308 |
| projection | 48 | 3.2e-3 | 0.014 | 1.004 | 0.013 | 730 |
| explicit HLLC | 32 | 1.2e-3 | 0.0052 | 1.006 | 0.0038 | 6355 |

The errors are over the initial peak swirl speed; the projection's fall at order 1.9.

    ./mfc.sh run examples/3D_cyl_offaxis_vortex_projection/case.py -n 1 -- --re 100
    python3 examples/3D_cyl_offaxis_vortex_projection/check_vortex.py examples/3D_cyl_offaxis_vortex_projection --re 100

`check_vortex.py` reads the finished run and prints these values. It exits 1 if the root-mean-square velocity error exceeds
`--tol` (default 0.03 of the peak speed).

    python3 examples/3D_cyl_offaxis_vortex_projection/check_vortex.py examples/3D_cyl_offaxis_vortex_projection

The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the interpreter of `build/venv`).
