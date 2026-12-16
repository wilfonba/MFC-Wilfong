# Static Bubble off the Axis (3D cylindrical, all-Mach pressure projection)

A validation of surface tension with the projection (`proj_method`) on a 3D cylindrical grid. A gas bubble of radius R in a
liquid 1000 times denser starts at rest at its Laplace pressure, \f$p_0 + 2\sigma/R\f$, which it must keep. Its center is 0.5 R
from the axis of the grid (`--offset`), so the bubble holds the axis and its surface is aligned with the grid nowhere: the
curvature needs its azimuthal terms, and the capillary force its balance with the pressure gradient on the azimuthal faces and
across the axis. Half of the bubble is simulated, 12 cells per radius along x and r and 96 around (`--ppr`), for one capillary
time \f$\sqrt{\rho_l R^3/\sigma}\f$.

```shell
./mfc.sh run examples/3D_cyl_static_bubble_projection/case.py -n 1
```

`result.png` shows the pressure and the speed in the plane x = 0 at the end, and the largest speed against time, also for the
bubble on the axis (`--offset 0`) and for the capillary stress tensor (`--model stress`).

<img src='result.png' height='MAX_HEIGHT'/>

| Model | Offset / R | Pressure jump / (2 sigma / R) | Largest speed at the end | Largest in the liquid | Drift of the bubble / R |
| :--- | ---: | ---: | ---: | ---: | ---: |
| balanced force | 0 | 1.010 | 0.13 | 0.044 | 1e-13 |
| balanced force | 0.5 | 1.011 | 2.3 | 0.15 | 0.008 |
| stress tensor | 0.5 | 0.983 | 9.0 | 0.79 | 0.054 |

The speeds are over the capillary velocity \f$\sqrt{\sigma/(\rho_l R)}\f$; the liquid is where its volume fraction exceeds 0.99.
On the axis the bubble stays axisymmetric to round-off, and its jump and currents are those of the 2D axisymmetric grid at
this resolution (1.009 and 0.9). Off the axis the jump is as accurate, but the spurious currents in the gas are larger: they
peak where the surface is nearest the axis, in rings whose cells are four times longer along r than around, and do not change
when the azimuthal filter of those rings is switched off. They do not fall with resolution either: at 16 cells per radius (to
t = 0.3) the jump is 0.25 % high and the bubble drifts less, but the gas moves at 3.5 and the liquid at 0.20. The stress tensor model is not balanced with the pressure gradient,
and its currents are large in the gas on any grid (7 on the 2D axisymmetric grid at this resolution).

`check_bubble.py` reads finished runs and prints these values. It exits 1 if the pressure jump of the first is more than
`--tol` (default 3 %) from Laplace's.

    python3 examples/3D_cyl_static_bubble_projection/check_bubble.py examples/3D_cyl_static_bubble_projection

The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the interpreter of `build/venv`).
