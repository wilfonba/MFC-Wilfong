# Hill's Spherical Vortex (2D axisymmetric, all-Mach pressure projection)

A validation of the advection and the pressure solve on an axisymmetric grid (`cyl_coord = T`). Hill's vortex is an exact
solution of the incompressible Euler equations: a sphere of radius a of rotational fluid that moves along the axis at the speed
W through fluid at rest, without change. The axial velocity reaches 5W/2 on the axis and the radial velocity 0.9 W, and the
field is divergence-free only with the radius in the area of the radial faces. The fluid is a stiffened gas at Mach 0.025, and
the initial velocity is an analytic expression in `case.py`.

```shell
./mfc.sh run examples/2D_axisym_hill_vortex_projection/case.py -n 4
```

`result.png` shows the validation result at 32 cells per radius, after the vortex has moved four radii: the radial velocity
(color) against the exact field (lines), the axial velocity in the cells on the axis at three times, and the position of the
vortex center against \f$x_0 + W t\f$.

<img src='result.png' height='MAX_HEIGHT'/>

The center moves at 1.002 W on 16 cells per radius and 0.998 W on 32. The root-mean-square difference of the velocity from the
exact field, within three radii of the center, is 0.025 W and 0.013 W. The largest difference, 0.30 W and 0.22 W, is at the
surface of the vortex, where the exact vorticity is discontinuous, and in a thin wake on the axis.

`check_hill.py` reads the finished run and prints these values. It exits 1 if the speed is farther than `--tol` (default 3 %)
from W.

    python3 examples/2D_axisym_hill_vortex_projection/check_hill.py examples/2D_axisym_hill_vortex_projection

The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the interpreter of `build/venv`).
