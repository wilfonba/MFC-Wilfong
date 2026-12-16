# Hagen-Poiseuille Pipe Flow Startup (2D axisymmetric, all-Mach pressure projection)

Fluid at rest in a pipe, periodic along its axis, is driven by a uniform body force (`bf_x`) that stands in for the mean pressure
gradient. The grid is axisymmetric (`cyl_coord = T`), with the axis at r = 0 and a no-slip wall at r = R. The fluid is a stiffened
gas at Mach 0.01, so the flow is nearly incompressible. `result.png` shows the validation result: the velocity profile across the
radius at several times (symbols) against the exact transient (lines), and the error of the final profile on four grids.

<img src='result.png' height='MAX_HEIGHT'/>

`check_pipe.py` reads the finished run and prints the largest difference from the exact transient at each save, over the
centreline speed (6.2e-5 at the last save on 64 cells). It exits 1 above `--tol` (default 1e-3). Given several runs at different
`--ny`, it also prints the order of convergence, and `--plot` writes the figure.

    ./mfc.sh run examples/2D_axisym_pipe_projection/case.py
    python3 examples/2D_axisym_pipe_projection/check_pipe.py examples/2D_axisym_pipe_projection

The cell on the axis is half as wide as the others, and the fixed time step follows its viscous limit. The script imports
`mfc.viz` (`PYTHONPATH=toolchain` and the interpreter of `build/venv`).
