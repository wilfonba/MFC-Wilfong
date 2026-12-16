#!/usr/bin/env python3
"""
Startup of Hagen-Poiseuille pipe flow at Mach 0.01 with the all-Mach pressure projection on a 2D axisymmetric grid.

Fluid at rest in a pipe of radius R, periodic along the axis, is driven by a uniform body force G (bf_x), which stands in for the
mean pressure gradient and enters the projection's face predictor. Viscosity develops the parabolic profile
u = G (R^2 - r^2)/(4 nu), of centreline speed U for G = 4 nu U/R^2 (README.md compares the exact transient). rho = U = 2R = 1
and Re = 2 U R/nu = 100. A stiffened gas with c = U/Mach makes the flow nearly incompressible, so the projection steps at the
flow's and viscosity's pace.
"""

import argparse
import json
import math
import sys

parser = argparse.ArgumentParser(description="Hagen-Poiseuille pipe flow startup, all-Mach pressure projection")
parser.add_argument("--ny", type=int, default=64, help="cells across the radius (default 64)")
args, _ = parser.parse_known_args()

U, R, rho, Re, mach, gamma, p0 = 1.0, 0.5, 1.0, 100.0, 0.01, 1.4, 1.0
ny, nx, tstop, saves, cfl = args.ny, 32, 30.0, 30, 0.5  # cells across the radius and along the pipe, end time (1.2 R^2/nu), outputs, CFL
nu = 2 * U * R / Re
c = U / mach
pi_inf = rho * c**2 / gamma - p0  # stiffened gas with sound speed c at p0
G = 4 * nu * U / R**2  # body force giving centreline speed U

# An axisymmetric grid from r = 0 has a half-width cell on the axis, which sets the viscous limit (4/3 nu dt sum 1/dx^2)
dy = 2 * R / (2 * ny - 1)
dt = cfl * min(dy / U, (0.5 * dy) ** 2 / (2 * 4 / 3 * nu))
nt = saves * int(math.ceil(tstop / dt / saves))
dt = tstop / nt
print(f"dt = {dt:.3e}, {nt} steps", file=sys.stderr)

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": nx * dy,
            "y_domain%beg": 0.0,
            "y_domain%end": R,
            "cyl_coord": "T",
            "m": nx - 1,
            "n": ny - 1,
            "p": 0,
            "dt": dt,
            "t_step_start": 0,
            "t_step_stop": nt,
            "t_step_save": nt // saves,
            "num_patches": 1,
            "model_eqns": 2,
            "num_fluids": 1,
            "time_stepper": 3,
            "weno_order": 5,
            "weno_eps": 1.0e-16,
            "mapped_weno": "T",
            "riemann_solver": 2,
            "wave_speeds": 1,
            "avg_state": 2,
            "bc_x%beg": -1,
            "bc_x%end": -1,
            "bc_y%beg": -2,
            "bc_y%end": -16,
            "viscous": "T",
            "bf_x": "T",
            "g_x": G,
            "k_x": 0.0,
            "w_x": 0.0,
            "p_x": 0.0,
            "proj_method": "T",
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5 * nx * dy,
            "patch_icpp(1)%y_centroid": 0.5 * R,
            "patch_icpp(1)%length_x": nx * dy,
            "patch_icpp(1)%length_y": R,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%alpha_rho(1)": rho,
            "patch_icpp(1)%alpha(1)": 1.0,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%pi_inf": gamma * pi_inf / (gamma - 1.0),
            "fluid_pp(1)%Re(1)": 1.0 / (rho * nu),
        }
    )
)
