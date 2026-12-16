#!/usr/bin/env python3
"""
A Gaussian vortex whose core holds the axis of a 3D cylindrical grid, with the all-Mach pressure projection.

A vortex with the swirl speed v(s) = Omega s exp(-s^2/a^2), s the distance from its center, and the pressure that balances it,
p = p_inf - rho Omega^2 a^2 exp(-2 s^2/a^2)/4, is a steady solution of the Euler equations wherever its center is. Here the
center is 0.6 a from the axis of the grid, so the fluid of the core circles through the axis: in the grid's basis its velocity
is neither axisymmetric nor uniform, and every azimuthal term of the scheme acts. The flow does not vary along x. The exact
solution is the initial state (README.md compares the run with it).

rho = 1, peak swirl speed 1, a = 0.25, slip wall at r = 1 (where v < 1e-4). A stiffened gas with c = 1/Mach.

--re RE adds viscosity, nu = (peak speed) a/RE. The vortex is then Taylor's decaying vortex, an exact solution of the
Navier-Stokes equations: v(s, t) = Omega s (a/d)^4 exp(-s^2/d^2) with d^2 = a^2 + 4 nu t.

--explicit runs the same flow with the explicit HLLC solver, for comparison.
"""

import argparse
import json
import math

parser = argparse.ArgumentParser(description="Off-axis Gaussian vortex on a 3D cylindrical grid")
parser.add_argument("--nr", type=int, default=32, help="cells across the radius; twice as many around (default 32)")
parser.add_argument("--mach", type=float, default=0.1, help="Mach number of the peak swirl speed (default 0.1)")
parser.add_argument("--re", type=float, default=0.0, help="Reynolds number (peak speed) a/nu; 0 (default) is inviscid")
parser.add_argument("--explicit", action="store_true", help="explicit HLLC solver instead of the projection")
args, _ = parser.parse_known_args()

rho, v_max, a, yc, gamma = 1.0, 1.0, 0.25, 0.15, 1.4  # the center is at Cartesian (y, z) = (yc, 0)
omega = v_max * math.sqrt(2.0 * math.e) / a
c = v_max / args.mach
p_inf = 1.0
pi_inf = rho * c**2 / gamma - p_inf  # stiffened gas with sound speed c at p_inf
turns = 3.0  # of the fluid at the radius of the peak speed
t_stop = turns * 2.0 * math.pi * (a / math.sqrt(2.0)) / v_max

# Cartesian (Y, Z) = (r sin(theta), r cos(theta)), and (u_r, u_theta) = (u_Y sin + u_Z cos, u_Y cos - u_Z sin)
Y, Z = f"(y*sin(z) - {yc})", "(y*cos(z))"
gauss = f"exp(-({Y}**2 + {Z}**2)/{a**2})"
u_Y, u_Z = f"({omega}*{Z}*{gauss})", f"(-{omega}*{Y}*{gauss})"
vel_r, vel_t = f"{u_Y}*sin(z) + {u_Z}*cos(z)", f"{u_Y}*cos(z) - {u_Z}*sin(z)"
pres = f"{p_inf} - {0.25 * rho * omega**2 * a**2}*{gauss}**2"

solver = {"cfl_target": 0.3} if args.explicit else {"cfl_target": 0.4, "proj_method": "T", "proj_max_acfl": 100.0}
if args.re > 0.0:
    solver.update({"viscous": "T", "fluid_pp(1)%Re(1)": args.re / (rho * v_max * a)})

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": 0.5,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * math.pi,
            "cyl_coord": "T",
            "m": 25,
            "n": args.nr - 1,
            "p": 2 * args.nr - 1,
            "cfl_adap_dt": "T",
            "n_start": 0,
            "t_stop": t_stop,
            "t_save": t_stop / 6,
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
            "bc_y%beg": -14,
            "bc_y%end": -15,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            **solver,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%x_centroid": 0.25,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%length_x": 0.5,
            "patch_icpp(1)%radius": 5.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": vel_r,
            "patch_icpp(1)%vel(3)": vel_t,
            "patch_icpp(1)%pres": pres,
            "patch_icpp(1)%alpha_rho(1)": rho,
            "patch_icpp(1)%alpha(1)": 1.0,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%pi_inf": gamma * pi_inf / (gamma - 1.0),
        }
    )
)
