#!/usr/bin/env python3
"""
Hill's spherical vortex at Mach 0.025 with the all-Mach pressure projection on a 2D axisymmetric grid.

Hill's vortex is an exact steady solution of the incompressible Euler equations in the frame that moves with it: a sphere of
radius a in which the azimuthal vorticity is proportional to the distance from the axis, inside the potential flow of a sphere
moving at W through fluid at rest. In the frame of the fluid at rest, with xi the axial distance from the vortex center, r the
distance from the axis and s^2 = xi^2 + r^2,

    inside  (s < a):   u_x = W + (3/2) W (1 - (xi^2 + 2 r^2)/a^2),     u_r = (3/2) W xi r/a^2
    outside (s > a):   u_x = W a^3 (xi^2 - r^2/2)/s^5,                  u_r = (3/2) W a^3 xi r/s^5

so the fluid on the axis moves at up to 5W/2, the radial velocity is as large as the axial one, and the whole pattern translates
along the axis at W without change (README.md compares the run with it). The fluid starts with these velocities at uniform
pressure, which the first pressure solve replaces. Slip walls are 5a from the axis and at both ends.

rho = W = a = 1. A stiffened gas with c = 2.5 W/Mach makes the flow nearly incompressible.
"""

import argparse
import json

parser = argparse.ArgumentParser(description="Hill's spherical vortex, all-Mach pressure projection")
parser.add_argument("--ppr", type=int, default=16, help="cells per vortex radius (default 16)")
args, _ = parser.parse_known_args()

W, a, rho, mach, gamma, p0 = 1.0, 1.0, 1.0, 0.025, 1.4, 1.0
ppr, x0, Lx, Lr, travel = args.ppr, 4.0, 14.0, 5.0, 4.0  # cells per radius, start of the center, domain, distance travelled
c = 2.5 * W / mach
pi_inf = rho * c**2 / gamma - p0  # stiffened gas with sound speed c at p0

xi, s2 = f"(x - {x0})", f"((x - {x0})**2 + y**2)"
inside = f"(0.5 + sign(0.5, {a**2} - {s2}))"  # 1 inside the vortex, 0 outside
vel1 = f"{inside}*({W} + 1.5*{W}*(1 - ({xi}**2 + 2*y**2)/{a**2})) + (1 - {inside})*{W * a**3}*({xi}**2 - 0.5*y**2)/{s2}**2.5"
vel2 = f"{inside}*1.5*{W}*{xi}*y/{a**2} + (1 - {inside})*1.5*{W * a**3}*{xi}*y/{s2}**2.5"

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": Lx,
            "y_domain%beg": 0.0,
            "y_domain%end": Lr,
            "cyl_coord": "T",
            "m": int(Lx * ppr) - 1,
            "n": int(Lr * ppr) - 1,
            "p": 0,
            "cfl_adap_dt": "T",
            "cfl_target": 0.4,
            "n_start": 0,
            "t_stop": travel * a / W,
            "t_save": travel * a / W / 8,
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
            "bc_x%beg": -15,
            "bc_x%end": -15,
            "bc_y%beg": -2,
            "bc_y%end": -15,
            "proj_method": "T",
            "proj_max_acfl": 100.0,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5 * Lx,
            "patch_icpp(1)%y_centroid": 0.5 * Lr,
            "patch_icpp(1)%length_x": Lx,
            "patch_icpp(1)%length_y": Lr,
            "patch_icpp(1)%vel(1)": vel1,
            "patch_icpp(1)%vel(2)": vel2,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%alpha_rho(1)": rho,
            "patch_icpp(1)%alpha(1)": 1.0,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%pi_inf": gamma * pi_inf / (gamma - 1.0),
        }
    )
)
