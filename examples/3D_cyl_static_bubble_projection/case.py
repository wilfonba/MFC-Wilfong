#!/usr/bin/env python3
"""
A spherical bubble at rest off the axis of a 3D cylindrical grid, with the all-Mach pressure projection: a validation of surface
tension there.

A gas bubble of radius R in a liquid 1000 times denser starts at rest at its Laplace pressure, p0 + 2 sigma/R, which it must
keep (README.md). Its center is --offset radii from the axis of the grid (default 0.5), so the interface crosses the axis and
is not aligned with the grid anywhere: the curvature needs its azimuthal terms, and the capillary force its balance with the
pressure gradient on the azimuthal faces and across the axis. Half of the bubble is simulated, with a symmetry plane at x = 0
and slip walls 3 R from its center.

rho_l = R = sigma = 1, mu_l = 0.01. The liquid is a stiffened gas with sound speed 100 and the bubble an ideal gas.

--model stress uses the capillary stress tensor instead of the balanced-force model.
"""

import argparse
import json
import math

parser = argparse.ArgumentParser(description="Static bubble off the axis of a 3D cylindrical grid, all-Mach pressure projection")
parser.add_argument("--ppr", type=int, default=12, help="cells per radius along x and r (default 12)")
parser.add_argument("--offset", type=float, default=0.5, help="distance of the bubble's center from the axis over R (default 0.5)")
parser.add_argument("--model", choices=["csf", "stress"], default="csf", help="surface tension model (default csf, balanced force)")
args, _ = parser.parse_known_args()

R, ppr, off = 1.0, args.ppr, args.offset
Lx, Lr = 3.0, 3.0 + args.offset  # domain along x and r
rho_l, rho_g, mu_l, mu_g, sigma = 1.0, 1.0e-3, 1.0e-2, 1.0e-4, 1.0
gamma, gamma_g, c0, p0 = 4.4, 1.4, 100.0, 100.0  # liquid stiffened-gas exponent, gas ratio of heats, liquid sound speed
pi_inf_l = c0**2 * rho_l / gamma - p0
eps_a = 1.0e-8
t_stop = 1.0 * math.sqrt(rho_l * R**3 / sigma)  # one capillary time

fluid = {"vel(1)": 0.0, "vel(2)": 0.0, "vel(3)": 0.0}
liquid = {**fluid, "pres": p0, "alpha_rho(1)": (1 - eps_a) * rho_l, "alpha_rho(2)": eps_a * rho_g, "alpha(1)": 1 - eps_a, "alpha(2)": eps_a, "cf_val": 0}
gas = {**fluid, "pres": p0 + 2 * sigma / R, "alpha_rho(1)": eps_a * rho_l, "alpha_rho(2)": (1 - eps_a) * rho_g, "alpha(1)": eps_a, "alpha(2)": 1 - eps_a}
gas["cf_val"] = 1

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": Lx,
            "y_domain%beg": 0.0,
            "y_domain%end": Lr,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * math.pi,
            "cyl_coord": "T",
            "m": int(Lx * ppr) - 1,
            "n": int(Lr * ppr) - 1,
            "p": 8 * ppr - 1,
            "cfl_adap_dt": "T",
            "cfl_target": 0.4,
            "n_start": 0,
            "t_stop": t_stop,
            "t_save": t_stop / 10,
            "num_patches": 2,
            "model_eqns": 2,
            "num_fluids": 2,
            "time_stepper": 3,
            "weno_order": 5,
            "weno_eps": 1.0e-16,
            "mp_weno": "T",
            "riemann_solver": 2,
            "wave_speeds": 1,
            "avg_state": 2,
            "bc_x%beg": -2,
            "bc_x%end": -15,
            "bc_y%beg": -14,
            "bc_y%end": -15,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "proj_method": "T",
            "proj_max_acfl": 100.0,
            "viscous": "T",
            "fluid_pp(1)%Re(1)": 1.0 / mu_l,
            "fluid_pp(2)%Re(1)": 1.0 / mu_g,
            "surface_tension": "T",
            "sigma": sigma,
            "surface_tension_model": args.model,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            # Liquid: a cylinder about the axis that covers the domain
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%x_centroid": 0.5 * Lx,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%length_x": Lx,
            "patch_icpp(1)%radius": 2.0 * Lr,
            **{f"patch_icpp(1)%{k}": v for k, v in liquid.items()},
            # The bubble, a sphere placed in Cartesian (x, y, z) = (x, r sin(theta), r cos(theta))
            "patch_icpp(2)%geometry": 8,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%smoothen": "T",
            "patch_icpp(2)%smooth_patch_id": 1,
            "patch_icpp(2)%smooth_coeff": 0.95,
            "patch_icpp(2)%x_centroid": 0.0,
            "patch_icpp(2)%y_centroid": off * R,
            "patch_icpp(2)%z_centroid": 0.0,
            "patch_icpp(2)%radius": R,
            **{f"patch_icpp(2)%{k}": v for k, v in gas.items()},
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%pi_inf": gamma * pi_inf_l / (gamma - 1.0),
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%gamma": 1.0 / (gamma_g - 1.0),
        }
    )
)
