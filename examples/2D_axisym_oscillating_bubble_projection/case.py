#!/usr/bin/env python3
"""
Axisymmetric oscillating bubble with the all-Mach pressure projection: a validation of surface tension on a 2D axisymmetric grid.

A gas bubble of radius R in a liquid starts at rest as a spheroid of semi-axes R(1 + eps) along the axis and R(1 - eps/2) across
it, the n = 2 shape mode R(1 + eps P_2(cos theta)), and oscillates about its sphere under surface tension. For small eps the
difference of the semi-axes follows (3/2) eps R cos(w t) exp(-b t), with Lamb's frequency of a spherical interface,
w^2 = n (n + 1)(n - 1)(n + 2) sigma/(((n + 1) rho_g + n rho_l) R^3), and the viscous decay of a bubble's irrotational mode,
b = (n + 2)(2n + 1) nu_l/R^2; the gas, 1000 times lighter and 100 times less viscous, adds little to either. Half of the bubble is
simulated, with a symmetry plane at x = 0, the axis at r = 0 and slip walls 4R away.

rho_l = R = sigma = 1. The liquid is a stiffened gas with sound speed 100 and the bubble an ideal gas (sound speed ~370) against
flow speeds of ~0.1, so the flow is incompressible to O(Mach^2) and the projection steps at the capillary limit. The reference
pressure p0 = 100 keeps the bubble's breathing mode (Minnaert, omega_0^2 = 3 gamma p0/(rho_l R^2), about 20) well above the shape
mode's 3.46, so the two do not exchange energy.

--eps 0 starts the bubble as a sphere at its Laplace pressure, p0 + 2 sigma/R, which it must keep at rest (check_laplace.py).
"""

import argparse
import json
import math

parser = argparse.ArgumentParser(description="Axisymmetric oscillating bubble, all-Mach pressure projection")
parser.add_argument("--eps", type=float, default=0.05, help="amplitude of the n = 2 mode (default 0.05); 0 for the static bubble")
parser.add_argument("--ppr", type=int, default=32, help="cells per radius (default 32)")
parser.add_argument("--periods", type=float, default=5.0, help="length of the run in periods of the n = 2 mode (default 5)")
parser.add_argument("--model", choices=["csf", "stress"], default="csf", help="surface tension model (default csf, balanced force)")
args, _ = parser.parse_known_args()

R, eps, L, ppr = 1.0, args.eps, 4.0, args.ppr  # bubble radius, mode amplitude, domain size, cells per radius
rho_l, rho_g, mu_l, mu_g, sigma = 1.0, 1.0e-3, 1.0e-2, 1.0e-4, 1.0
gamma, gamma_g, c0, p0 = 4.4, 1.4, 100.0, 100.0  # liquid stiffened-gas exponent, gas ratio of heats, liquid sound speed
omega = math.sqrt(24 * sigma / ((3 * rho_g + 2 * rho_l) * R**3))  # n = 2
periods = args.periods
t_stop = periods * 2 * math.pi / omega

pi_inf_l = c0**2 * rho_l / gamma - p0
eps_a = 1.0e-8

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": L,
            "y_domain%beg": 0.0,
            "y_domain%end": L,
            "cyl_coord": "T",
            "m": int(L * ppr) - 1,
            "n": int(L * ppr) - 1,
            "p": 0,
            "cfl_adap_dt": "T",
            "cfl_target": 0.4,
            "n_start": 0,
            "t_stop": t_stop,
            "t_save": t_stop / round(20 * periods),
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
            "bc_y%beg": -2,
            "bc_y%end": -15,
            "proj_method": "T",
            "proj_max_acfl": 100.0,
            "int_comp": 2,
            "ic_beta": 0.8,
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
            # Liquid
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5 * L,
            "patch_icpp(1)%y_centroid": 0.5 * L,
            "patch_icpp(1)%length_x": L,
            "patch_icpp(1)%length_y": L,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%alpha_rho(1)": (1 - eps_a) * rho_l,
            "patch_icpp(1)%alpha_rho(2)": eps_a * rho_g,
            "patch_icpp(1)%alpha(1)": 1 - eps_a,
            "patch_icpp(1)%alpha(2)": eps_a,
            "patch_icpp(1)%cf_val": 0,
            # The spheroidal bubble, centered on the axis at the symmetry plane, at the sphere's Laplace pressure
            "patch_icpp(2)%geometry": 5,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%smoothen": "T",
            "patch_icpp(2)%smooth_patch_id": 1,
            "patch_icpp(2)%smooth_coeff": 0.95,
            "patch_icpp(2)%x_centroid": 0.0,
            "patch_icpp(2)%y_centroid": 0.0,
            "patch_icpp(2)%radii(1)": R * (1 + eps),
            "patch_icpp(2)%radii(2)": R * (1 - 0.5 * eps),
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%pres": p0 + 2 * sigma / R,
            "patch_icpp(2)%alpha_rho(1)": eps_a * rho_l,
            "patch_icpp(2)%alpha_rho(2)": (1 - eps_a) * rho_g,
            "patch_icpp(2)%alpha(1)": eps_a,
            "patch_icpp(2)%alpha(2)": 1 - eps_a,
            "patch_icpp(2)%cf_val": 1,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%pi_inf": gamma * pi_inf_l / (gamma - 1.0),
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%gamma": 1.0 / (gamma_g - 1.0),
        }
    )
)
