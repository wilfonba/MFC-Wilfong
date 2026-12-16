#!/usr/bin/env python3
"""
Frequency and decay rate of the n = 2 oscillation of a spherical bubble (2D_axisym_oscillating_bubble_projection) against linear
theory.

    check_oscillation.py CASE_DIR [--case-args ARGS] [--tol TOL] [--plot FILE]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save it finds where the gas fraction crosses 0.5
along the axis and along the symmetry plane (the two semi-axes) and the equivalent radius of the gas volume. From the difference
of the semi-axes:

    omega   pi over the mean spacing of its zero crossings; Lamb: omega^2 = 24 sigma / ((3 rho_g + 2 rho_l) R^3)   (n = 2)
    beta    slope of the log of its peaks;                  theory: beta = 20 nu_l / R^2                          (n = 2)

R is the radius of the sphere the mode perturbs. It also prints the relative change of the gas volume over the run. Exits 1 if
|omega / omega_Lamb - 1| exceeds --tol.
"""

import argparse
import json
import math
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps


def crossing(x, a):
    """First position along x where a crosses 0.5, by linear interpolation"""
    i = np.nonzero((a[:-1] - 0.5) * (a[1:] - 0.5) <= 0)[0][0]
    return x[i] + (0.5 - a[i]) * (x[i + 1] - x[i]) / (a[i + 1] - a[i])


def load_case(case_dir, case_args):
    """The case dictionary that case.py prints for these arguments"""
    out = subprocess.run([sys.executable, "case.py", *case_args.split()], cwd=case_dir, capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def cell_volumes(x, r):
    """Volumes per radian of the annular cells, from the cell centers of a grid whose first faces are at x = 0 and r = 0"""

    def faces(c):
        f = [0.0]
        for v in c:
            f.append(2.0 * v - f[-1])
        return np.array(f)

    xf, rf = faces(x), faces(r)
    return np.outer(np.diff(xf), 0.5 * np.diff(rf**2))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.02, help="Fail if |omega / omega_Lamb - 1| exceeds this (default 2 %%).")
    ap.add_argument("--plot", help="Write the comparison figure to this file.")
    args = ap.parse_args()

    d = args.case_dir
    case = load_case(d, args.case_args)
    # Patch 1 is the liquid, patch 2 the bubble; fluid 1 the liquid
    rho_l = case["patch_icpp(1)%alpha_rho(1)"] / case["patch_icpp(1)%alpha(1)"]
    rho_g = case["patch_icpp(2)%alpha_rho(2)"] / case["patch_icpp(2)%alpha(2)"]
    nu_l = 1.0 / (case["fluid_pp(1)%Re(1)"] * rho_l)
    t, a_x, a_r, vol = [], [], [], []
    for k, s in enumerate(discover_timesteps(d, "silo")):
        data = assemble_silo(d, s)
        x, r = (np.asarray(c).ravel() for c in (data.x_cc, data.y_cc))
        gas = np.asarray(data.variables["alpha2"]).squeeze()
        t.append(k * case["t_save"])
        a_x.append(crossing(x, gas[:, 0]))
        a_r.append(crossing(r, gas[0, :]))
        vol.append(float((gas * cell_volumes(x, r)).sum()))
    t, diff, vol = np.array(t), np.array(a_x) - np.array(a_r), np.array(vol)
    # semi-axes R(1 + eps) and R(1 - eps/2)
    radius = (case["patch_icpp(2)%radii(1)"] + 2.0 * case["patch_icpp(2)%radii(2)"]) / 3.0
    z = np.nonzero(diff[:-1] * diff[1:] < 0)[0]
    t_zero = t[z] - diff[z] * (t[z + 1] - t[z]) / (diff[z + 1] - diff[z])
    if len(t_zero) < 3:
        sys.exit("fewer than three zero crossings: the run is too short")
    omega = math.pi / np.mean(np.diff(t_zero))
    peaks = [i for i in range(1, len(diff) - 1) if abs(diff[i]) >= abs(diff[i - 1]) and abs(diff[i]) >= abs(diff[i + 1])]
    beta = -np.polyfit(t[peaks], np.log(np.abs(diff[peaks])), 1)[0]
    omega_lamb = math.sqrt(24.0 * case["sigma"] / ((3.0 * rho_g + 2.0 * rho_l) * radius**3))
    beta_theory = 20.0 * nu_l / radius**2
    print(f"{round(radius / (x[1] - x[0]))} cells per radius, {len(t)} saves to t = {t[-1]:.3f} ({len(t_zero)} zero crossings, {len(peaks)} peaks)")
    print(f"  omega   {omega:.4f}   Lamb   {omega_lamb:.4f}   {omega / omega_lamb - 1:+.2%}")
    print(f"  beta    {beta:.4f}   theory {beta_theory:.4f}   {beta / beta_theory - 1:+.2%}")
    print(f"  relative change of the gas volume   {abs(vol[-1] / vol[0] - 1):.2e}")
    if args.plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        tt = np.linspace(0.0, t[-1], 800)
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(tt, diff[0] * np.cos(omega_lamb * tt) * np.exp(-beta_theory * tt) / radius, "k-", lw=1.0, label="linear theory (Lamb)")
        ax.plot(t, diff / radius, "o", ms=3.5, mfc="none", color="C0", label="MFC projection, axisymmetric")
        ax.set_xlabel("t")
        ax.set_ylabel("(a_x - a_r) / R")
        ax.set_title(f"n = 2 oscillation of a spherical bubble, {round(radius / (x[1] - x[0]))} cells per radius", fontsize=10)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
    err = abs(omega / omega_lamb - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: frequency error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
