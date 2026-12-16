#!/usr/bin/env python3
"""
A spherical bubble at rest (2D_axisym_oscillating_bubble_projection with --eps 0) against Laplace's law.

    check_laplace.py CASE_DIR [CASE_DIR ...] [--tol TOL] [--plot FILE]

Each CASE_DIR is a finished run (pre_process, simulation, post_process) of case.py --eps 0; its --ppr is read from the grid. At
every save it takes

    dp    the volume average of the pressure within 0.5 R of the center less that beyond 2 R; Laplace: 2 sigma / R
    u     the largest speed, over the capillary velocity sqrt(sigma / (rho_l R))

and prints dp at the last save and the largest u of the run. --plot writes the pressure along the row of cells on the axis at the
last save, and u against time, to FILE. Exits 1 if |dp R / (2 sigma) - 1| of the first directory exceeds --tol.
"""

import argparse
import math
import sys

import numpy as np
from check_oscillation import cell_volumes, load_case

from mfc.viz import assemble_silo, discover_timesteps


def read(case_dir):
    steps = discover_timesteps(case_dir, "silo")
    d0 = assemble_silo(case_dir, steps[0])
    x, r = (np.asarray(c).ravel() for c in (d0.x_cc, d0.y_cc))
    ppr = round(1.0 / (x[1] - x[0]))
    case = load_case(case_dir, f"--eps 0 --ppr {ppr}")
    radius, sigma = case["patch_icpp(2)%radii(1)"], case["sigma"]
    rho_l = case["patch_icpp(1)%alpha_rho(1)"] / case["patch_icpp(1)%alpha(1)"]
    vol = cell_volumes(x, r)
    dist = np.sqrt(x[:, None] ** 2 + r[None, :] ** 2)
    core, far = dist < 0.5 * radius, dist > 2.0 * radius
    t, dp, u = [], [], []
    for k, s in enumerate(steps):
        d = assemble_silo(case_dir, s)
        pres = np.asarray(d.variables["pres"]).squeeze()
        speed = np.sqrt(sum(np.asarray(d.variables[v]).squeeze() ** 2 for v in ("vel1", "vel2")))
        t.append(k * case["t_save"])
        dp.append(float((pres * vol)[core].sum() / vol[core].sum() - (pres * vol)[far].sum() / vol[far].sum()))
        u.append(float(speed.max() / math.sqrt(sigma / (rho_l * radius))))
    return {"ppr": ppr, "t": np.array(t), "dp": np.array(dp) * radius / (2.0 * sigma), "u": np.array(u), "x": x / radius, "p_axis": (pres[:, 0] - case["patch_icpp(1)%pres"]) * radius / (2.0 * sigma)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dirs", nargs="+")
    ap.add_argument("--tol", type=float, default=0.02, help="Fail if |dp R / (2 sigma) - 1| exceeds this (default 2 %%).")
    ap.add_argument("--plot", help="Write the figure to this file.")
    args = ap.parse_args()

    runs = [read(d) for d in args.case_dirs]
    print("cells per radius   dp R / (2 sigma)   max u / sqrt(sigma / (rho_l R))")
    for run in runs:
        print(f"{run['ppr']:16d}   {run['dp'][-1]:16.4f}   {run['u'].max():.3e}")
    if args.plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for i, run in enumerate(runs):
            ax[0].plot(run["x"], run["p_axis"], color=f"C{i}", lw=1.2, label=f"{run['ppr']} cells per radius")
            ax[1].semilogy(run["t"][1:], run["u"][1:], color=f"C{i}", lw=1.2, label=f"{run['ppr']} cells per radius")
        ax[0].axhline(1.0, color="k", ls="--", lw=0.8, label="Laplace, 2 sigma / R")
        ax[0].set_xlim(0.0, 2.5)
        ax[0].set_xlabel("x / R, along the axis")
        ax[0].set_ylabel("(p - p0) R / (2 sigma)")
        ax[0].set_title(f"Pressure at t = {runs[0]['t'][-1]:.2f}", fontsize=10)
        ax[1].set_xlabel("t")
        ax[1].set_ylabel("max |u| / sqrt(sigma / (rho_l R))")
        ax[1].set_title("Spurious currents", fontsize=10)
        for a in ax:
            a.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
    err = abs(runs[0]["dp"][-1] - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: pressure jump error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
