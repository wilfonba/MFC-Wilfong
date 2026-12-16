#!/usr/bin/env python3
"""
Hill's spherical vortex (2D_axisym_hill_vortex_projection) against the exact solution, which translates at W without change.

    check_hill.py CASE_DIR [CASE_DIR ...] [--tol TOL] [--plot FILE]

Each CASE_DIR is a finished run (pre_process, simulation, post_process); its --ppr is read from the grid. At every save it takes

    x_c    the center of the vortex: where the axial velocity in the row of cells on the axis peaks (a parabola through the
           largest value and its neighbors)
    rms    the root-mean-square difference of the velocity from the exact field centered at x_0 + W t, over the volume within 3
           radii of it, over W; and max, the largest such difference

and prints the speed of the center (a line through x_c) against W, and rms and max at the last save. --plot writes the figure
of the first directory to FILE. Exits 1 if the speed of the first directory is farther than --tol from W.
"""

import argparse
import json
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

W, A = 1.0, 1.0  # translation speed and radius, as case.py


def exact(x, r, x_c):
    """(u_x, u_r) of the vortex centered at x_c on the grid x (rows) by r (columns)"""
    xi, rr = np.meshgrid(x - x_c, r, indexing="ij")
    s2 = xi**2 + rr**2
    ins = s2 < A**2
    s5 = np.where(ins, 1.0, s2) ** 2.5
    u_x = np.where(ins, W + 1.5 * W * (1.0 - (xi**2 + 2.0 * rr**2) / A**2), W * A**3 * (xi**2 - 0.5 * rr**2) / s5)
    u_r = np.where(ins, 1.5 * W * xi * rr / A**2, 1.5 * W * A**3 * xi * rr / s5)
    return u_x, u_r


def center(x, u_axis):
    i = int(np.argmax(u_axis))
    y0, y1, y2 = u_axis[i - 1 : i + 2]
    return x[i] + 0.5 * (x[i + 1] - x[i - 1]) * 0.5 * (y0 - y2) / (y0 - 2.0 * y1 + y2)


def read(case_dir):
    steps = discover_timesteps(case_dir, "silo")
    d0 = assemble_silo(case_dir, steps[0])
    x, r = (np.asarray(c).ravel() for c in (d0.x_cc, d0.y_cc))
    ppr = round(A / (x[1] - x[0]))
    out = subprocess.run([sys.executable, "case.py", "--ppr", str(ppr)], cwd=case_dir, capture_output=True, text=True, check=True).stdout
    case = json.loads(out)
    saves = []
    for k, s in enumerate(steps):
        d = assemble_silo(case_dir, s)
        saves.append((k * case["t_save"], np.asarray(d.variables["vel1"]).squeeze(), np.asarray(d.variables["vel2"]).squeeze()))
    x_0 = center(x, exact(x, r, center(x, saves[0][1][:, 0]))[0][:, 0])
    rows = []
    for t, u_x, u_r in saves:
        e_x, e_r = exact(x, r, x_0 + W * t)
        near = (x[:, None] - x_0 - W * t) ** 2 + r[None, :] ** 2 < (3.0 * A) ** 2
        diff2, vol = ((u_x - e_x) ** 2 + (u_r - e_r) ** 2)[near], np.broadcast_to(r[None, :], near.shape)[near]  # equal dx dr
        rows.append((t, center(x, u_x[:, 0]), float(np.sqrt(diff2.max()) / W), float(u_x[:, 0].max() / W), float(np.sqrt((diff2 * vol).sum() / vol.sum()) / W)))
    return {"ppr": ppr, "x": x, "r": r, "x_0": x_0, "rows": np.array(rows), "saves": saves}


def plot(run, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x, r, x_0, rows = run["x"], run["r"], run["x_0"], run["rows"]
    t, u_x, u_r = run["saves"][-1]
    e_x, e_r = exact(x, r, x_0 + W * t)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={"width_ratios": [1.5, 1.2, 0.9]})
    lev = np.linspace(-0.8, 0.8, 9)
    cf = ax[0].contourf(x, r, u_r.T, levels=np.linspace(-0.9, 0.9, 19), cmap="RdBu_r", extend="both")
    ax[0].contour(x, r, e_r.T, levels=lev[lev != 0], colors="k", linewidths=0.7)
    ax[0].set_xlim(x_0 + W * t - 3.0, x_0 + W * t + 3.0)
    ax[0].set_ylim(0.0, 2.5)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x / a")
    ax[0].set_ylabel("r / a")
    ax[0].set_title(f"Radial velocity u_r / W at t = {t:g}: MFC projection (color), exact (lines)", fontsize=10)
    fig.colorbar(cf, ax=ax[0], orientation="horizontal", pad=0.2, shrink=0.8, ticks=[-0.8, -0.4, 0.0, 0.4, 0.8])
    for i, k in enumerate(sorted({0, len(run["saves"]) // 2, len(run["saves"]) - 1})):
        tk, ux_k, _ = run["saves"][k]
        ax[1].plot(x, exact(x, r, x_0 + W * tk)[0][:, 0], color=f"C{i}", lw=1.2)
        ax[1].plot(x[:: max(1, run["ppr"] // 8)], ux_k[:: max(1, run["ppr"] // 8), 0], "o", color=f"C{i}", ms=3.5, mfc="none", label=f"t = {tk:g}")
    ax[1].set_xlabel("x / a")
    ax[1].set_ylabel("u_x / W in the cells on the axis")
    ax[1].set_title("symbols: MFC projection, lines: exact", fontsize=10)
    ax[1].legend(frameon=False, fontsize=8)
    ax[2].plot(rows[:, 0], x_0 + W * rows[:, 0], "k-", lw=1.0, label="x_0 + W t")
    ax[2].plot(rows[:, 0], rows[:, 1], "o", ms=4, mfc="none", label="MFC projection")
    ax[2].set_xlabel("t")
    ax[2].set_ylabel("center of the vortex")
    ax[2].set_title(f"{run['ppr']} cells per radius", fontsize=10)
    ax[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dirs", nargs="+")
    ap.add_argument("--tol", type=float, default=0.03, help="Fail if |speed / W - 1| exceeds this (default 3 %%).")
    ap.add_argument("--plot", help="Write the comparison figure to this file.")
    args = ap.parse_args()

    runs = [read(d) for d in args.case_dirs]
    print("cells per radius   speed / W   rms at the end   max at the end   peak u_x / W at the end (exact 2.5)")
    speeds = []
    for run in runs:
        rows = run["rows"]
        speeds.append(np.polyfit(rows[:, 0], rows[:, 1], 1)[0] / W)
        print(f"{run['ppr']:16d}   {speeds[-1]:9.4f}   {rows[-1, 4]:14.3e}   {rows[-1, 2]:14.3e}   {rows[-1, 3]:.4f}")
    if args.plot:
        plot(runs[0], args.plot)
    err = abs(speeds[0] - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: speed error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
