#!/usr/bin/env python3
"""
A spherical bubble at rest off the axis of a 3D cylindrical grid (3D_cyl_static_bubble_projection) against Laplace's law.

    check_bubble.py CASE_DIR [CASE_DIR ...] [--offset OFF] [--tol TOL] [--plot FILE] [--labels A,B,...]

Each CASE_DIR is a finished run (pre_process, simulation, post_process); --offset is the one it was run with. At every save it
takes

    dp    the volume average of the pressure within 0.5 R of the bubble's center less that beyond 2 R; Laplace: 2 sigma/R
    u     the largest speed, over the capillary velocity sqrt(sigma/(rho_l R))
    drift the distance of the gas's center of volume from the bubble's center, over R

and prints dp and drift at the last save and the largest u of the run. --plot writes the pressure and the speed in the plane
x = 0 of the first directory, and u against time for all, to FILE. Exits 1 if |dp R/(2 sigma) - 1| of the first directory
exceeds --tol.
"""

import argparse
import math
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

R, SIGMA, RHO_L, P0, T_STOP = 1.0, 1.0, 1.0, 100.0, 1.0  # as case.py


def read(case_dir, off):
    steps = discover_timesteps(case_dir, "silo")
    d = assemble_silo(case_dir, steps[0])
    # post_process writes a 3D cylindrical grid as (r, theta, x)
    r, th, x = (np.asarray(c).ravel() for c in (d.x_cc, d.y_cc, d.z_cc))
    RR, TH, XX = np.meshgrid(r, th, x, indexing="ij")
    Y, Z = RR * np.sin(TH), RR * np.cos(TH)
    dist = np.sqrt(XX**2 + (Y - off * R) ** 2 + Z**2)
    core, far = dist < 0.5 * R, dist > 2.0 * R
    t, dp, u, drift = [], [], [], []
    for k, s in enumerate(steps):
        d = assemble_silo(case_dir, s)
        pres, gas = np.asarray(d.variables["pres"]), np.asarray(d.variables["alpha2"])
        speed = np.sqrt(sum(np.asarray(d.variables[v]) ** 2 for v in ("vel1", "vel2", "vel3")))
        t.append(k * T_STOP / (len(steps) - 1))
        dp.append(float((pres * RR)[core].sum() / RR[core].sum() - (pres * RR)[far].sum() / RR[far].sum()) * R / (2.0 * SIGMA))
        u.append(float(speed.max() / math.sqrt(SIGMA / (RHO_L * R))))
        w = gas * RR
        drift.append(math.hypot(float((w * Y).sum() / w.sum()) - off * R, float((w * Z).sum() / w.sum())) / R)
    plane = {"Y": Y[:, :, 0], "Z": Z[:, :, 0], "pres": (pres[:, :, 0] - P0) * R / (2.0 * SIGMA), "speed": speed[:, :, 0] / math.sqrt(SIGMA / (RHO_L * R))}
    return {"ppr": round(R / (x[1] - x[0])), "t": np.array(t), "dp": np.array(dp), "u": np.array(u), "drift": np.array(drift), "plane": plane}


def plot(runs, labels, off, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    pl = runs[0]["plane"]
    Y, Z, pres, speed = (np.concatenate([f, f[:, :1]], axis=1) for f in (pl["Y"], pl["Z"], pl["pres"], pl["speed"]))
    for a, field, title, kw in ((ax[0], pres, "(p - p0) R / (2 sigma)", {"vmin": 0.0, "vmax": 1.0}), (ax[1], speed, "speed / capillary velocity", {})):
        pc = a.pcolormesh(Z, Y, field, cmap="viridis", shading="gouraud", **kw)
        a.plot(0.0, 0.0, "w+", ms=10)
        a.add_patch(plt.Circle((0.0, off * R), R, fill=False, color="w", lw=0.8, ls="--"))
        a.set_xlim(-2.0, 2.0)
        a.set_ylim(-2.0 + off, 2.0 + off)
        a.set_aspect("equal")
        a.set_xlabel("z = r cos(theta)")
        a.set_ylabel("y = r sin(theta)")
        a.set_title(f"{labels[0]}: {title} at x = 0, t = {runs[0]['t'][-1]:g}\n(+ axis of the grid, dashed: the bubble)", fontsize=10)
        fig.colorbar(pc, ax=a, shrink=0.8)
    for run, label in zip(runs, labels):
        ax[2].semilogy(run["t"][1:], run["u"][1:], "o-", ms=3, label=label)
    ax[2].set_xlabel("t / capillary time")
    ax[2].set_ylabel("largest speed / capillary velocity")
    ax[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dirs", nargs="+")
    ap.add_argument("--offset", type=float, nargs="+", default=[0.5], help="Offset of each directory's bubble (one value for all).")
    ap.add_argument("--tol", type=float, default=0.03, help="Fail if |dp R / (2 sigma) - 1| exceeds this (default 3 %%).")
    ap.add_argument("--plot", help="Write the figure to this file.")
    ap.add_argument("--labels", help="Comma-separated labels of the directories in the figure.")
    args = ap.parse_args()

    offs = args.offset * len(args.case_dirs) if len(args.offset) == 1 else args.offset
    runs = [read(d, o) for d, o in zip(args.case_dirs, offs)]
    labels = args.labels.split(",") if args.labels else args.case_dirs
    print("cells per radius   offset   dp R / (2 sigma)   max u / capillary velocity   u at the end   drift / R   directory")
    for run, o, label in zip(runs, offs, labels):
        print(f"{run['ppr']:16d}   {o:6.2f}   {run['dp'][-1]:16.4f}   {run['u'].max():26.3e}   {run['u'][-1]:12.3e}   {run['drift'][-1]:9.2e}   {label}")
    if args.plot:
        plot(runs, labels, offs[0], args.plot)
    err = abs(runs[0]["dp"][-1] - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: Laplace jump error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
