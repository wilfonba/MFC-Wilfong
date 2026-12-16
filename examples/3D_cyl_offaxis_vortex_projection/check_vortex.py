#!/usr/bin/env python3
"""
Off-axis Gaussian vortex (3D_cyl_offaxis_vortex_projection) against its exact solution, which is the initial state.

    check_vortex.py CASE_DIR [CASE_DIR ...] [--re RE] [--tol TOL] [--plot FILE] [--labels A,B,...]

Each CASE_DIR is a finished run (pre_process, simulation, post_process). At the last save it takes

    rms, max   the root-mean-square (over the volume) and the largest difference of the velocity from the exact one, over the
               peak swirl speed
    peak       the largest swirl speed about the vortex center, over the exact peak
    drift      the distance of the pressure minimum's centroid from the vortex center, over the vortex radius a

--re is the Reynolds number the directories were run with: the exact solution is then Taylor's decaying vortex at the last save.
--plot writes a figure of the first two directories to FILE. Exits 1 if the rms of the first directory exceeds --tol.
"""

import argparse
import math
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

V_MAX, A, YC = 1.0, 0.25, 0.15  # as case.py
OMEGA = V_MAX * math.sqrt(2.0 * math.e) / A
T_STOP = 3.0 * 2.0 * math.pi * (A / math.sqrt(2.0)) / V_MAX


def decay(re):
    """Radius d of Taylor's vortex at T_STOP and the factor (a/d)^4 on its swirl"""
    d2 = A**2 + (4.0 * V_MAX * A / re * T_STOP if re > 0.0 else 0.0)
    return math.sqrt(d2), (A**2 / d2) ** 2


def read(case_dir, re):
    rad, amp = decay(re)
    steps = discover_timesteps(case_dir, "silo")
    d = assemble_silo(case_dir, steps[-1])
    # post_process writes a 3D cylindrical grid as (r, theta, x); the fields are moved to (x, r, theta) here
    r, th, x = (np.asarray(c).ravel() for c in (d.x_cc, d.y_cc, d.z_cc))
    u_r, u_t, pres = (np.moveaxis(np.asarray(d.variables[v]), 2, 0) for v in ("vel2", "vel3", "pres"))
    R, TH = np.meshgrid(r, th, indexing="ij")
    Y, Z = R * np.sin(TH) - YC, R * np.cos(TH)
    s = np.sqrt(Y**2 + Z**2)
    g = amp * np.exp(-(s**2) / rad**2)
    e_Y, e_Z = OMEGA * Z * g, -OMEGA * Y * g
    u_Y = u_r * np.sin(TH)[None] + u_t * np.cos(TH)[None]
    u_Z = u_r * np.cos(TH)[None] - u_t * np.sin(TH)[None]
    diff2 = (u_Y - e_Y[None]) ** 2 + (u_Z - e_Z[None]) ** 2
    w = np.broadcast_to(R[None], diff2.shape)
    swirl = (u_Y * Z[None] - u_Z * Y[None]) / np.maximum(s[None], 1.0e-12)  # about the vortex center
    dp = np.clip(pres.max() - pres - 0.5 * (pres.max() - pres.min()), 0.0, None) * w
    drift = math.hypot(float((dp * Y[None]).sum() / dp.sum()), float((dp * Z[None]).sum() / dp.sum())) / A
    mid = len(x) // 2
    return {
        "nr": len(r),
        "rms": float(np.sqrt((diff2 * w).sum() / w.sum()) / V_MAX),
        "max": float(np.sqrt(diff2.max()) / V_MAX),
        "peak": float(swirl.max() / (amp * rad / A * V_MAX)),
        "drift": drift,
        "s": s,
        "swirl": swirl[mid],
        "speed": np.sqrt(u_Y[mid] ** 2 + u_Z[mid] ** 2),
        "Y": Y + YC,
        "Z": Z,
        "axis_ring": R < r[1],
    }


def plot(runs, labels, path, re):
    rad, amp = decay(re)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, len(runs) + 1, figsize=(5.0 * (len(runs) + 1), 4.4))
    for i, (run, label) in enumerate(zip(runs, labels)):
        # close the ring for the plot
        Y, Z, c = (np.concatenate([f, f[:, :1]], axis=1) for f in (run["Y"], run["Z"], run["speed"]))
        pc = ax[i].pcolormesh(Z, Y, c, vmin=0.0, vmax=amp * rad / A, cmap="viridis", shading="gouraud")
        ax[i].plot(0.0, 0.0, "w+", ms=10)
        ax[i].add_patch(plt.Circle((0.0, YC), rad / math.sqrt(2.0), fill=False, color="w", lw=0.8, ls="--"))
        ax[i].set_xlim(-0.6, 0.6)
        ax[i].set_ylim(-0.45, 0.75)
        ax[i].set_aspect("equal")
        ax[i].set_xlabel("z = r cos(theta)")
        ax[i].set_ylabel("y = r sin(theta)")
        ax[i].set_title(f"{label}: speed after 3 turns\n(+ axis of the grid, dashed: exact peak)", fontsize=10)
        fig.colorbar(pc, ax=ax[i], shrink=0.8)
    s = np.linspace(0.0, 0.8, 400)
    for i, (run, label) in enumerate(zip(runs, labels)):
        ax[-1].plot(run["s"].ravel(), run["swirl"].ravel(), ".", ms=2.0, color=f"C{i}", alpha=0.5, label=f"{label}, every cell")
    ring = runs[0]["axis_ring"]
    ax[-1].plot(runs[0]["s"][ring], runs[0]["swirl"][ring], "o", ms=5, mfc="none", color="k", label=f"{labels[0]}, cells on the axis")
    ax[-1].plot(s, amp * OMEGA * s * np.exp(-(s**2) / rad**2), "k-", lw=1.0, label="exact")
    if re > 0.0:
        ax[-1].plot(s, OMEGA * s * np.exp(-(s**2) / A**2), "k:", lw=0.8, label="initial")
    ax[-1].set_xlim(0.0, 0.8)
    ax[-1].set_xlabel("distance from the vortex center")
    ax[-1].set_ylabel("swirl speed about the vortex center")
    ax[-1].set_title(f"{runs[0]['nr']} cells across the radius", fontsize=10)
    ax[-1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dirs", nargs="+")
    ap.add_argument("--tol", type=float, default=0.03, help="Fail if the rms velocity error exceeds this (default 0.03).")
    ap.add_argument("--re", type=float, default=0.0, help="Reynolds number of the runs (default 0, inviscid).")
    ap.add_argument("--plot", help="Write the comparison figure to this file.")
    ap.add_argument("--labels", help="Comma-separated labels of the directories in the figure.")
    args = ap.parse_args()

    runs = [read(d, args.re) for d in args.case_dirs]
    print("cells across the radius   rms error   max error   peak swirl / exact   drift / a   directory")
    for run, d in zip(runs, args.case_dirs):
        print(f"{run['nr']:23d}   {run['rms']:9.3e}   {run['max']:9.3e}   {run['peak']:18.4f}   {run['drift']:9.2e}   {d}")
    if args.plot:
        labels = args.labels.split(",") if args.labels else args.case_dirs
        plot(runs[:2], labels[:2], args.plot, args.re)
    ok = runs[0]["rms"] <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: rms error {runs[0]['rms']:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
