#!/usr/bin/env python3
"""
Startup of Hagen-Poiseuille pipe flow (2D_axisym_pipe_projection) against the exact transient.

    check_pipe.py CASE_DIR [CASE_DIR ...] [--tol TOL] [--plot FILE]

Each CASE_DIR is a finished run (pre_process, simulation, post_process) holding the case.py it ran; its --ny is read from the
grid. At every save after the first, the x-averaged axial velocity is compared with

    u(r, t) = U (1 - r^2/R^2) - 8 U sum_n J0(l_n r/R) / (l_n^3 J1(l_n)) exp(-l_n^2 nu t/R^2),    U = G R^2/(4 nu)

for the body force G (g_x) and the zeros l_n of J0, and the largest difference over the radius, divided by U, is printed. With
several directories (runs at different --ny) the order of convergence of the error at the last save is printed too. --plot writes the
profiles of the first directory, and the errors of all of them, to FILE. Exits 1 if the largest error of the first directory
exceeds --tol.
"""

import argparse
import json
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps


def bessel(order, x):
    """J0 or J1 from Bessel's integral, by the trapezoid rule over a period (spectrally accurate)"""
    th = np.linspace(0.0, np.pi, 400, endpoint=False) + np.pi / 800
    return np.cos(order * th - np.multiply.outer(x, np.sin(th))).mean(-1)


def j0_zeros(count):
    """The first zeros of J0: Newton from McMahon's estimate"""
    z = (np.arange(1, count + 1) - 0.25) * np.pi
    for _ in range(6):
        z = z + bessel(0, z) / bessel(1, z)
    return z


def exact(r, t, radius, nu, u_c):
    lam = j0_zeros(60)
    decay = (bessel(0, np.outer(lam, r / radius)) * (8.0 / (lam**3 * bessel(1, lam)) * np.exp(-(lam**2) * nu * t / radius**2))[:, None]).sum(0)
    return u_c * (1.0 - (r / radius) ** 2 - decay)


def read(case_dir):
    """(ny, R, nu, U, [(t, r, u)]) of a finished run"""
    steps = discover_timesteps(case_dir, "silo")
    ny = np.asarray(assemble_silo(case_dir, steps[0]).y_cc).size
    out = subprocess.run([sys.executable, "case.py", "--ny", str(ny)], cwd=case_dir, capture_output=True, text=True, check=True).stdout
    case = json.loads(out)
    radius = case["y_domain%end"]
    nu = 1.0 / (case["fluid_pp(1)%Re(1)"] * case["patch_icpp(1)%alpha_rho(1)"])
    rows = []
    for s in steps[1:]:
        d = assemble_silo(case_dir, s)
        rows.append((s * case["dt"], np.asarray(d.y_cc).ravel(), np.asarray(d.variables["vel1"]).squeeze().mean(axis=0)))
    return ny, radius, nu, case["g_x"] * radius**2 / (4.0 * nu), rows


def plot(run, grids, path):
    """Profiles of run against the exact transient and, with several grids (rows of cells and final error), their convergence"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ny, radius, nu, u_c, rows = run
    fig, ax = plt.subplots(1, 2 if len(grids) > 1 else 1, figsize=(11 if len(grids) > 1 else 5.5, 4.2), squeeze=False)
    a = ax[0, 0]
    rr = np.linspace(0.0, radius, 300)
    shown = [rows[i] for i in sorted({min(len(rows) - 1, k) for k in (0, 2, 5, 9, len(rows) - 1)})]
    for i, (t, r, u) in enumerate(shown):
        a.plot(exact(rr, t, radius, nu, u_c) / u_c, rr / radius, color=f"C{i}", lw=1.2)
        a.plot(u[:: max(1, ny // 16)] / u_c, r[:: max(1, ny // 16)] / radius, "o", color=f"C{i}", ms=4, mfc="none", label=f"t = {t:g}")
    a.set_xlabel("u / U")
    a.set_ylabel("r / R")
    a.set_title(f"Pipe start-up, {ny} cells across the radius\nsymbols: MFC projection, lines: exact", fontsize=10)
    a.legend(frameon=False, fontsize=8)
    if len(grids) > 1:
        b = ax[0, 1]
        n, errs = grids[:, 0], grids[:, 1]
        b.loglog(n, errs, "o-", label="max |u - exact| / U at the last save")
        b.loglog(n, errs[0] * (n[0] / n) ** 2, "k--", lw=0.8, label="second order")
        b.set_xlabel("cells across the radius")
        b.set_ylabel("error")
        b.set_xticks(n, [f"{int(v)}" for v in n])
        b.minorticks_off()
        b.legend(frameon=False, fontsize=8)
        b.set_title("Grid convergence", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dirs", nargs="+")
    ap.add_argument("--tol", type=float, default=1.0e-3, help="Fail if max |u - exact| / U exceeds this (default 1e-3).")
    ap.add_argument("--plot", help="Write the comparison figure to this file.")
    args = ap.parse_args()

    runs, final, worst0 = [], [], None
    for case_dir in args.case_dirs:
        run = read(case_dir)
        ny, radius, nu, u_c, rows = run
        errs = [(t, float(np.abs(u - exact(r, t, radius, nu, u_c)).max() / u_c)) for t, r, u in rows]
        print(f"{case_dir}: {ny} cells across the radius, {len(rows)} saves")
        print("       t   max |u - exact| / U")
        for t, e in errs[:: max(1, len(errs) // 10)] + ([errs[-1]] if (len(errs) - 1) % max(1, len(errs) // 10) else []):
            print(f"{t:8.3f}   {e:.3e}")
        runs.append(run)
        final.append(errs[-1][1])
        worst0 = max(e for _, e in errs) if worst0 is None else worst0
    grids = sorted(zip([r[0] for r in runs], final))
    for (n0, e0), (n1, e1) in zip(grids, grids[1:]):
        print(f"order of convergence, {n0} to {n1} cells: {np.log(e0 / e1) / np.log(n1 / n0):.2f}")
    if args.plot:
        plot(runs[0], np.array(grids), args.plot)
    ok = worst0 <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: largest error {worst0:.3e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
