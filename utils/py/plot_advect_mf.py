#!/usr/bin/env python3
"""Check the uniform dust advection test (INIT=ADVECT_MF, NFLUID>=1, no drag).

Setup: tests/advect_mf/advect_mf*.nml
    1D: make NDIM=1 HYDRO=1 NFLUID=1 INIT=ADVECT_MF MPI=1
    3D: make NDIM=3 HYDRO=1 NFLUID=1 INIT=ADVECT_MF  (dir_dustywave=1, 2 or 3)
    scalars: add MFPSCAL=3 and use advect_mf_scal.nml (size + density + 1 generic)
After one box crossing the exact solution is the initial state.

Usage (from tests/advect_mf/):
    python3 ../../ramses2/utils/py/plot_advect_mf.py OUT_INI OUT_END [--ref1d OUT_1D_END] [--dir N] [--tag NAME]
Examples:
    python3 ../../ramses2/utils/py/plot_advect_mf.py run1d/output_00001 run1d/output_00002
    python3 ../../ramses2/utils/py/plot_advect_mf.py run3d_y/output_00001 run3d_y/output_00002 --ref1d run1d_32/output_00002

Checks (outputs are single precision, so tolerances are ~1e-6):
    - dust mass of each fluid conserved
    - fields uniform in the directions transverse to the advection
    - gas stays uniform and at rest (no drag)
    - dust velocity stays uniform
    - with --ref1d: profile along the advection direction equal to the 1D run
    - if MFPSCAL>0 (fluid_grain_size_*, fluid_grain_density_*, fluid_pscal*_* in the output):
        grain size/density stay uniform, mass of rho_d*scalar conserved,
        L1 of the generic scalar profile (end vs initial, info)
Prints the L1 error of rho_d (end vs initial) and writes advect_mf_<tag>.png.
"""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ramses_io.py is in this file's folder (ramses2/utils/py)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TOL = 1e-5   # single-precision outputs


def scalar_names(names, i):
    """Names of the passive scalars of dust fluid i, in file order."""
    return [n for n in names
            if n.endswith("_%d" % i) and (n.startswith("fluid_grain_size_")
                                          or n.startswith("fluid_grain_density_")
                                          or n.startswith("fluid_pscal"))]


def load(out):
    """Leaf cells of an output: info, positions (ndim, n) from 0, dx, fields, scalars."""
    import ramses_io
    info = ramses_io.rd_info_txt(os.path.join(out, "info.txt"))
    names = ramses_io.rd_var_names(os.path.join(out, "hydro_header.txt"))
    nfluid = sum(1 for n in names if n.startswith("fluid_density_"))
    if nfluid == 0:
        sys.exit("No fluid_density_* in %s: compile with NFLUID>=1" % out)
    fields = ["density", "velocity_x", "velocity_y", "velocity_z"]
    for i in range(1, nfluid+1):
        fields += ["fluid_density_%d" % i, "fluid_v_x_%d" % i,
                   "fluid_v_y_%d" % i, "fluid_v_z_%d" % i]
    scal = {i: scalar_names(names, i) for i in range(1, nfluid+1)}
    for i in scal:
        fields += scal[i]
    c = ramses_io.leaf_cells(out, fields=fields)
    dx = np.asarray(c.dx, dtype=np.float64)
    x = np.asarray(c.x, dtype=np.float64).reshape(-1, len(dx))
    x = x-(x-0.5*dx).min(axis=1)[:, None]
    f = {k: np.asarray(c[k], dtype=np.float64) for k in fields}
    return info, x, dx, f, nfluid, scal


def profile(xd, val, ncell):
    """Mean and max-min spread of val in the ncell slabs along the advection direction."""
    edges = np.linspace(0.0, xd.max()+0.5*(xd.max()-xd.min())/max(ncell-1, 1), ncell+1)
    k = np.clip(np.digitize(xd, edges)-1, 0, ncell-1)
    cnt = np.bincount(k, minlength=ncell)
    mean = np.bincount(k, val, ncell)/np.where(cnt > 0, cnt, 1)
    vmax = np.full(ncell, -np.inf)
    vmin = np.full(ncell, np.inf)
    np.maximum.at(vmax, k, val)
    np.minimum.at(vmin, k, val)
    mean[cnt == 0] = np.nan
    return 0.5*(edges[1:]+edges[:-1]), mean, vmax-vmin


def find_dir(x, rhod):
    """Advection direction = axis along which rho_d varies most (1-based)."""
    ndim = x.shape[0]
    if ndim == 1:
        return 1
    var = []
    for d in range(ndim):
        _, m, _ = profile(x[d], rhod, len(np.unique(np.round(x[d], 12))))
        var.append(np.nanstd(m))
    return int(np.argmax(var))+1


def check(name, value, tol):
    ok = value <= tol
    print("  %-46s %10.3e  (tol %.0e)  %s" % (name, value, tol, "PASS" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out_ini")
    p.add_argument("out_end")
    p.add_argument("--ref1d", default=None, help="final output of the 1D run (same resolution)")
    p.add_argument("--dir", type=int, default=0, help="advection direction 1/2/3 (default: auto)")
    p.add_argument("--tag", default=None, help="suffix of the png name")
    a = p.parse_args()

    info0, x0, dx0, f0, nfluid, scal = load(a.out_ini)
    info1, x1, dx1, f1, _, _ = load(a.out_end)
    ndim = x0.shape[0]
    d = a.dir if a.dir > 0 else find_dir(x0, f0["fluid_density_1"])
    ax = "xyz"[d-1]
    ncell = int(round(1.0/dx1.min()*(x1[d-1].max()+0.5*dx1.min())))
    vol0, vol1 = dx0**ndim, dx1**ndim
    tag = a.tag or "%dd_%s" % (ndim, ax)
    print("NDIM=%d, nfluid=%d, advection along %s, %d cells along %s, t=%.4g -> %.4g"
          % (ndim, nfluid, ax, ncell, ax, info0.get("time", np.nan), info1.get("time", np.nan)))

    ok = True
    vgas = ["velocity_x", "velocity_y", "velocity_z"]
    rho0 = np.mean(f0["density"])
    print("Gas (no drag: must stay uniform and at rest)")
    ok &= check("max |rho - rho0|/rho0", np.max(np.abs(f1["density"]-rho0))/rho0, TOL)
    ok &= check("max |v_gas| / c_s(=1)", max(np.max(np.abs(f1[v])) for v in vgas), TOL)

    res = {}
    for i in range(1, nfluid+1):
        rd0, rd1 = f0["fluid_density_%d" % i], f1["fluid_density_%d" % i]
        vd1 = [f1["fluid_v_%s_%d" % (c, i)] for c in "xyz"]
        print("Dust fluid %d" % i)
        m0, m1 = np.sum(rd0*vol0), np.sum(rd1*vol1)
        ok &= check("dust mass |M1-M0|/M0", abs(m1-m0)/m0, TOL)
        v0 = np.mean(f0["fluid_v_%s_%d" % (ax, i)])
        ok &= check("max |v_d,%s - v0|/|v0|" % ax, np.max(np.abs(vd1[d-1]-v0))/abs(v0), TOL)
        for c in range(3):
            if c != d-1:
                ok &= check("max |v_d,%s|/|v0|" % "xyz"[c], np.max(np.abs(vd1[c]))/abs(v0), TOL)
        xb, p0, s0 = profile(x0[d-1], rd0, ncell)
        _, p1, s1 = profile(x1[d-1], rd1, ncell)
        if ndim > 1:
            ok &= check("transverse spread of rho_d / max rho_d", np.nanmax(s1)/np.nanmax(p1), TOL)
        l1 = np.nanmean(np.abs(p1-p0))/np.nanmean(np.abs(p0-np.nanmean(p0)))
        print("  %-46s %10.3e  (numerical diffusion, info)" % ("L1(rho_d end - ini)/L1(perturbation)", l1))
        res[i] = (xb, p0, p1)
        if a.ref1d:
            _, xr, dxr, fr, _, _ = load(a.ref1d)
            _, pr, _ = profile(xr[0], fr["fluid_density_%d" % i], ncell)
            ok &= check("max |profile - 1D run| / max rho_d", np.nanmax(np.abs(p1-pr))/np.nanmax(p1), TOL)
            res[i] = (xb, p0, p1, pr)

    # Passive scalars of the dust fluids (primitive: value per unit dust mass)
    ress = {}
    for i in range(1, nfluid+1):
        rd0, rd1 = f0["fluid_density_%d" % i], f1["fluid_density_%d" % i]
        for n in scal[i]:
            s0, s1 = f0[n], f1[n]
            print("Scalar %s" % n)
            ms0, ms1 = np.sum(rd0*s0*vol0), np.sum(rd1*s1*vol1)
            ok &= check("mass of rho_d*s |M1-M0|/|M0|", abs(ms1-ms0)/abs(ms0), TOL)
            if np.ptp(s0) <= TOL*np.max(np.abs(s0)):
                ok &= check("uniform: max |s - s0|/|s0|", np.max(np.abs(s1-np.mean(s0)))/abs(np.mean(s0)), TOL)
            else:
                xb, q0, _ = profile(x0[d-1], s0, ncell)
                _, q1, sp1 = profile(x1[d-1], s1, ncell)
                if ndim > 1:
                    ok &= check("transverse spread of s / max s", np.nanmax(sp1)/np.nanmax(np.abs(q1)), TOL)
                l1 = np.nanmean(np.abs(q1-q0))/np.nanmean(np.abs(q0-np.nanmean(q0)))
                print("  %-46s %10.3e  (numerical diffusion, info)" % ("L1(s end - ini)/L1(perturbation)", l1))
                ress[n] = (xb, q0, q1)

    ncol = 2 if ress else 1
    fig, axs = plt.subplots(max(nfluid, len(ress)), ncol, figsize=(6*ncol, 3.5*max(nfluid, len(ress))),
                            squeeze=False)
    for i in range(1, nfluid+1):
        r = res[i]
        axp = axs[i-1, 0]
        axp.plot(r[0], r[1], "k-", label="initial (exact)")
        axp.plot(r[0], r[2], "ro", ms=3, label="t=%.3g" % info1.get("time", np.nan))
        if len(r) > 3:
            axp.plot(r[0], r[3], "b+", ms=6, label="1D run")
        axp.set_xlabel(ax)
        axp.set_ylabel(r"$\rho_{d,%d}$" % i)
        axp.legend(fontsize=8)
    for k, n in enumerate(ress):
        r = ress[n]
        axp = axs[k, 1]
        axp.plot(r[0], r[1], "k-", label="initial (exact)")
        axp.plot(r[0], r[2], "ro", ms=3, label="t=%.3g" % info1.get("time", np.nan))
        axp.set_xlabel(ax)
        axp.set_ylabel(n)
        axp.legend(fontsize=8)
    axs[0, 0].set_title("Dust advection, NDIM=%d, along %s" % (ndim, ax))
    fig.tight_layout()
    png = "advect_mf_%s.png" % tag
    fig.savefig(png, dpi=120)
    print("Wrote %s" % png)
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
