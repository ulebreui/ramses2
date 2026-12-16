#!/usr/bin/env python3
"""Dusty wave test (INIT=DUSTYWAVE_MF, NFLUID=1, implicit drag with constant Kdrag_dustywave).

Setup: tests/dustywave_mf/dustywave_mf.nml
    make NDIM=1 HYDRO=1 NFLUID=1 INIT=DUSTYWAVE_MF MPI=1   (1D: run on 2 cores to get files)
Compares the gas and dust density and velocity perturbations with the linear solution
(RAMSES_ISM test suite, dustywave-singletimestep): exponential of the 4x4 linear system for
(delta rho_g, delta rho_d, v_g, v_d) with drag force K (v_d - v_g) per unit volume.

Usage (from tests/dustywave_mf/):
    python3 ../../scripts/plot_dustywave_mf.py OUT dustywave_mf.nml [--ini OUT_INI] [--dir N]
Reads Kdrag_dustywave, mf_dust2gas, k/v0/cs0/rho0/drho_dustywave and gamma from the namelist.
Prints the relative L1 error of each perturbation and, with --ini (initial output),
checks that the total momentum (gas + dust) is conserved. Writes dustywave_mf.png.
"""
import argparse
import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_advect_mf import load, profile  # same reader and slab averages

TOL_MOM = 1e-5   # single-precision outputs


def read_nml(path):
    """key -> float for the scalar parameters used here (first value of arrays)."""
    txt = open(path).read()
    keys = ["Kdrag_dustywave", "mf_dust2gas", "k_dustywave", "v0_dustywave", "cs0_dustywave",
            "rho0_dustywave", "drho_dustywave", "gamma", "dir_dustywave"]
    p = {"mf_dust2gas": 0.01, "k_dustywave": 1.0, "v0_dustywave": 1e-2, "cs0_dustywave": 1.0,
         "rho0_dustywave": 1.0, "drho_dustywave": 1e-2, "gamma": 1.4, "dir_dustywave": 1,
         "Kdrag_dustywave": 0.0}
    for k in keys:
        m = re.search(r"^\s*%s\s*=\s*([^!\n,]+)" % k, txt, re.M | re.I)
        if m:
            p[k] = float(m.group(1).strip().split("*")[-1].lower().replace("d", "e"))
    return p


def linear(t, x, K, cs, rg0, rd0, drg, drd, vg, vd, k, L):
    """Linear dusty wave: imaginary part of exp(M t) (delta) exp(i kk x)."""
    kk = 2*np.pi*k/L
    M = np.array([[0, 0, -1j*kk*rg0, 0],
                  [0, 0, 0, -1j*kk*rd0],
                  [-1j*kk*cs**2/rg0, 0, -K/rg0, K/rg0],
                  [0, 0, K/rd0, -K/rd0]], dtype=complex)
    w, V = np.linalg.eig(M)
    a = V @ np.diag(np.exp(w*t)) @ np.linalg.inv(V) @ np.array([drg, drd, vg, vd], dtype=complex)
    ph = np.exp(1j*kk*x)
    return [np.imag(a[i]*ph) for i in range(4)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("nml")
    ap.add_argument("--ini", default=None, help="initial output, for the momentum check")
    ap.add_argument("--dir", type=int, default=0, help="wave direction 1/2/3 (default: namelist)")
    a = ap.parse_args()

    p = read_nml(a.nml)
    d = a.dir if a.dir > 0 else int(p["dir_dustywave"])
    ax = "xyz"[d-1]
    info, x, dx, f, nfluid, _ = load(a.out)
    ndim = x.shape[0]
    t = info.get("time", np.nan)
    ncell = int(round((x[d-1].max()+0.5*dx.min())/dx.min()))
    L = x[d-1].max()+0.5*dx.min()

    rg0 = p["rho0_dustywave"]
    rd0 = p["mf_dust2gas"]*rg0
    cs = p["cs0_dustywave"]*np.sqrt(p["gamma"])     # adiabatic sound speed, P = rho cs0^2
    K = p["Kdrag_dustywave"]
    print("NDIM=%d, wave along %s, %d cells, t=%.4g, K=%g, rho_d0/rho_g0=%g, cs=%g"
          % (ndim, ax, ncell, t, K, rd0/rg0, cs))

    xb, rg, _ = profile(x[d-1], f["density"], ncell)
    _, rd, _ = profile(x[d-1], f["fluid_density_1"], ncell)
    _, vg, _ = profile(x[d-1], f["velocity_"+ax], ncell)
    _, vd, _ = profile(x[d-1], f["fluid_v_%s_1" % ax], ncell)
    num = [rg-rg0, rd-rd0, vg, vd]
    xs = np.linspace(0.0, L, 400)
    pars = (K, cs, rg0, rd0, rg0*p["drho_dustywave"], rd0*p["drho_dustywave"],
            p["v0_dustywave"], p["v0_dustywave"], p["k_dustywave"], L)
    ana_b = linear(t, xb, *pars)
    ana_s = linear(t, xs, *pars)

    names = [r"$\delta\rho_g$", r"$\delta\rho_d$", r"$v_g$", r"$v_d$"]
    print("Relative L1 error of the perturbations (vs linear solution):")
    for n, nu, an in zip(["drho_g", "drho_d", "v_g", "v_d"], num, ana_b):
        print("  %-7s %10.3e   (amplitude: numerical %.4e, linear %.4e)"
              % (n, np.mean(np.abs(nu-an))/np.max(np.abs(an)), np.max(np.abs(nu)), np.max(np.abs(an))))

    def momentum(ff, dxx):
        return np.sum((ff["density"]*ff["velocity_"+ax]+ff["fluid_density_1"]*ff["fluid_v_%s_1" % ax])*dxx**ndim)
    ok = True
    if a.ini:
        _, _, dx0, f0, _, _ = load(a.ini)
        err = abs(momentum(f, dx)-momentum(f0, dx0))/(rg0*p["v0_dustywave"]*L**ndim)
        ok = err <= TOL_MOM
        print("Total momentum along %s: |P-P0|/(rho_g0 v0 V) = %10.3e  (tol %.0e)  %s"
              % (ax, err, TOL_MOM, "PASS" if ok else "FAIL"))

    fig, axs = plt.subplots(2, 2, figsize=(10, 7))
    for i, axp in enumerate(axs.ravel()):
        axp.plot(xs, ana_s[i], "k-", label="linear")
        axp.plot(xb, num[i], "ro", ms=2.5, label="RAMSES II")
        axp.set_xlabel(ax)
        axp.set_ylabel(names[i])
    axs[0, 0].legend(fontsize=8)
    fig.suptitle("Dusty wave, t=%.3g, K=%g" % (t, K))
    fig.tight_layout()
    fig.savefig("dustywave_mf.png", dpi=120)
    print("Wrote dustywave_mf.png")
    sys.exit(0 if ok else 1)