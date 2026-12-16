#!/usr/bin/env python3
"""Check the Stepinski growth with the local velocity dispersion (mf_vturb_model=1,
mf_tL_model=1) on a stationary 1D transverse shear, cell by cell.

Setup: tests/growth_mf/sigma_mf.nml
    make NDIM=1 HYDRO=1 NFLUID=1 MFPSCAL=1 INIT=ADVECT_MF MPI=1
Gas and dust at rest along x, uniform density, transverse velocity
v_y = vshear_dustywave*sin(2 pi k x/L) for both: stationary, no drag.
In each cell, sigma is the mass-weighted dispersion over the cell and its 2 neighbours
(periodic), sigma^2 = sum rho v^2/sum rho - |vbar|^2, computed here from the output
exactly as in the code. With t_L = dx/sigma and t_s = A s, A = sqrt(pi gamma/8) rho_gr/(rho_g c_s):
    ds/dt = rho_d v_rel/rho_gr = K sqrt(s),  K = (rho_d/rho_gr) sigma^(3/2) sqrt(f_St A/dx)
    s(t) = (sqrt(s0) + K t/2)^2
The scheme is explicit first order in dt.

Usage (from tests/growth_mf/):
    python3 ../../ramses2/utils/py/check_sigma_mf.py output_0000* --nml sigma_mf.nml [--tol 2e-2]
Writes sigma_mf.png.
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
import ramses_io

F_STOKES = 1.9692307692307693


def nml_values(path, key):
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*%s\s*=\s*(.+)" % key, line, re.IGNORECASE)
            if m:
                return [float(v.replace("d", "e").replace("D", "e"))
                        for v in re.split(r"[,\s]+", m.group(1).strip()) if v]
    sys.exit("%s not found in %s" % (key, path))


def load(out):
    info = ramses_io.rd_info_txt(os.path.join(out, "info.txt"))
    fields = ["density", "velocity_x", "velocity_y", "velocity_z", "thermal_pressure",
              "fluid_density_1", "fluid_grain_size_1"]
    c = ramses_io.leaf_cells(out, fields=fields)
    dx = np.asarray(c.dx, dtype=np.float64)
    x = np.asarray(c.x, dtype=np.float64).reshape(-1, len(dx))[0]
    k = np.argsort(x)
    return info, x[k], dx[k], {n: np.asarray(c[n], dtype=np.float64)[k] for n in fields}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--nml", required=True)
    p.add_argument("--tol", type=float, default=2e-2)
    a = p.parse_args()
    outs = sorted(a.outputs)

    rgr_cgs = nml_values(a.nml, "mf_graindens")[0]
    gamma = nml_values(a.nml, "gamma")[0]

    info0, x, dx, f0 = load(outs[0])
    if np.ptp(dx) > 0:
        sys.exit("Uniform grid expected")
    dx = dx[0]
    ul, ud, ut = info0["unit_l"], info0["unit_d"], info0["unit_t"]
    rgr = rgr_cgs/ud

    # Local mass-weighted dispersion over the cell and its 2 periodic neighbours
    rho = f0["density"]
    v = np.array([f0["velocity_x"], f0["velocity_y"], f0["velocity_z"]])
    msum = rho+np.roll(rho, 1)+np.roll(rho, -1)
    psum = np.array([rho*vi+np.roll(rho*vi, 1)+np.roll(rho*vi, -1) for vi in v])
    e2 = rho*np.sum(v**2, axis=0)
    e2sum = e2+np.roll(e2, 1)+np.roll(e2, -1)
    sigma = np.sqrt(np.maximum(e2sum/msum-np.sum(psum**2, axis=0)/msum**2, 0.0))

    cs = np.sqrt(gamma*f0["thermal_pressure"]/rho)
    A = np.sqrt(np.pi*gamma/8.0)*rgr/(rho*cs)
    K = f0["fluid_density_1"]/rgr*sigma**1.5*np.sqrt(F_STOKES*A/dx)
    s0 = f0["fluid_grain_size_1"]
    t0 = info0["time"]
    print("dx = %.4g, sigma in [%.3e, %.3e], max t_grow(0) = %.3g"
          % (dx, sigma.min(), sigma.max(), np.min(np.sqrt(s0)/(3.0*np.maximum(K, 1e-300)))))

    ok = True
    print("%-14s %10s %12s %12s" % ("output", "time", "max rel err", "mean s/s0"))
    for out in outs:
        info, _, _, f = load(out)
        t = info["time"]-t0
        s = f["fluid_grain_size_1"]
        s_ex = (np.sqrt(s0)+0.5*K*t)**2
        err = np.max(np.abs(s-s_ex)/s_ex)
        ok &= err <= a.tol
        print("%-14s %10.4g %12.3e %12.4f" % (os.path.basename(out.rstrip("/")), t, err, np.mean(s/s0)))
    s_last, s_ex_last = s, s_ex

    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    ax[0].plot(x, sigma, "k-")
    ax[0].set_xlabel("x"); ax[0].set_ylabel(r"$\sigma$ (code units)")
    ax[0].set_title("Local dispersion (cell + 2 neighbours)")
    ax[1].plot(x, s_ex_last/s0, "k-", label="exact")
    ax[1].plot(x, s_last/s0, "ro", ms=3, label="t=%.3g" % t)
    ax[1].set_xlabel("x"); ax[1].set_ylabel(r"$s/s_0$"); ax[1].legend(fontsize=8)
    ax[1].set_title("Grain size")
    fig.tight_layout()
    fig.savefig("sigma_mf.png", dpi=120)
    print("Wrote sigma_mf.png")
    print("ALL PASSED (tol %.0e)" % a.tol if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
