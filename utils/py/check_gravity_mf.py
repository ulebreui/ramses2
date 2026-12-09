#!/usr/bin/env python3
"""Check that the dust fluids feel gravity (INIT=ADVECT_MF + constant_gravity, no drag).

Setup: tests/advect_mf/advect_mf_grav.nml
    make NDIM=1 HYDRO=1 NFLUID=1 INIT=ADVECT_MF MPI=1
Uniform gas at rest and dust with velocity v0, in a periodic box, under a uniform
acceleration g along x (constant_gravity). Without drag:
    v_gas(t) = g t,   v_d(t) = v0 + g t,
    rho_d(x,t) = rho_d(x - v0 t - g t^2/2, 0).

Usage (from tests/advect_mf/):
    python3 ../../ramses2/utils/py/check_gravity_mf.py OUT_INI OUT_END --g 0.5

Checks (single-precision outputs, tolerance 1e-5):
    - gas uniform with v_gas = g t
    - dust velocity uniform with v_d = v0 + g t
    - dust and gas masses conserved
Prints the L1 error of rho_d against the shifted initial profile (information)
and writes gravity_mf.png.
"""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ramses_io

TOL = 1e-5


def load(out):
    info = ramses_io.rd_info_txt(os.path.join(out, "info.txt"))
    fields = ["density", "velocity_x", "fluid_density_1", "fluid_v_x_1"]
    c = ramses_io.leaf_cells(out, fields=fields)
    dx = np.asarray(c.dx, dtype=np.float64)
    x = np.asarray(c.x, dtype=np.float64).reshape(-1, len(dx))[0]
    k = np.argsort(x)
    f = {n: np.asarray(c[n], dtype=np.float64)[k] for n in fields}
    return info, x[k], dx, f


def check(name, value, tol):
    ok = value <= tol
    print("  %-40s %10.3e  (tol %.0e)  %s" % (name, value, tol, "PASS" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out_ini")
    p.add_argument("out_end")
    p.add_argument("--g", type=float, required=True, help="constant_gravity(1) of the namelist")
    a = p.parse_args()

    info0, x0, dx0, f0 = load(a.out_ini)
    info1, x1, dx1, f1 = load(a.out_end)
    t0, t1 = info0["time"], info1["time"]
    t = t1-t0
    v0 = np.mean(f0["fluid_v_x_1"])
    vg0 = np.mean(f0["velocity_x"])
    print("t = %.4g -> %.4g, g = %g, v0(dust) = %g" % (t0, t1, a.g, v0))

    ok = True
    print("Gas")
    vg_exact = vg0+a.g*t
    ok &= check("max |v_gas - g t| / |g t|", np.max(np.abs(f1["velocity_x"]-vg_exact))/abs(a.g*t), TOL)
    ok &= check("max |rho - rho0| / rho0", np.ptp(f1["density"])/np.mean(f1["density"]), TOL)
    ok &= check("gas mass |M1-M0|/M0", abs(np.sum(f1["density"]*dx1)-np.sum(f0["density"]*dx0))
                / np.sum(f0["density"]*dx0), TOL)
    print("Dust")
    vd_exact = v0+a.g*t
    ok &= check("max |v_d - (v0 + g t)| / |g t|", np.max(np.abs(f1["fluid_v_x_1"]-vd_exact))/abs(a.g*t), TOL)
    md0, md1 = np.sum(f0["fluid_density_1"]*dx0), np.sum(f1["fluid_density_1"]*dx1)
    ok &= check("dust mass |M1-M0|/M0", abs(md1-md0)/md0, TOL)

    # Exact rho_d: initial profile shifted by v0 t + g t^2/2 (periodic box of length 1)
    shift = v0*t+0.5*a.g*t**2
    L = x0.max()+0.5*dx0.min()
    rd_exact = np.interp((x1-shift) % L, x0, f0["fluid_density_1"], period=L)
    pert = np.mean(np.abs(f0["fluid_density_1"]-np.mean(f0["fluid_density_1"])))
    l1 = np.mean(np.abs(f1["fluid_density_1"]-rd_exact))/pert
    print("  %-40s %10.3e  (numerical diffusion, info)" % ("L1(rho_d - shifted ini)/L1(pert)", l1))

    plt.figure(figsize=(6, 3.5))
    plt.plot(x1, rd_exact, "k-", label="exact (shift %.3g)" % shift)
    plt.plot(x1, f1["fluid_density_1"], "ro", ms=3, label="t=%.3g" % t1)
    plt.xlabel("x")
    plt.ylabel(r"$\rho_{d,1}$")
    plt.title("Dust under constant gravity g=%g" % a.g)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("gravity_mf.png", dpi=120)
    print("Wrote gravity_mf.png")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
