#!/usr/bin/env python3
"""Check the dust settling test (INIT=SETTLING_MF, NFLUID=1, implicit Epstein drag).

Setup: tests/settling_mf/settling_mf.nml
    make NDIM=1 GRAV=1 HYDRO=1 NFLUID=1 INIT=SETTLING_MF MPI=1
1D vertical column of a disc at distance R from a point mass GM (gravity_type=3):
    g(z) = -GM z/(R^2+z^2)^(3/2),  z = x - z0
Isothermal gas (c_s^2 = eos_T2/scale_T2) in hydrostatic equilibrium,
    rho_g = rho0 exp(GM/c_s^2 (1/sqrt(R^2+z^2) - 1/R)).
Once the drag has relaxed (after a few t_s), the dust drifts at its terminal velocity
    v_d - v_g = t_s g(z),  t_s = sqrt(pi gamma/8) rho_gr s/(rho_g c_s,ad),  c_s,ad = sqrt(gamma) c_s,
valid where the motion is overdamped (St = t_s Omega << 1) and where dust is present:
checked where St < --stmax and rho_d/rho_g > 0.1 mf_dust2gas (inside the settling dust layer).

Usage (from tests/settling_mf/):
    python3 ../../ramses2/utils/py/check_settling_mf.py OUT_INI OUT_END --nml settling_mf.nml
The parameters (gravity_params, eos_T2, gamma, rho0_dustywave, mf_grainsize, mf_graindens)
are read from the namelist, the units from info.txt.

Checks:
    - dust and gas masses conserved (periodic box), tol 1e-5
    - terminal velocity where St < stmax: max |(v_d-v_g) - t_s g| / max|t_s g| < --tol (default 1e-2)
Dust density (terminal-velocity regime, characteristics): along dz/dt = v(z) = t_s(z) g(z),
    rho_d(z,t)/rho_g(z) = eps * g(z0)/g(z),  z0 = initial position of the dust now at z,
checked where St(z0) < --stmax (the dust came from the overdamped region), tol --tol_rhod.
Information: gas density against the initial hydrostatic profile (changes by ~mf_dust2gas
through the back-reaction), max |v_g|/c_s. Writes settling_mf.png.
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

MH = 1.6605390e-24   # cooling/constants.f90
KB = 1.3806490e-16


def nml_values(path, key):
    """Values of 'key=...' in a namelist (first occurrence), as floats."""
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*%s\s*=\s*(.+)" % key, line, re.IGNORECASE)
            if m:
                return [float(v.replace("d", "e").replace("D", "e"))
                        for v in re.split(r"[,\s]+", m.group(1).strip()) if v]
    return None


def nml_value(path, key, default=None):
    v = nml_values(path, key)
    if v is None:
        if default is None:
            sys.exit("%s not found in %s" % (key, path))
        return default
    return v[0]


def load(out):
    info = ramses_io.rd_info_txt(os.path.join(out, "info.txt"))
    fields = ["density", "velocity_x", "fluid_density_1", "fluid_v_x_1"]
    c = ramses_io.leaf_cells(out, fields=fields)
    dx = np.asarray(c.dx, dtype=np.float64)
    x = np.asarray(c.x, dtype=np.float64).reshape(-1, len(dx))[0]
    k = np.argsort(x)
    f = {n: np.asarray(c[n], dtype=np.float64)[k] for n in fields}
    return info, x[k], dx[k], f


def check(name, value, tol):
    ok = value <= tol
    print("  %-48s %10.3e  (tol %.0e)  %s" % (name, value, tol, "PASS" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out_ini")
    p.add_argument("out_end")
    p.add_argument("--nml", required=True)
    p.add_argument("--stmax", type=float, default=0.1, help="check the terminal velocity where St < stmax")
    p.add_argument("--tol", type=float, default=1e-2)
    p.add_argument("--tol_rhod", type=float, default=2e-2)
    a = p.parse_args()

    gp = nml_values(a.nml, "gravity_params")
    GM, R, z0 = gp[0], gp[1], gp[2]
    eos_T2 = nml_value(a.nml, "eos_T2")
    gamma = nml_value(a.nml, "gamma")
    rho0 = nml_value(a.nml, "rho0_dustywave")
    s_cm = nml_value(a.nml, "mf_grainsize")
    rgr_cgs = nml_value(a.nml, "mf_graindens")
    eps0 = nml_value(a.nml, "mf_dust2gas")

    info0, x0, dx0, f0 = load(a.out_ini)
    info1, x1, dx1, f1 = load(a.out_end)
    try:
        ul, ud, ut = info1["unit_l"], info1["unit_d"], info1["unit_t"]
    except KeyError:
        sys.exit("unit_l/unit_d/unit_t not found in info.txt")
    cs2 = eos_T2/(MH/KB*(ul/ut)**2)
    cs = np.sqrt(cs2)
    omega = np.sqrt(GM/R**3)
    print("t = %.4g -> %.4g (%.3g orbits), c_s = %.4g, H/R = %.4g, Omega = %.4g"
          % (info0["time"], info1["time"], info1["time"]*omega/(2*np.pi), cs, cs/omega/R, omega))

    z = x1-z0
    g = -GM*z/(R**2+z**2)**1.5
    rhog = f1["density"]
    rhog_ana = rho0*np.exp(GM/cs2*(1.0/np.sqrt(R**2+z**2)-1.0/R))
    ts = np.sqrt(np.pi*gamma/8.0)*(rgr_cgs/ud)*(s_cm/ul)/(rhog*np.sqrt(gamma)*cs)
    st = ts*omega
    dv = f1["fluid_v_x_1"]-f1["velocity_x"]
    dv_ana = ts*g
    sel = (st < a.stmax) & (f1["fluid_density_1"]/rhog > 0.1*eps0)
    if not np.any(sel):
        sys.exit("No cell with St < %g" % a.stmax)
    print("St at midplane = %.3e; terminal velocity checked for |z| < %.3g (%d cells)"
          % (st[np.argmin(np.abs(z))], np.max(np.abs(z[sel])), np.sum(sel)))

    ok = True
    print("Masses")
    for n in ["density", "fluid_density_1"]:
        m0, m1 = np.sum(f0[n]*dx0), np.sum(f1[n]*dx1)
        ok &= check("%s: |M1-M0|/M0" % n, abs(m1-m0)/m0, 1e-5)
    print("Terminal velocity of the dust")
    err = np.max(np.abs(dv[sel]-dv_ana[sel]))/np.max(np.abs(dv_ana[sel]))
    ok &= check("max|(v_d-v_g) - t_s g| / max|t_s g|", err, a.tol)
    print("Gas (information)")
    print("  %-48s %10.3e" % ("max |rho_g - rho_hydrostatic|/rho_hydrostatic (St<stmax)",
                               np.max(np.abs(rhog[sel]-rhog_ana[sel])/rhog_ana[sel])))
    print("  %-48s %10.3e" % ("max |v_g| / c_s", np.max(np.abs(f1["velocity_x"]))/cs))
    print("Dust positivity (information)")
    print("  %-48s %10.3e" % ("min rho_d", np.min(f1["fluid_density_1"])))

    # Analytical dust density: characteristics of dz/dt = v(z) = t_s(z) g(z) on the initial
    # hydrostatic gas. For z>0, w = -1/v > 0 and the time to fall from z0 to z is T(z0)-T(z),
    # T(z) = int w dz (log singularity at z=0, so a log grid from 1e-8).
    t1 = info1["time"]-info0["time"]
    zz = np.geomspace(1e-8, np.max(np.abs(z)), 200000)
    gz = -GM*zz/(R**2+zz**2)**1.5
    rz = rho0*np.exp(GM/cs2*(1.0/np.sqrt(R**2+zz**2)-1.0/R))
    tsz = np.sqrt(np.pi*gamma/8.0)*(rgr_cgs/ud)*(s_cm/ul)/(rz*np.sqrt(gamma)*cs)
    w = -1.0/(tsz*gz)
    T = np.concatenate([[0.0], np.cumsum(0.5*(w[1:]+w[:-1])*np.diff(zz))])
    az = np.abs(z)
    Tz = np.interp(az, zz, T)
    zini = np.interp(Tz+t1, T, zz, right=np.nan)   # nan: came from above the column
    g0 = -GM*zini/(R**2+zini**2)**1.5
    gabs = -GM*az/(R**2+az**2)**1.5
    ratio_ana = eps0*g0/np.where(gabs != 0.0, gabs, np.nan)
    st0 = np.interp(zini, zz, tsz)*omega
    selr = np.isfinite(ratio_ana) & (st0 < a.stmax) & (az > 0.0)
    print("Dust density (characteristics)")
    if np.any(selr):
        ratio = f1["fluid_density_1"]/rhog
        errr = np.max(np.abs(ratio[selr]-ratio_ana[selr]))/eps0
        print("  checked for |z| < %.3g (%d cells)" % (np.max(az[selr]), np.sum(selr)))
        ok &= check("max|rho_d/rho_g - eps g(z0)/g(z)| / eps", errr, a.tol_rhod)
    else:
        print("  no cell with St(z0) < %g" % a.stmax)

    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].semilogy(z, rhog_ana, "k-", label="hydrostatic (initial)")
    ax[0].semilogy(z, rhog, "ro", ms=2, label="gas")
    ax[0].semilogy(z, f1["fluid_density_1"], "bo", ms=2, label="dust")
    ax[0].set_xlabel("z"); ax[0].set_ylabel(r"$\rho$"); ax[0].legend(fontsize=8)
    ax[1].plot(z[sel], dv_ana[sel], "k-", label=r"$t_s g$")
    ax[1].plot(z, dv, "ro", ms=2, label=r"$v_d-v_g$")
    ax[1].set_xlim(z[sel].min()*1.5, z[sel].max()*1.5)
    lim = 1.5*np.max(np.abs(dv_ana[sel]))
    ax[1].set_ylim(-lim, lim)
    ax[1].set_xlabel("z"); ax[1].set_ylabel("drift velocity"); ax[1].legend(fontsize=8)
    ax[2].plot(z, f1["fluid_density_1"]/rhog, "b-", label="t=%.3g" % info1["time"])
    ax[2].plot(x0-gp[2], f0["fluid_density_1"]/f0["density"], "k--", label="initial")
    ax[2].plot(z[selr], ratio_ana[selr], "r-", lw=1, label="characteristics")
    ax[2].set_xlabel("z"); ax[2].set_ylabel(r"$\rho_d/\rho_g$"); ax[2].legend(fontsize=8)
    fig.suptitle("Dust settling, s = %g cm, St(midplane) = %.2e" % (s_cm, st[np.argmin(np.abs(z))]))
    fig.tight_layout()
    fig.savefig("settling_mf.png", dpi=120)
    print("Wrote settling_mf.png")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
