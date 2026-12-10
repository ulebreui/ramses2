#!/usr/bin/env python3
"""Check the Stepinski grain growth (mf_stepinski) in a uniform box against the exact solution.

Setup: tests/growth_mf/growth_mf.nml
    make NDIM=1 HYDRO=1 NFLUID=1 MFPSCAL=1 INIT=ADVECT_MF MPI=1
Uniform gas and dust under a uniform acceleration g (constant_gravity), no relative
velocity. With t_s = A s, A = sqrt(pi gamma/8) rho_gr/(rho_g c_s), t_L = c_s/g,
v_rel = v_turb sqrt(f_St t_s/t_L) and t_grow = s rho_gr/(3 rho_d v_rel):
    ds/dt = s/(3 t_grow) = K sqrt(s),  K = rho_d v_turb sqrt(f_St A/t_L)/rho_gr
    s(t) = (sqrt(s0) + K t/2)^2
The scheme is explicit first order in dt: the error is O(dt/t_grow).

Usage (from tests/growth_mf/):
    python3 ../../ramses2/utils/py/check_growth_mf.py output_0000* --nml growth_mf.nml [--tol 2e-2]
mf_graindens, mf_vturb and constant_gravity are read from the namelist, the units
from info.txt. Writes growth_mf.png.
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
    fields = ["density", "thermal_pressure", "fluid_density_1", "fluid_grain_size_1"]
    c = ramses_io.leaf_cells(out, fields=fields)
    return info, {n: np.asarray(c[n], dtype=np.float64) for n in fields}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--nml", required=True)
    p.add_argument("--tol", type=float, default=2e-2)
    a = p.parse_args()
    outs = sorted(a.outputs)

    rgr_cgs = nml_values(a.nml, "mf_graindens")[0]
    vturb_cgs = nml_values(a.nml, "mf_vturb")[0]
    gacc = np.sqrt(np.sum(np.array(nml_values(a.nml, "constant_gravity"))**2))
    gamma = nml_values(a.nml, "gamma")[0]

    info0, f0 = load(outs[0])
    ul, ud, ut = info0["unit_l"], info0["unit_d"], info0["unit_t"]
    rgr = rgr_cgs/ud
    vturb = vturb_cgs/(ul/ut)
    rhog = np.mean(f0["density"])
    cs = np.sqrt(gamma*np.mean(f0["thermal_pressure"])/rhog)
    rhod = np.mean(f0["fluid_density_1"])
    s0 = np.mean(f0["fluid_grain_size_1"])
    A = np.sqrt(np.pi*gamma/8.0)*rgr/(rhog*cs)
    tL = cs/gacc
    K = rhod*vturb*np.sqrt(F_STOKES*A/tL)/rgr
    t0 = info0["time"]
    print("rho_g = %.4g, c_s = %.4g, rho_d = %.4g, s0 = %.4g, t_L = %.4g, K = %.4g, t_grow(0) = %.4g"
          % (rhog, cs, rhod, s0, tL, K, np.sqrt(s0)/(3.0*K)))

    ok = True
    ts, sn, sa = [], [], []
    print("%-14s %10s %12s %12s %10s %10s" % ("output", "time", "s (num)", "s (exact)", "rel. err", "spread"))
    for out in outs:
        info, f = load(out)
        t = info["time"]-t0
        s = f["fluid_grain_size_1"]
        s_ex = (np.sqrt(s0)+0.5*K*t)**2
        err = abs(np.mean(s)-s_ex)/s_ex
        spread = np.ptp(s)/np.mean(s)
        ok &= (err <= a.tol) and (spread <= 1e-5)
        print("%-14s %10.4g %12.5e %12.5e %10.3e %10.3e"
              % (os.path.basename(out.rstrip("/")), t, np.mean(s), s_ex, err, spread))
        ts.append(t); sn.append(np.mean(s)); sa.append(s_ex)

    tt = np.linspace(0.0, max(ts), 200)
    plt.figure(figsize=(6, 3.5))
    plt.plot(tt, (np.sqrt(s0)+0.5*K*tt)**2, "k-", label="exact")
    plt.plot(ts, sn, "ro", label="RAMSES II")
    plt.xlabel("time (code units)")
    plt.ylabel("grain size (code units)")
    plt.title("Stepinski growth, uniform box")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("growth_mf.png", dpi=120)
    print("Wrote growth_mf.png")
    print("ALL PASSED (tol %.0e, spread 1e-5)" % a.tol if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
