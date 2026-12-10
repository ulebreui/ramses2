#!/usr/bin/env python3
"""Check the RAMSES II COALA driver (mf_dust_growth) against a 0D integration of the
COALA library, on a uniform box with Brownian motion only.

Setup: tests/coala_mf/coala_brown_mf.nml
    make NDIM=1 HYDRO=1 NFLUID=40 INIT=ADVECT_MF MPI=1 COALA=1
    (then build the 0D reference: cd ramses2/utils/coala_0d && make)
Uniform gas and dust at rest, MRN bins, mf_brow_grow only, no drag, no gravity:
every cell evolves like a single 0D system. This script recomputes, independently of
the driver and from the namelist:
    - the MRN bin edges, representative sizes (geometric means) and initial densities,
    - the COALA mass grid (code units), bin centres and K0 = pi (4/3 pi rho_gr,1)^(-2/3),
    - the Brownian velocities dv_ij = c_s sqrt(8/(pi gamma)) sqrt(mu m_H (m_i+m_j)/(m_i m_j)),
      floored at smallc,
then runs utils/coala_0d/coala_0d with the time steps of the run (from the log,
rescaled to the output times), and compares with RAMSES II.

Usage (from tests/coala_mf/):
    python3 ../../ramses2/utils/py/check_coala_mf.py output_000* --nml coala_brown_mf.nml --log run.log
Checks:
    - initial dust densities = MRN split (tol 1e-5)
    - dust uniform in space (tol 1e-5)
    - total dust mass conserved (tol 1e-5)
    - RAMSES II = 0D reference, bins holding > 1e-6 of the dust mass (tol --tol, 1e-4)
Writes coala_mf.png.
"""
import argparse
import os
import re
import subprocess
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ramses_io

MH = 1.6605390e-24   # cooling/constants.f90


def nml_values(path, key, default=None):
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*%s\s*=\s*(.+)" % key, line, re.IGNORECASE)
            if m:
                return [float(v.replace("d", "e").replace("D", "e"))
                        for v in re.split(r"[,\s]+", m.group(1).strip()) if v]
    if default is None:
        sys.exit("%s not found in %s" % (key, path))
    return default


def load(out, nfluid):
    info = ramses_io.rd_info_txt(os.path.join(out, "info.txt"))
    fields = ["density", "thermal_pressure"]+["fluid_density_%d" % i for i in range(1, nfluid+1)]
    c = ramses_io.leaf_cells(out, fields=fields)
    return info, {n: np.asarray(c[n], dtype=np.float64) for n in fields}


def log_steps(path):
    """(t, dt) of every 'Fine step' line of the log."""
    t, dt = [], []
    with open(path) as f:
        for line in f:
            m = re.search(r"Fine step=\s*\d+\s+t=\s*(\S+)\s+dt=\s*(\S+)", line)
            if m:
                t.append(float(m.group(1)))
                dt.append(float(m.group(2)))
    return np.array(t), np.array(dt)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--nml", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--tol", type=float, default=1e-4)
    p.add_argument("--exe", default=os.path.join(HERE, "..", "coala_0d", "coala_0d"))
    a = p.parse_args()
    outs = sorted(a.outputs)

    # Namelist
    smin = nml_values(a.nml, "mf_size_min")[0]
    smax = nml_values(a.nml, "mf_size_max")[0]
    qmrn = nml_values(a.nml, "mf_mrn_index", [3.5])[0]
    eps = nml_values(a.nml, "mf_dust2gas")[0]
    rgr_list = nml_values(a.nml, "mf_graindens", [1.0])
    gamma = nml_values(a.nml, "gamma")[0]
    mu = nml_values(a.nml, "mu_gas", [2.31])[0]
    smallc = nml_values(a.nml, "smallc", [1e-10])[0]

    info0 = ramses_io.rd_info_txt(os.path.join(outs[0], "info.txt"))
    names = ramses_io.rd_var_names(os.path.join(outs[0], "hydro_header.txt"))
    N = sum(1 for n in names if n.startswith("fluid_density_"))
    ul, ud, ut = info0["unit_l"], info0["unit_d"], info0["unit_t"]
    um = ud*ul**3
    rgr = np.array(rgr_list+[rgr_list[-1]]*(N-len(rgr_list)))[:N]/ud
    if len(rgr_list) < N:
        print("Note: mf_graindens has %d value(s); the last one is used for the other bins" % len(rgr_list))

    # MRN bins (read_params) and COALA grid (init_coala_tables), recomputed here
    edges = 10.0**(np.log10(smax/smin)*np.arange(N+1)/N+np.log10(smin))     # cm
    s_rep = np.sqrt(edges[:-1]*edges[1:])                                     # cm
    w = edges[1:]**(4.0-qmrn)-edges[:-1]**(4.0-qmrn)
    eps_bin = eps*w/w.sum()
    massgrid = np.empty(N+1)
    massgrid[:N] = 4.0/3.0*np.pi*rgr*(edges[:-1]/ul)**3
    massgrid[N] = 4.0/3.0*np.pi*rgr[-1]*(edges[N]/ul)**3
    massbins = 0.5*(massgrid[1:]+massgrid[:-1])
    K0 = np.pi*(4.0/3.0*np.pi*rgr[0])**(-2.0/3.0)
    mgr = 4.0/3.0*np.pi*rgr*(s_rep/ul)**3

    # Initial state
    _, f0 = load(outs[0], N)
    rhog = np.mean(f0["density"])
    cs = np.sqrt(gamma*np.mean(f0["thermal_pressure"])/rhog)
    rd0 = np.array([np.mean(f0["fluid_density_%d" % i]) for i in range(1, N+1)])
    ok = True
    err = np.max(np.abs(rd0-eps_bin*rhog)/(eps_bin*rhog))
    print("Initial dust densities vs MRN split: max rel. err %.3e %s" % (err, "PASS" if err < 1e-5 else "FAIL"))
    ok &= err < 1e-5

    # Brownian relative velocities (code units)
    dv = cs*np.sqrt(8.0/(np.pi*gamma))*np.sqrt(mu*MH/um*(mgr[:, None]+mgr[None, :])/(mgr[:, None]*mgr[None, :]))
    dv = np.maximum(dv, smallc)
    eps_rhodust = rhog*1e-11

    # Time steps from the log, rescaled to the output times
    tlog, dtlog = log_steps(a.log)
    tout = np.array([ramses_io.rd_info_txt(os.path.join(o, "info.txt"))["time"] for o in outs])
    steps, flags = [], []
    tprev = tout[0]
    for to in tout[1:]:
        sel = (tlog > tprev*(1+1e-12)+1e-300) & (tlog <= to*(1+1e-6))
        d = dtlog[sel]
        if d.size == 0:
            sys.exit("No time step found in the log between t=%g and %g" % (tprev, to))
        d = d*(to-tprev)/d.sum()
        steps += list(d)
        flags += [0]*(d.size-1)+[1]
        tprev = to
    print("%d bins, c_s = %.4g, %d time steps from the log" % (N, cs, len(steps)))

    # 0D reference
    with open("coala_0d_input.txt", "w") as f:
        f.write("%d %d %d\n" % (N, 5, 3))
        f.write("%.16e %.16e\n" % (K0, eps_rhodust))
        f.write(" ".join("%.16e" % v for v in massgrid)+"\n")
        f.write(" ".join("%.16e" % v for v in massbins)+"\n")
        f.write(" ".join("%.16e" % v for v in rd0)+"\n")
        for i in range(N):
            f.write(" ".join("%.16e" % v for v in dv[i])+"\n")
        f.write("%d\n" % len(steps))
        for d, fl in zip(steps, flags):
            f.write("%.16e %d\n" % (d, fl))
    if not os.path.isfile(a.exe):
        sys.exit("0D reference not found: %s (cd ramses2/utils/coala_0d && make)" % a.exe)
    subprocess.run([os.path.abspath(a.exe)], check=True)
    ref = np.atleast_2d(np.loadtxt("coala_0d_output.txt"))

    # Comparison
    print("%-14s %10s %12s %12s %12s %12s" % ("output", "time", "max err", "spread", "mass err", "frac moved"))
    res = [rd0]
    for k, o in enumerate(outs[1:]):
        _, f = load(o, N)
        rd = np.array([np.mean(f["fluid_density_%d" % i]) for i in range(1, N+1)])
        spread = max(np.ptp(f["fluid_density_%d" % i])/max(np.mean(f["fluid_density_%d" % i]), 1e-300)
                     for i in range(1, N+1))
        big = ref[k] > 1e-6*ref[k].sum()
        e = np.max(np.abs(rd[big]-ref[k][big])/ref[k][big])
        merr = abs(rd.sum()-rd0.sum())/rd0.sum()
        moved = 0.5*np.abs(rd-rd0).sum()/rd0.sum()
        good = (e <= a.tol) and (spread <= 1e-5) and (merr <= 1e-5)
        ok &= good
        print("%-14s %10.4g %12.3e %12.3e %12.3e %12.3e %s" % (os.path.basename(o.rstrip("/")), tout[k+1],
              e, spread, merr, moved, "PASS" if good else "FAIL"))
        res.append(rd)

    plt.figure(figsize=(7, 4))
    plt.loglog(s_rep, rd0/np.log(edges[1:]/edges[:-1]), "k--", label="initial (MRN)")
    for k, rd in enumerate(res[1:]):
        l, = plt.loglog(s_rep, rd/np.log(edges[1:]/edges[:-1]), "o", ms=3, label="RAMSES II t=%.3g" % tout[k+1])
        plt.loglog(s_rep, ref[k]/np.log(edges[1:]/edges[:-1]), "-", color=l.get_color(), lw=1)
    plt.xlabel("grain size [cm]")
    plt.ylabel(r"$d\rho_d/d\ln s$ (code units)")
    plt.title("COALA, Brownian motion (points: RAMSES II, lines: 0D)")
    plt.legend(fontsize=7)
    plt.tight_layout()
    plt.savefig("coala_mf.png", dpi=120)
    print("Wrote coala_mf.png")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
