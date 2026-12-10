#!/usr/bin/env python3
"""Check the RAMSES II hybrid growth driver (mf_hybrid_growth) against a 0D
integration with the Python reference solver (chimera_new.py), on a uniform box.

Setup: tests/growth_mf/growth_hyb.nml
    make NDIM=1 HYDRO=1 NFLUID=1 MFPSCAL=1 SMALLDUST=10 INIT=ADVECT_MF MPI=1
Uniform gas and dust at rest under a uniform acceleration g (constant_gravity):
every cell evolves like a single 0D system and there is no relative drift.
This script recomputes from the namelist, independently of the driver:
    - the S bins (edges, geometric centres) and, with mf_mrn_hybrid, the initial
      S densities (MRN up to mf_size_cut) and L (floor 1e-10, s_L = 1.001 mf_size_max),
    - at each hydro step, with the current s_L: the stopping times, the relative
      velocities (Ormel & Cuzzi with t_L = c_s/|g| or dx/v_turb, Brownian; the
      switches mf_turb_grow, mf_brow_grow; floor smallc) and the fragmentation
      velocities (sqrt(mu)(1+1/mu)/2 scaling, none below mf_size_nofrag),
then integrates chimera_new.solve_coagulation over the time steps of the run (from
the log, rescaled to the output times), in code units, and compares with RAMSES II.

Usage (from tests/growth_mf/):
    python3 ../../ramses2/utils/py/check_hybrid_mf.py output_000* --nml growth_hyb.nml \
            --log growth_hyb.log --chimera <path>/chimera_new.py
Checks (single-precision outputs):
    - dust uniform in space (tol 1e-5)
    - S + L mass conserved (tol 1e-5)
    - RAMSES II = 0D: S bins, max |dS|/(S+L) and L, s_L relative errors
      (tol --tol, 1e-5 without fragmentation; --tol_frag, 1e-3, with mf_hybrid_frag),
      or below 3x the sensitivity of the explicit scheme to the step sequence: a second
      0D run with the steps perturbed by --perturb (1e-4, the log gives dt with 4 digits)
Writes hybrid_mf.png.
"""
import argparse
import importlib.util
import os
import re
import sys
import types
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


def nml_bool(path, key, default=False):
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*%s\s*=\s*\.?([tTfF])" % key, line, re.IGNORECASE)
            if m:
                return m.group(1).lower() == "t"
    return default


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


def load_chimera(path):
    try:
        import numba  # noqa: F401
    except ImportError:
        stub = types.ModuleType("numba")
        stub.jit = lambda *a, **k: (a[0] if a and callable(a[0]) else (lambda f: f))
        sys.modules["numba"] = stub
        print("Note: numba not found, pure Python (slow with fragmentation)")
    spec = importlib.util.spec_from_file_location("chimera_new", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load(out, ns):
    fields = ["density", "thermal_pressure", "fluid_density_1", "fluid_grain_size_1"] \
        + ["small_dust2gas_%d" % i for i in range(1, ns+1)]
    c = ramses_io.leaf_cells(out, fields=fields)
    return {n: np.asarray(c[n], dtype=np.float64) for n in fields}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--nml", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--chimera", required=True, help="path to chimera_new.py")
    p.add_argument("--tol", type=float, default=1e-5)
    p.add_argument("--tol_frag", type=float, default=1e-3)
    p.add_argument("--perturb", type=float, default=1e-4,
                   help="relative perturbation of the time steps for a second 0D run (the log has 4 digits)")
    p.add_argument("--debug", type=int, default=0,
                   help="print the inputs of the solver for the first DEBUG steps (compare with HYBDBG in the log)")
    a = p.parse_args()
    outs = sorted(a.outputs)
    chim = load_chimera(a.chimera)

    # Namelist (defaults of read_params)
    smin = nml_values(a.nml, "mf_size_min", [5e-7])[0]
    smax = nml_values(a.nml, "mf_size_max", [2.5e-5])[0]
    qmrn = nml_values(a.nml, "mf_mrn_index", [3.5])[0]
    rgr_cgs = nml_values(a.nml, "mf_graindens", [1.0])[0]
    gamma = nml_values(a.nml, "gamma")[0]
    mu = nml_values(a.nml, "mu_gas", [2.31])[0]
    smallc = nml_values(a.nml, "smallc", [1e-10])[0]
    smallr = nml_values(a.nml, "smallr", [1e-10])[0]
    vturb_cgs = nml_values(a.nml, "mf_vturb", [2e4])[0]
    vfrag_cgs = nml_values(a.nml, "mf_v_frag", [1.5e3])[0]
    snofrag = nml_values(a.nml, "mf_size_nofrag", [250e-7])[0]
    slope = nml_values(a.nml, "mf_slope_frag", [-3.5])[0]
    tl_model = int(nml_values(a.nml, "mf_tL_model", [0])[0])
    gvec = np.array(nml_values(a.nml, "constant_gravity", [0.0, 0.0, 0.0]))
    turb = nml_bool(a.nml, "mf_turb_grow")
    brow = nml_bool(a.nml, "mf_brow_grow")
    frag = nml_bool(a.nml, "mf_hybrid_frag")
    mrn_hyb = nml_bool(a.nml, "mf_mrn_hybrid")
    if nml_bool(a.nml, "mf_drift_grow"):
        print("Note: mf_drift_grow is on; the drift is zero in this setup (uniform acceleration)")

    info0 = ramses_io.rd_info_txt(os.path.join(outs[0], "info.txt"))
    names = ramses_io.rd_var_names(os.path.join(outs[0], "hydro_header.txt"))
    ns = sum(1 for n in names if n.startswith("small_dust2gas_"))
    if ns == 0:
        sys.exit("No small_dust2gas_* in %s: compile with SMALLDUST>0" % outs[0])
    ul, ud, ut = info0["unit_l"], info0["unit_d"], info0["unit_t"]
    uv, um = ul/ut, ud*ul**3
    dx = info0["boxlen"]/2**info0["levelmax"]

    # Code units, as in mf_hybrid_growth_fine
    dgr = rgr_cgs/ud
    sdb = 10.0**(np.log10(smin/ul)+np.arange(ns+1)*(np.log10(smax/ul)-np.log10(smin/ul))/ns)
    sS = np.sqrt(sdb[:-1]*sdb[1:])
    mS = 4.0/3.0*np.pi*dgr*sS**3
    vturb, vfrag0, vnofrag = vturb_cgs/uv, vfrag_cgs/uv, 1e10/uv
    gmod = np.sqrt(np.sum(gvec**2))

    # Initial state
    f0 = load(outs[0], ns)
    rhog = np.mean(f0["density"])
    cs = np.sqrt(gamma*np.mean(f0["thermal_pressure"])/rhog)
    if mrn_hyb:
        eps = nml_values(a.nml, "small_dust2gas", [0.01])[0]
        scut = nml_values(a.nml, "mf_size_cut", [1e30])[0]
        e = sdb*ul
        jcut = ns
        for i in range(ns):
            if scut < e[i+1]:
                jcut = i+1
                break
        w = e[1:]**(4.0-qmrn)-e[:-1]**(4.0-qmrn)
        rhoS = np.full(ns, 1e-10)
        rhoS[:jcut] = eps*w[:jcut]/w[:jcut].sum()
        rhoS *= rhog
        rhoL, sL = 1e-10*rhog, 1.001*smax/ul
    else:
        rhoS = np.array([np.mean(f0["small_dust2gas_%d" % i]) for i in range(1, ns+1)])*rhog
        rhoL, sL = np.mean(f0["fluid_density_1"]), np.mean(f0["fluid_grain_size_1"])
    S0 = np.array([np.mean(f0["small_dust2gas_%d" % i]) for i in range(1, ns+1)])*rhog
    err = np.max(np.abs(S0-rhoS)/rhoS)
    print("Initial S densities vs namelist: max rel. err %.3e %s" % (err, "PASS" if err < 1e-5 else "FAIL"))
    ok = err < 1e-5
    mtot0 = rhoS.sum()+rhoL

    # Fragmentation velocities of the S bins (fixed)
    vf = np.empty((ns, ns))
    for i in range(ns):
        for j in range(ns):
            m_ = max(sS[i]/sS[j], sS[j]/sS[i])**3
            vf[i, j] = vfrag0*np.sqrt(m_)*(1.0+1.0/m_)*0.5
            if sS[i] < snofrag/ul or sS[j] < snofrag/ul:
                vf[i, j] = vnofrag

    ndebug = [a.debug]

    def advance(state, dts, debug=False):
        """0D hybrid integration (chimera_new, code units) over the steps dts."""
        rhoS, rhoL, sL = state
        for dt in dts:
            dv, dvh, vfh = velocities(sL)
            if debug and ndebug[0] > 0:
                ndebug[0] -= 1
                tL = cs/gmod if (turb and tl_model == 0 and gmod > 0) else (dx/vturb if turb else 0.0)
                print(" 0D     cs,tL,vturb,dt,rhoL,sL,rhoS1,dv11,dvSL1,dvLL:"
                      + "".join("%24.16E" % v for v in (cs, tL, vturb if turb else 0.0, dt, rhoL, sL,
                                                        rhoS[0], dv[0, 0], dvh[0], dvh[ns])))
            mL = 4.0/3.0*np.pi*dgr*sL**3
            da = {"rhograin": dgr, "smin": smin/ul, "smax": smax/ul, "v_frag": vf, "fragmentation": frag,
                  "rho_dust": rhoS.copy(), "dv": dv, "slope_frag": slope, "binmax_frag_coef": 0.1,
                  "epsfrag": 0.0, "espcoag": 0.0, "smallr": smallr, "rho_gas": rhog, "stick_eff": 1.0}
            ha = {"hybrid": True, "rho_L": rhoL, "rho_L_m_L": rhoL*mL, "v_frag_hyb": vfh,
                  "dv_hyb": dvh, "frag_SL": False}
            da, ha = chim.solve_coagulation(dt, da, ha)
            rhoS, rhoL, sL = np.array(da["rho_dust"]), ha["rho_L"], ha["s_L"]
        return rhoS, rhoL, sL

    def velocities(sL):
        """dv(ns,ns), dv_hyb(ns+1), v_frag_hyb(ns+1) for the current s_L (code units)."""
        s_all = np.append(sS, sL)
        m_all = 4.0/3.0*np.pi*dgr*s_all**3
        ts = np.sqrt(np.pi*gamma/8.0)*dgr*s_all/(rhog*cs)
        tL, tok = 0.0, False
        if turb:
            if tl_model == 1:
                tL, tok = dx/vturb, vturb > 0
            elif gmod > 0:
                tL, tok = cs/gmod, True
        n = ns+1
        dv = np.empty((n, n))
        for i in range(n):
            for j in range(n):
                dvt = 0.0
                if tok:
                    tsl, tss = max(ts[i], ts[j]), min(ts[i], ts[j])
                    x = tss/tsl
                    fst = 3.2-1.0-x+2.0/(1.0+x)*(1.0/2.6+x**3/(1.6+x))
                    dvt = vturb*np.sqrt(fst*tsl/tL)
                dvb = 0.0
                if brow:
                    dvb = cs*np.sqrt(8.0/(np.pi*gamma))*np.sqrt(mu*MH/um*(m_all[i]+m_all[j])/(m_all[i]*m_all[j]))
                dv[i, j] = max(np.sqrt(dvt**2+dvb**2), smallc)
        vfh = np.empty(n)
        for i in range(ns):
            m_ = m_all[ns]/m_all[i]
            vfh[i] = vfrag0*np.sqrt(m_)*(1.0+1.0/m_)*0.5
            if sS[i] < snofrag/ul:
                vfh[i] = vnofrag
        vfh[ns] = vfrag0
        return dv[:ns, :ns].copy(), np.append(dv[:ns, ns], dv[ns, ns]), vfh

    # Time steps from the log, rescaled to the output times
    tlog, dtlog = log_steps(a.log)
    tout = np.array([ramses_io.rd_info_txt(os.path.join(o, "info.txt"))["time"] for o in outs])

    # 0D integration (chimera_new, code units) and comparison
    print("%d S bins, c_s = %.4g, fragmentation %s" % (ns, cs, frag))
    print("%-14s %10s %11s %11s %11s %11s %11s" % ("output", "time", "max dS/M", "err L", "err s_L",
                                                   "spread", "mass err"))
    tol = a.tol_frag if frag else a.tol
    hist = [(rhoS.copy(), rhoL, sL)]
    ramses = [(S0, np.mean(f0["fluid_density_1"]), np.mean(f0["fluid_grain_size_1"]))]
    rng = np.random.default_rng(1)
    pstate = (rhoS.copy(), rhoL, sL)
    tprev = tout[0]
    for k, o in enumerate(outs[1:]):
        to = tout[k+1]
        # A step belongs to the interval if its middle is inside: the log gives the start
        # time of each step with 5 digits, which cannot be compared with the output times
        mid = tlog+0.5*dtlog
        sel = (mid > tprev) & (mid < to)
        d = dtlog[sel]
        if d.size == 0:
            sys.exit("No time step found in the log between t=%g and %g" % (tprev, to))
        d = d*(to-tprev)/d.sum()
        rhoS, rhoL, sL = advance((rhoS, rhoL, sL), d, debug=True)
        # Second 0D run with perturbed steps: sensitivity of the explicit scheme to the
        # step sequence (the log gives dt with 4 digits)
        d2 = d*(1.0+a.perturb*rng.uniform(-1.0, 1.0, d.size))
        d2 *= (to-tprev)/d2.sum()
        pS, pL, psL = advance(pstate, d2)
        pstate = (pS, pL, psL)
        tprev = to
        hist.append((rhoS.copy(), rhoL, sL))

        f = load(o, ns)
        S = np.array([np.mean(f["small_dust2gas_%d" % i]) for i in range(1, ns+1)])*rhog
        L, sLr = np.mean(f["fluid_density_1"]), np.mean(f["fluid_grain_size_1"])
        ramses.append((S, L, sLr))
        M = rhoS.sum()+rhoL
        eS = np.max(np.abs(S-rhoS))/M
        eL = abs(L-rhoL)/max(rhoL, 1e-300)
        esL = abs(sLr-sL)/sL
        spread = max(np.ptp(f[n])/max(abs(np.mean(f[n])), 1e-300)
                     for n in ["fluid_density_1"]+["small_dust2gas_%d" % i for i in range(1, ns+1)])
        merr = abs(S.sum()+L-mtot0)/mtot0
        # Sensitivity: same errors between the two 0D runs
        sS_ = np.max(np.abs(pS-rhoS))/M
        sL_ = abs(pL-rhoL)/max(rhoL, 1e-300)
        ssL = abs(psL-sL)/sL
        good = (eS <= max(tol, 3*sS_)) and (eL <= max(tol, 3*sL_)) and (esL <= max(tol, 3*ssL)) \
            and (spread <= 1e-5) and (merr <= 1e-5)
        ok &= good
        print("%-14s %10.4g %11.3e %11.3e %11.3e %11.3e %11.3e %s" % (os.path.basename(o.rstrip("/")), to,
              eS, eL, esL, spread, merr, "PASS" if good else "FAIL"))
        print("%-14s %10s %11.3e %11.3e %11.3e   (0D vs 0D with dt perturbed by %.0e)" % ("  sensitivity", "",
              sS_, sL_, ssL, a.perturb))

    # Figure: S distribution and L
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    dlns = np.log(sdb[1:]/sdb[:-1])
    for k, ((rs, rl, sl), (S, L, slr)) in enumerate(zip(hist, ramses)):
        l, = ax[0].loglog(sS*ul, S/dlns, "o", ms=3, label="t=%.3g" % tout[k])
        ax[0].loglog(sS*ul, rs/dlns, "-", color=l.get_color(), lw=1)
        ax[1].plot(tout[k], L, "o", color=l.get_color())
        ax[1].plot(tout[k], rl, "x", color="k")
    ax[0].set_xlabel("grain size [cm]")
    ax[0].set_ylabel(r"$d\rho_S/d\ln s$ (code units)")
    ax[0].set_title("S (points: RAMSES II, lines: 0D)", fontsize=9)
    ax[0].legend(fontsize=7)
    ax[1].set_xlabel("time (code units)")
    ax[1].set_ylabel(r"$\rho_L$ (code units)")
    ax[1].set_title("L (points: RAMSES II, crosses: 0D)", fontsize=9)
    fig.tight_layout()
    fig.savefig("hybrid_mf.png", dpi=120)
    print("Wrote hybrid_mf.png")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
