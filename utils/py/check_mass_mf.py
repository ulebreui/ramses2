#!/usr/bin/env python3
"""Mass budget of gas, dust fluids and sinks over a series of outputs (NFLUID>=1, sinks).

Setup: a collapse (INIT=COLLAPSE_ISM) with NFLUID>=1, sinks on, periodic box.
Without inflow/outflow, the grid + sink masses must be conserved:
    gas : M_gas(t)    + sum_sinks(mass - dust_mass)   = M_gas(0)
    dust: M_dust_i(t) + sum_sinks(dust_mass_i)        = M_dust_i(0)   (each fluid)
    all : M_gas + sum_i M_dust_i + sum_sinks(mass)    = constant
Masses are in code units. Grid fields are read from the single-precision outputs,
so the tolerance is 1e-5 (relative).

Usage (from the test folder):
    python3 ../../ramses2/utils/py/check_mass_mf.py output_00001 output_00002 ... [--tol 1e-5]
    python3 ../../ramses2/utils/py/check_mass_mf.py output_000*
Prints one line per output and writes mass_mf.png (relative error vs time).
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


def masses(out):
    """Time, gas mass, dust masses (nfluid), sink mass, sink dust masses (nfluid), nsink."""
    o = ramses_io.Output(out)
    names = o.var_names["hydro"]
    nfluid = sum(1 for n in names if n.startswith("fluid_density_"))
    if nfluid == 0:
        sys.exit("No fluid_density_* in %s: compile with NFLUID>=1" % out)
    fields = ["density"]+["fluid_density_%d" % i for i in range(1, nfluid+1)]
    c = ramses_io.leaf_cells(out, fields=fields)
    vol = np.asarray(c.dx, dtype=np.float64)**o.ndim
    mgas = np.sum(np.asarray(c["density"], dtype=np.float64)*vol)
    mdust = np.array([np.sum(np.asarray(c["fluid_density_%d" % i], dtype=np.float64)*vol)
                      for i in range(1, nfluid+1)])
    msink, msink_dust, nsink = 0.0, np.zeros(nfluid), 0
    if "sink" in o.part:
        has_dust = any(f[0] == "dust_mass" for f in o.part_fields["sink"])
        for pf in o.part["sink"]:
            if pf.npart == 0:
                continue
            m = pf.read_field("mass").astype(np.float64)
            keep = m > 0.0          # merged sinks keep mass 0
            nsink += int(np.sum(keep))
            msink += np.sum(m[keep])
            if has_dust:
                md = pf.read_field("dust_mass").astype(np.float64).reshape(nfluid, -1)
                msink_dust += np.sum(md[:, keep], axis=1)
            elif np.sum(keep) > 0:
                sys.exit("Sinks in %s but no dust_mass field: compile with the mdp patch" % out)
    return o.info["time"], mgas, mdust, msink, msink_dust, nsink


def rel(a, b):
    return abs(a-b)/abs(b) if b != 0.0 else abs(a-b)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--tol", type=float, default=1e-5)
    p.add_argument("--growth", action="store_true",
        help="dust growth (COALA): check the total dust mass, not each fluid")
    a = p.parse_args()
    outs = sorted(a.outputs)

    t0, mg0, md0, ms0, msd0, _ = masses(outs[0])
    nfluid = len(md0)
    mtot0 = mg0+np.sum(md0)+ms0
    print("Reference %s: M_gas=%.6e, M_dust=%s, M_sink=%.6e" % (outs[0], mg0, np.array2string(md0, precision=6), ms0))
    print("%-14s %10s %5s %11s %11s %11s %11s %11s"
          % ("output", "time", "nsink", "M_sink", "M_sink_dust", "err_gas", "err_dust", "err_total"))
    ok = True
    ts, eg, ed, et = [], [], [], []
    for out in outs:
        t, mg, md, ms, msd, ns = masses(out)
        # Gas: grid gas + gas part of the sinks
        err_g = rel(mg+(ms-np.sum(msd)), mg0+(ms0-np.sum(msd0)))
        # Dust: worst fluid
        # Dust: worst fluid, or total dust with growth (mass moves between bins)
        if a.growth:
            err_d = rel(np.sum(md)+np.sum(msd), np.sum(md0)+np.sum(msd0))
        else:
            err_d = max(rel(md[i]+msd[i], md0[i]+msd0[i]) for i in range(nfluid))
        err_t = rel(mg+np.sum(md)+ms, mtot0)
        ok &= max(err_g, err_d, err_t) <= a.tol
        print("%-14s %10.4e %5d %11.4e %11.4e %11.3e %11.3e %11.3e"
              % (os.path.basename(out.rstrip("/")), t, ns, ms, np.sum(msd), err_g, err_d, err_t))
        ts.append(t); eg.append(err_g); ed.append(err_d); et.append(err_t)

    plt.figure(figsize=(6, 3.5))
    floor = 1e-16
    plt.semilogy(ts, np.maximum(eg, floor), "o-", label="gas (grid + sinks)")
    plt.semilogy(ts, np.maximum(ed, floor), "s-", label="dust (grid + sinks), " + ("total" if a.growth else "worst fluid"))
    plt.semilogy(ts, np.maximum(et, floor), "^-", label="total")
    plt.axhline(a.tol, color="k", ls="--", lw=0.8, label="tolerance")
    plt.xlabel("time (code units)")
    plt.ylabel("relative mass error")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("mass_mf.png", dpi=120)
    print("Wrote mass_mf.png")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
