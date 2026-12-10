#!/usr/bin/env python3
"""Grain size distribution in a COALA collapse (NFLUID bins, mf_dust_growth, sinks).

Setup: tests/collapse/collapse_coala_mf.nml (INIT=COLLAPSE_ISM, NFLUID>=2, COALA=1).
The bins are rebuilt from the namelist as in read_params: nfluid log bins from
mf_size_min to mf_size_max [cm], grain size = geometric mean of the bin edges,
MRN in the first mf_ndust_max_mrn bins.

Usage (from tests/collapse/):
    python3 ../../ramses2/utils/py/plot_coala_mf.py output_000* --nml collapse_coala_mf.nml
Prints, for each output: time, max gas density, mass-weighted mean grain size,
fraction of the dust mass above the initial MRN range, dust fraction in the sinks.
Writes
    coala_sizes.png  : dM_d/dlog s (normalised) of the last output, in gas density
                       ranges (one decade each), in the sinks, and the initial MRN
    coala_meansize.png : mass-weighted mean grain size against gas density, all outputs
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


def nml_value(path, key, default=None):
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*%s\s*=\s*([^,\s]+)" % key, line, re.IGNORECASE)
            if m:
                return float(m.group(1).replace("d", "e").replace("D", "e"))
    if default is None:
        sys.exit("%s not found in %s" % (key, path))
    return default


def load(out):
    """Info, gas density [g/cc], cell volumes [code], dust densities (nfluid, ncell) [code],
    sink dust masses per bin [code]."""
    o = ramses_io.Output(out)
    names = o.var_names["hydro"]
    nfluid = sum(1 for n in names if n.startswith("fluid_density_"))
    fields = ["density"]+["fluid_density_%d" % i for i in range(1, nfluid+1)]
    c = ramses_io.leaf_cells(out, fields=fields)
    vol = np.asarray(c.dx, dtype=np.float64)**o.ndim
    rhog = np.asarray(c["density"], dtype=np.float64)
    rhod = np.array([np.asarray(c["fluid_density_%d" % i], dtype=np.float64)
                     for i in range(1, nfluid+1)])
    msd = np.zeros(nfluid)
    if "sink" in o.part and any(f[0] == "dust_mass" for f in o.part_fields["sink"]):
        for pf in o.part["sink"]:
            if pf.npart == 0:
                continue
            m = pf.read_field("mass").astype(np.float64)
            md = pf.read_field("dust_mass").astype(np.float64).reshape(nfluid, -1)
            msd += np.sum(md[:, m > 0.0], axis=1)
    return o.info, rhog*o.info["unit_d"], vol, rhod, msd


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("outputs", nargs="+")
    p.add_argument("--nml", required=True)
    a = p.parse_args()
    outs = sorted(a.outputs)

    info0, _, _, rhod0, _ = load(outs[0])
    nfluid = rhod0.shape[0]
    smin, smax = nml_value(a.nml, "mf_size_min"), nml_value(a.nml, "mf_size_max")
    nmrn = int(nml_value(a.nml, "mf_ndust_max_mrn", nfluid))
    edges = smin*(smax/smin)**(np.arange(nfluid+1)/nfluid)
    sgr = np.sqrt(edges[:-1]*edges[1:])
    dlogs = np.log10(edges[1:]/edges[:-1])
    kyr = info0["unit_t"]/3.15576e10

    def dist(m):
        return m/np.sum(m)/dlogs

    print("%-14s %9s %6s %10s %10s %10s %10s" % ("output", "t[kyr]", "sinks", "rho_max",
                                                 "<s>[cm]", "f(>MRN)", "f_sink"))
    fig2, ax2 = plt.subplots(figsize=(6, 4))
    cmap = plt.get_cmap("viridis")
    for k, out in enumerate(outs):
        info, rho, vol, rhod, msd = load(out)
        md = np.sum(rhod*vol, axis=1)+msd                     # dust mass per bin, grid + sinks
        smean = np.sum(md*sgr)/np.sum(md)
        fbig = np.sum(md[nmrn:])/np.sum(md)
        fsink = np.sum(msd)/np.sum(md)
        print("%-14s %9.3f %6s %10.3e %10.3e %10.3e %10.3e"
              % (os.path.basename(out.rstrip("/")), info["time"]*kyr, "-" if fsink == 0 else "yes",
                 rho.max(), smean, fbig, fsink))
        # Mean size against density (mass-weighted in each density bin, 4 per decade)
        lb = np.arange(np.floor(np.log10(rho.min())), np.ceil(np.log10(rho.max()))+0.25, 0.25)
        ib = np.digitize(np.log10(rho), lb)
        dm = rhod*vol
        x, y = [], []
        for j in np.unique(ib):
            sel = ib == j
            mj = np.sum(dm[:, sel], axis=1)
            if np.sum(mj) > 0:
                x.append(10**(0.5*(lb[j-1]+lb[min(j, len(lb)-1)])))
                y.append(np.sum(mj*sgr)/np.sum(mj))
        ax2.loglog(x, y, "o-", ms=3, color=cmap(k/max(len(outs)-1, 1)),
                   label="t = %.1f kyr" % (info["time"]*kyr))

    ax2.set_xlabel(r"$\rho_g$ [g cm$^{-3}$]")
    ax2.set_ylabel(r"mass-weighted mean size [cm]")
    ax2.legend(fontsize=7)
    fig2.tight_layout()
    fig2.savefig("coala_meansize.png", dpi=120)

    # Size distribution of the last output in density decades
    info, rho, vol, rhod, msd = load(outs[-1])
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.loglog(sgr, dist(np.sum(rhod0, axis=1)), "k--", lw=1, label="initial (MRN)")
    for d in range(int(np.floor(np.log10(rho.min()))), int(np.ceil(np.log10(rho.max())))):
        sel = (rho >= 10.0**d) & (rho < 10.0**(d+1))
        if np.sum(sel) == 0:
            continue
        m = np.sum(rhod[:, sel]*vol[sel], axis=1)
        ax.loglog(sgr, dist(m), "o-", ms=3, label=r"$10^{%d}\leq\rho_g<10^{%d}$" % (d, d+1))
    if np.sum(msd) > 0:
        ax.loglog(sgr, dist(msd), "s-", color="k", ms=3, label="sinks")
    ax.set_xlabel("grain size [cm]")
    ax.set_ylabel(r"$dM_d/d\log s$ (normalised)")
    ax.set_ylim(1e-8, None)
    ax.set_title("t = %.1f kyr" % (info["time"]*kyr), fontsize=9)
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig("coala_sizes.png", dpi=120)
    print("Wrote coala_sizes.png, coala_meansize.png")
