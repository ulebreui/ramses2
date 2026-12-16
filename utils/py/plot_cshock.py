#!/usr/bin/env python3
"""Compare the RAMSES II C-shock (ambipolar diffusion) with the analytic solution
of the RAMSES_ISM test suite (patch/test_suite/mhd/nimhd-cshock-ad).

Setup: tests/cshock_ad/cshock_ad.nml (make NDIM=3 MHD=1 INIT=CSHOCK).
The 3D cells are averaged over y and z in bins of x; the spread over y,z is printed
as a check that the problem stays 1D.

Usage (from tests/cshock_ad/):
    python3 ../../scripts/plot_cshock.py output_00002 nimhd-cshock-ad-ana.dat
Analytic file columns: x, By, P, vx, vy, rho.
Writes cshock_ad.png.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ramses2/ sits next to scripts/ (this file's folder)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "ramses2", "utils", "py"))

FIELDS = ["density", "velocity_x", "velocity_y", "magnetic_field_x",
          "magnetic_field_y", "thermal_pressure"]


def load(out):
    """Leaf cells, x shifted so that the physical box starts at 0."""
    import ramses_io
    info = ramses_io.rd_info_txt(out+"/info.txt")
    c = ramses_io.leaf_cells(out, fields=FIELDS)
    x = c.x[0]-(c.x[0]-0.5*c.dx).min()
    f = {k: np.asarray(c[k], dtype=np.float64) for k in FIELDS}
    return info, x, np.asarray(c.dx), np.asarray(c.level), f


def bin_x(x, w, val, edges):
    """Volume-weighted mean and max-min spread of val in x bins."""
    k = np.digitize(x, edges)-1
    nb = len(edges)-1
    ok = (k >= 0) & (k < nb)
    k, w, val = k[ok], w[ok], val[ok]
    sw = np.bincount(k, w, nb)
    mean = np.bincount(k, w*val, nb)/np.where(sw > 0, sw, 1.0)
    vmax = np.full(nb, -np.inf)
    vmin = np.full(nb, np.inf)
    np.maximum.at(vmax, k, val)
    np.minimum.at(vmin, k, val)
    mean[sw == 0] = np.nan
    return mean, vmax-vmin


def compare(x, w, f, ana, nbin=100):
    """Binned profiles and L1 errors against the analytic solution (interpolated)."""
    xa = ana[:, 0]
    cols = {"rho": (f["density"], 5), "vx": (f["velocity_x"], 3),
            "vy": (f["velocity_y"], 4), "By": (f["magnetic_field_y"], 1),
            "P": (f["thermal_pressure"], 2)}
    edges = np.linspace(0.0, x.max()+1e-12, nbin+1)
    xb = 0.5*(edges[1:]+edges[:-1])
    res = {}
    for name, (val, ic) in cols.items():
        mean, spread = bin_x(x, w, val, edges)
        ok = np.isfinite(mean) & (xb >= xa.min()) & (xb <= xa.max())
        ya = np.interp(xb[ok], xa, ana[:, ic])
        l1 = np.mean(np.abs(mean[ok]-ya))/np.mean(np.abs(ya))
        res[name] = dict(mean=mean, spread=spread, l1=l1, ic=ic,
                         yz=np.nanmax(spread)/np.nanmax(np.abs(mean)))
    return xb, res


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "output_00002"
    anafile = sys.argv[2] if len(sys.argv) > 2 else "nimhd-cshock-ad-ana.dat"
    ana = np.loadtxt(anafile)

    info, x, dx, lev, f = load(out)
    w = dx**3
    xb, res = compare(x, w, f, ana)

    print(f"t = {info['time']:.4f}   ncell = {len(x)}   levels {lev.min()}-{lev.max()}"
          f"   x extent = [0, {(x+0.5*dx).max():.4f}]")
    bx = f["magnetic_field_x"]
    print(f"Bx: min {bx.min():.6f}  max {bx.max():.6f}  (sqrt(2) = {np.sqrt(2):.6f})")
    print("var   L1 rel. error   max y-z spread / max|var|")
    for name, r in res.items():
        print(f"{name:4s}  {r['l1']:12.3e}   {r['yz']:12.3e}")
    print("Note: without AD heating (energy), P and to a lesser extent rho, vx are not expected to match.")

    fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
    for a, name in zip(ax.flat, ["rho", "vx", "vy", "By", "P"]):
        r = res[name]
        a.plot(ana[:, 0], ana[:, r["ic"]], "k-", lw=1, label="analytic")
        a.plot(xb, r["mean"], "o", ms=3, mfc="none", label="RAMSES II")
        a.set_xlabel("x")
        a.set_title(f"{name}   (L1 = {r['l1']:.2e})")
        a.set_xlim(0, 1)
    ax[0, 0].legend(fontsize=8)
    a = ax[1, 2]
    for name in ["rho", "vx", "vy", "By", "P"]:
        r = res[name]
        ok = np.isfinite(r["mean"]) & (xb >= ana[:, 0].min()) & (xb <= ana[:, 0].max())
        a.plot(xb[ok], r["mean"][ok]-np.interp(xb[ok], ana[:, 0], ana[:, r["ic"]]), label=name)
    a.set_xlabel("x")
    a.set_title("RAMSES II - analytic")
    a.legend(fontsize=8)
    a.set_xlim(0, 1)
    fig.suptitle(f"C-shock with ambipolar diffusion, t = {info['time']:.3f}")
    fig.tight_layout()
    fig.savefig("cshock_ad.png", dpi=120)
    print("wrote cshock_ad.png")
