#!/usr/bin/env python3
"""Compare the grid fields of two RAMSES outputs (same mesh).

Used for regression checks, e.g. the drag with grain size/density read from the
dust scalars (MFPSCAL=2, mf_scal_size/mf_scal_dens) against the constant values
(MFPSCAL=0): the two runs must agree to single precision.

Usage (from tests/<test>/):
    python3 ../../ramses2/utils/py/compare_outputs.py OUT_A OUT_B [--tol 1e-5] [--fields f1 f2 ...]
Example:
    python3 ../../ramses2/utils/py/compare_outputs.py run_ref/output_00002 run_scal/output_00002

Compares the fields present in both outputs (default) and prints, for each,
max |a-b| / max |a|. Exit status 0 if all are below --tol.
"""
import argparse
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ramses_io


def names_of(out):
    return ramses_io.rd_var_names(os.path.join(out, "hydro_header.txt"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out_a")
    p.add_argument("out_b")
    p.add_argument("--tol", type=float, default=1e-5)
    p.add_argument("--fields", nargs="*", default=None)
    a = p.parse_args()

    na, nb = names_of(a.out_a), names_of(a.out_b)
    fields = a.fields or [n for n in na if n in nb]
    only = sorted(set(na) ^ set(nb))
    if only and a.fields is None:
        print("Fields in only one output (skipped): %s" % ", ".join(only))

    ca = ramses_io.leaf_cells(a.out_a, fields=fields)
    cb = ramses_io.leaf_cells(a.out_b, fields=fields)
    xa = np.asarray(ca.x, dtype=np.float64).reshape(-1, len(ca.dx))
    xb = np.asarray(cb.x, dtype=np.float64).reshape(-1, len(cb.dx))
    if xa.shape != xb.shape:
        sys.exit("Different number of leaf cells: %d vs %d" % (xa.shape[1], xb.shape[1]))
    # Same cell order in both outputs: sort by position
    ia = np.lexsort(xa[::-1])
    ib = np.lexsort(xb[::-1])
    if np.max(np.abs(xa[:, ia]-xb[:, ib])) > 0.0:
        sys.exit("Different meshes")

    ok = True
    for f in fields:
        va = np.asarray(ca[f], dtype=np.float64)[ia]
        vb = np.asarray(cb[f], dtype=np.float64)[ib]
        ref = np.max(np.abs(va))
        err = np.max(np.abs(va-vb))/ref if ref > 0.0 else np.max(np.abs(vb))
        good = err <= a.tol
        ok &= good
        print("  %-30s %10.3e  %s" % (f, err, "PASS" if good else "FAIL"))
    print("ALL PASSED" if ok else "SOME CHECKS FAILED")
    sys.exit(0 if ok else 1)
