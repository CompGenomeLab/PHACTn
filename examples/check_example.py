#!/usr/bin/env python3
"""
Compare a scored-variant table with the expected one shipped in examples/<species>/expected/.

    python examples/check_example.py results/human_variants_scored.tsv examples/human/expected/variants_scored.tsv

Passes when every variant is present and x, WGF and PHACTn agree within --tol (default 1e-6).
"""
import argparse
import sys

import pandas as pd

KEY = ["chrom", "pos", "ref", "alt", "strand"]
COLS = ["x", "WGF", "WGF_full", "PHACTn"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("observed")
    ap.add_argument("expected")
    ap.add_argument("--tol", type=float, default=1e-6, help="relative tolerance (default 1e-6)")
    a = ap.parse_args()

    obs = pd.read_csv(a.observed, sep="\t", dtype={"chrom": str})
    exp = pd.read_csv(a.expected, sep="\t", dtype={"chrom": str})
    m = exp.merge(obs, on=KEY, how="left", suffixes=("_exp", "_obs"))
    missing = m[f"{COLS[-1]}_obs"].isna() & m[f"{COLS[-1]}_exp"].notna()
    ok = not missing.any()
    if missing.any():
        print(f"{missing.sum()} expected variants have no score in {a.observed}")
    for c in COLS:
        e, o = m[f"{c}_exp"], m[f"{c}_obs"]
        rel = ((o - e).abs() / e.abs().clip(lower=1e-12)).max()
        print(f"{c:9s} max relative difference {rel:.2e}")
        ok &= bool(rel <= a.tol)
    calls = (m["prediction_exp"] == m["prediction_obs"]).mean()
    print(f"same prediction for {calls:.1%} of {len(m)} variants")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
