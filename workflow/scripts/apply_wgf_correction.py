#!/usr/bin/env python3
"""
apply_wgf_correction.py
-----------------------
Apply gap-frequency brake to PHACTn scores using pre-saved gap frequencies.

Usage:
    python apply_wgf_correction.py \
        --phactn   scores_dir/ \
        --wgf      wgfs.tsv \
        --output   output_dir/ \
        --workers  8
"""

import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Score transformation
# ---------------------------------------------------------------------------
def transform(df, cols, epsilon=1e-10):
    if df[cols].isnull().any().any():
        bad = df[cols].isnull().stack()[lambda x: x].index.tolist()
        raise ValueError(f"NaN values in columns {cols} at positions {bad}")
    df = df.copy()
    if np.isclose(epsilon, 1.0):
        epsilon = 1.0 - 1e-9
    denom = np.log(epsilon)
    for col in cols:
        df[col] = 1 - (np.log(df[col] + epsilon) / denom)
    return df


# ---------------------------------------------------------------------------
# correction function
# ---------------------------------------------------------------------------
def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


def wgf_corr(S, gf, t, s):
    sig           = _sigmoid((gf - t) / s)
    sig_corrected = sig - _sigmoid(-t / s)
    return S + (1 - S) * sig_corrected


# ---------------------------------------------------------------------------
# Per-file worker (must be top-level for ProcessPoolExecutor pickling)
# ---------------------------------------------------------------------------
def process_file(phactn_path, output_path, gf_df, nt_cols, pos_col, t, s, epsilon):
    df = pd.read_csv(phactn_path)

    missing_cols = [c for c in [pos_col] + nt_cols if c not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing columns in {phactn_path}: {missing_cols}")

    df = df.merge(gf_df, on=pos_col, how="left")

    missing_pos = df["_gf"].isna().sum()
    if missing_pos > 0:
        raise ValueError(f"{missing_pos} positions in {phactn_path} have no gap frequency entry.")

    df = transform(df, cols=nt_cols, epsilon=epsilon)

    for col in nt_cols:
        df[col] = wgf_corr(df[col], df["_gf"], t=t, s=s)

    df = df.drop(columns=["_gf"])
    df.to_csv(output_path, index=False)
    return output_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="Apply gap-frequency brake to a directory of PHACTn score CSVs."
    )
    parser.add_argument("--phactn",  required=True, help="Directory of PHACTn score CSVs")
    parser.add_argument("--wgf",     required=True, help="Pre-saved gap frequencies TSV (from save_wgfs.py)")
    parser.add_argument("--pos_col", default="Pos/NT", help="Position column name (default: Pos/NT)")
    parser.add_argument("--nt_cols", default="A,T,G,C", help="Nucleotide score columns, comma-separated (default: A,T,G,C)")
    parser.add_argument("--t",       type=float, default=0.30, help="Brake threshold (default: 0.30)")
    parser.add_argument("--s",       type=float, default=0.05, help="Brake steepness (default: 0.05)")
    parser.add_argument("--epsilon", type=float, default=1e-10, help="Transform epsilon (default: 1e-10)")
    parser.add_argument("--output",  required=True, help="Output directory")
    parser.add_argument("--workers", type=int, default=os.cpu_count(), help="Parallel workers (default: all CPUs)")
    args = parser.parse_args()

    nt_cols = [c.strip() for c in args.nt_cols.split(",")]

    print(f"Loading gap frequencies from: {args.wgf}")
    gf_df = pd.read_csv(args.wgf, sep="\t").rename(columns={"pos": args.pos_col, "wgf": "_gf"})

    csv_files = [f for f in os.listdir(args.phactn) if f.endswith(".csv")]
    if not csv_files:
        sys.exit(f"ERROR: No CSV files found in {args.phactn}")

    os.makedirs(args.output, exist_ok=True)
    print(f"Processing {len(csv_files)} file(s) with {args.workers} worker(s)...")

    kwargs = dict(gf_df=gf_df, nt_cols=nt_cols, pos_col=args.pos_col,
                  t=args.t, s=args.s, epsilon=args.epsilon)

    errors = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(
                process_file,
                os.path.join(args.phactn, f),
                os.path.join(args.output, f),
                **kwargs
            ): f for f in csv_files
        }
        for future in as_completed(futures):
            fname = futures[future]
            try:
                future.result()
                print(f"Done: {fname}")
            except Exception as e:
                errors.append(fname)
                print(f"ERROR {fname}: {e}", file=sys.stderr)

    if errors:
        sys.exit(f"{len(errors)} file(s) failed: {errors}")

    print(f"All {len(csv_files)} file(s) processed successfully.")


if __name__ == "__main__":
    main()
