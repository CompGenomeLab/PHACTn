#!/usr/bin/env python3
"""
compute_phactn.py
-----------------
Final PHACTn score of one alignment block.

    S        = min(1, 1 - ln(x + eps) / ln(eps))                     tolerance before the gap correction
    WGF_full = 1 - (1 - WGF) * min(1, n_block / n_total)             gap frequency, absent species counted as gaps
    PHACTn   = S + (1 - S) * WGF_full                                final tolerance, in [0, 1]

x        : gap-aware phylogenetic score of the alternative nucleotide (4_gapAware_scores_*), one value per
           position and nucleotide
WGF      : weighted gap frequency of the position among the species present in the block (save_wgf.py)
n_block  : species present in the block (query included) = number of leaves of the pruned tree of the
           block (process_MSA.py keeps the species of the input tree whose sequence is not entirely gaps / N)
n_total  : species in the analysis = number of leaves of the input tree

High PHACTn = tolerated, low PHACTn = deleterious. The value in the column of the query (reference)
nucleotide is not a variant score and should be ignored.

Two steps:
  info  : count n_block and n_total  ->  one-row TSV (query_id, n_block, n_total)
  score : x + WGF + block info       ->  CSV "Pos/NT,A,T,G,C" (same layout as the x file), one row per position

Usage:
    python compute_phactn.py info  --pruned_tree prunedtree_ID.nwk --tree tree.nwk --query_id ID --output block_info.tsv
    python compute_phactn.py score --scores x.csv --wgf block_WGF.tsv --block_info block_info.tsv --output phactn.csv
"""

import argparse
import gzip
import re

import numpy as np
import pandas as pd


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def tree_leaves(tree_path):
    """Leaf names of a Newick tree (labels directly after '(' or ',')."""
    with open_text(tree_path) as fh:
        newick = fh.read()
    return [x.strip() for x in re.findall(r"[(,]\s*([^(),:;\s]+)", newick)]


def phactn(x, wgf, n_block, n_total, epsilon=1e-10):
    s = np.minimum(1.0, 1.0 - np.log(x + epsilon) / np.log(epsilon))
    wgf_full = 1.0 - (1.0 - np.clip(wgf, 0.0, 1.0)) * min(1.0, n_block / n_total)
    return s + (1.0 - s) * wgf_full


def cmd_info(args):
    n_total = len(set(tree_leaves(args.tree)))
    n_block = len(set(tree_leaves(args.pruned_tree)))
    if n_total <= 0 or n_block <= 0:
        raise ValueError(f"n_total={n_total}, n_block={n_block}: both must be positive")
    pd.DataFrame([{"query_id": args.query_id, "n_block": n_block, "n_total": n_total}]).to_csv(
        args.output, sep="\t", index=False)
    print(f"{args.query_id}: n_block={n_block}, n_total={n_total} -> {args.output}")


def cmd_score(args):
    nt_cols = [c.strip() for c in args.nt_cols.split(",")]
    info = pd.read_csv(args.block_info, sep="\t").iloc[0]
    n_block, n_total = int(info["n_block"]), int(info["n_total"])

    df = pd.read_csv(args.scores)
    wgf = pd.read_csv(args.wgf, sep="\t").set_index("pos")["wgf"]
    missing = set(df[args.pos_col]) - set(wgf.index)
    if missing:
        raise ValueError(f"{len(missing)} positions have no WGF entry, e.g. {sorted(missing)[:5]}")
    w = wgf.loc[df[args.pos_col]].to_numpy()

    x = df[nt_cols].to_numpy(dtype=float)
    if np.isnan(x).any():
        raise ValueError(f"NaN scores in {args.scores}")
    out = df[[args.pos_col]].copy()
    out[nt_cols] = phactn(x, w[:, None], n_block, n_total, args.epsilon)
    out.to_csv(args.output, index=False)
    print(f"{len(out)} positions, n_block={n_block}, n_total={n_total} -> {args.output}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    pi = sub.add_parser("info", help="count n_block and n_total")
    pi.add_argument("--pruned_tree", required=True, help="pruned tree of the block; n_block = its number of leaves")
    pi.add_argument("--tree", required=True, help="input tree; n_total = its number of leaves")
    pi.add_argument("--query_id", default="")
    pi.add_argument("--output", required=True)

    ps = sub.add_parser("score", help="compute PHACTn for every position and nucleotide")
    ps.add_argument("--scores", required=True, help="gap-aware score CSV (Pos/NT,A,T,G,C)")
    ps.add_argument("--wgf", required=True, help="weighted gap frequency TSV (pos, wgf)")
    ps.add_argument("--block_info", required=True, help="TSV written by the info step")
    ps.add_argument("--pos_col", default="Pos/NT")
    ps.add_argument("--nt_cols", default="A,T,G,C")
    ps.add_argument("--epsilon", type=float, default=1e-10)
    ps.add_argument("--output", required=True)

    args = ap.parse_args()
    if args.cmd == "info":
        cmd_info(args)
    else:
        cmd_score(args)


if __name__ == "__main__":
    main()
