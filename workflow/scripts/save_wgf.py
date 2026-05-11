#!/usr/bin/env python3
"""
save_gap_freqs.py
-----------------
Compute weighted gap frequencies for all MSA positions and save to TSV.

Usage:
    python save_gap_freqs.py \
        --tree     tree.nwk \
        --fasta    alignment.fasta \
        --human_id hg38 \
        --output   gap_freqs.tsv
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from weighted_gf import load_gap_scorer, get_gap_scores, write_tsv


def main():
    parser = argparse.ArgumentParser(
        description="Compute and save weighted gap frequencies for all MSA positions."
    )
    parser.add_argument("--tree",     required=True, help="Newick tree file")
    parser.add_argument("--fasta",    required=True, help="FASTA MSA file")
    parser.add_argument("--human_id", required=True, help="Substring identifying the human leaf")
    parser.add_argument("--output",   required=True, help="Output TSV path")
    args = parser.parse_args()

    print("Loading tree and MSA...")
    scorer = load_gap_scorer(args.tree, args.fasta, args.human_id)

    print(f"Computing gap frequencies for all {scorer['seq_len']} positions...")
    scores = get_gap_scores(scorer, positions="all")

    write_tsv(scores, args.output)
    print(f"Done. Gap frequencies saved to: {args.output}")


if __name__ == "__main__":
    main()
