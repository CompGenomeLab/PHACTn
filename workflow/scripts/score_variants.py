#!/usr/bin/env python3
"""
score_variants.py
-----------------
Look up PHACTn scores of single-nucleotide variants in the workflow results.

Blocks (--blocks): tab-separated file with a header and the columns block, chrom, start: the block id
(query_id) and the genomic position of the block's first alignment column. Row k of a block's score file
is then the genomic position start + k - 1.

Input (--variants): tab-separated file with a header and the columns chrom, pos, ref, alt, strand
(any other columns are kept). pos is the 1-based genomic position on the query genome. strand is "+"
if ref and alt are given on the forward strand of the query genome (as in a VCF) and "-" if they are
given on the reverse strand (e.g. in gene orientation for a minus-strand gene); "-" alleles are
complemented before the lookup, while pos stays the genomic position. With --all_snvs instead, every
possible SNV of every scored block is written (strand "+").

Output columns
  chrom, pos, ref, alt, strand : the variant
  block, block_pos      : alignment block and 1-based column in the block
  query_base            : query (reference) nucleotide at that column, on the strand of the variant;
                          status is "ref_mismatch" if it differs from ref
  n_block, n_total      : species present in the block (leaves of its pruned tree) / species in tree_file
  x                     : gap-aware phylogenetic score of ALT
  S                     : tolerance before the gap correction, min(1, 1 - ln(x + eps) / ln eps)
  WGF, WGF_full         : weighted gap frequency among the present species / with absent species as gaps
  PHACTn                : final score, S + (1 - S) * WGF_full  (high = tolerated, low = deleterious)
  prediction            : "deleterious" if PHACTn <= cutoff, else "tolerated"
  status                : ok | not_in_results | ref_mismatch | alt_invalid | low_depth (n_block < min_sequences)

The default cut-off (0.5466) maximises the harmonic mean of sensitivity and specificity on the
ClinVar/gnomAD benchmark of the PHACTn paper (human, 470-way alignment); re-estimate it for other
alignments or species.

Usage:
    python score_variants.py --results results --blocks blocks.tsv --variants variants.tsv --output scored.tsv
    python score_variants.py --results results --blocks blocks.tsv --all_snvs --output all_snvs.tsv.gz
"""

import argparse
import bisect
import os
import sys

import numpy as np
import pandas as pd

NTS = ["A", "T", "G", "C"]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_query_row(fasta, query):
    """Sequence of the first record whose name contains `query`."""
    name, seq, found = None, [], None
    with open(fasta) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None and query in name:
                    found = "".join(seq)
                    break
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
        else:
            if name is not None and query in name:
                found = "".join(seq)
    if found is None:
        raise ValueError(f"query '{query}' not found in {fasta}")
    return found.upper()


class Block:
    def __init__(self, results, block, query, nt_norm, pattern, epsilon):
        d = os.path.join(results, block)
        self.block = block
        ph = pd.read_csv(os.path.join(d, f"5_PHACTn_{nt_norm}", f"{block}_wl_param_{pattern}.csv"))
        x = pd.read_csv(os.path.join(d, f"4_gapAware_scores_{nt_norm}", f"{block}_wl_param_{pattern}.csv"))
        wgf = pd.read_csv(os.path.join(d, "1_preprocessed", f"{block}_WGF.tsv"), sep="\t").set_index("pos")["wgf"]
        info = pd.read_csv(os.path.join(d, "1_preprocessed", f"{block}_block_info.tsv"), sep="\t").iloc[0]
        self.query_seq = read_query_row(os.path.join(d, "1_preprocessed", f"block-{block}_noGapped.fasta"), query)
        self.n_block, self.n_total = int(info["n_block"]), int(info["n_total"])
        self.phactn = ph.set_index("Pos/NT")[NTS]
        self.x = x.set_index("Pos/NT")[NTS]
        self.wgf = wgf
        self.eps = epsilon

    def lookup(self, block_pos, alt):
        x = float(self.x.at[block_pos, alt])
        s = min(1.0, 1.0 - np.log(x + self.eps) / np.log(self.eps))
        wgf = float(self.wgf.at[block_pos])
        wgf_full = 1.0 - (1.0 - min(max(wgf, 0.0), 1.0)) * min(1.0, self.n_block / self.n_total)
        return dict(x=x, S=s, WGF=wgf, WGF_full=wgf_full, PHACTn=float(self.phactn.at[block_pos, alt]))


def read_blocks(path, results):
    """{chrom: ([start, ...], [block, ...])}, sorted by start, from the --blocks table."""
    tab = pd.read_csv(path, sep="\t", dtype={"block": str, "chrom": str})
    missing = {"block", "chrom", "start"} - set(tab.columns)
    if missing:
        sys.exit(f"{path} lacks columns {sorted(missing)}")
    absent = [b for b in tab["block"] if not os.path.isdir(os.path.join(results, b))]
    if absent:
        sys.exit(f"{len(absent)} blocks of {path} have no results in {results}, e.g. {absent[:3]}")
    idx = {}
    for chrom, g in tab.sort_values("start").groupby("chrom"):
        idx[chrom] = (g["start"].astype(int).tolist(), g["block"].tolist())
    return idx


def find_block(idx, chrom, pos, cache_get):
    """Block containing the position (the last block starting at or before it) and the 1-based row."""
    starts, names = idx.get(chrom, ([], []))
    i = bisect.bisect_right(starts, pos) - 1
    if i < 0:
        return None, None
    row = pos - starts[i] + 1
    if row > len(cache_get(names[i]).query_seq):
        return None, None
    return names[i], row


def all_snvs(idx, cache_get):
    rows = []
    for chrom, (starts, names) in idx.items():
        for start, name in zip(starts, names):
            for i, ref in enumerate(cache_get(name).query_seq, start=1):
                for alt in NTS:
                    if alt != ref and ref in NTS:
                        rows.append((chrom, start + i - 1, ref, alt, "+"))
    return pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt", "strand"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="results directory of the workflow (results_dir)")
    ap.add_argument("--blocks", required=True, help="TSV with block, chrom, start (genomic position of column 1)")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--variants", help="TSV with chrom, pos, ref, alt, strand (+/-); header required")
    src.add_argument("--all_snvs", action="store_true", help="score every possible SNV of every scored block")
    ap.add_argument("--output", required=True, help="output TSV (.gz allowed)")
    ap.add_argument("--query", default="hg38", help="name (or part of it) of the query sequence")
    ap.add_argument("--nt_norm", default="FN", choices=["FN", "NN"])
    ap.add_argument("--pattern", default="CountNodes_4")
    ap.add_argument("--epsilon", type=float, default=1e-10)
    ap.add_argument("--cutoff", type=float, default=0.5466,
                    help="deleterious if PHACTn <= cutoff (default 0.5466, human 470-way benchmark)")
    ap.add_argument("--min_sequences", type=int, default=10,
                    help="flag variants in blocks with fewer sequences (default 10, as in the paper)")
    args = ap.parse_args()

    idx = read_blocks(args.blocks, args.results)
    cache = {}

    def get(name):
        if name not in cache:
            cache[name] = Block(args.results, name, args.query, args.nt_norm, args.pattern, args.epsilon)
        return cache[name]

    if args.all_snvs:
        var = all_snvs(idx, get)
    else:
        var = pd.read_csv(args.variants, sep="\t", dtype={"chrom": str})
        missing = {"chrom", "pos", "ref", "alt", "strand"} - set(var.columns)
        if missing:
            sys.exit(f"{args.variants} lacks columns {sorted(missing)}")
        bad = sorted(set(var["strand"].astype(str)) - {"+", "-"})
        if bad:
            sys.exit(f"{args.variants}: strand must be + or -, found {bad[:5]}")

    out = []
    for rec in var.to_dict("records"):
        chrom, pos = str(rec["chrom"]), int(rec["pos"])
        ref, alt = str(rec["ref"]).upper(), str(rec["alt"]).upper()
        minus = str(rec["strand"]) == "-"
        if minus:                                     # reverse-strand alleles -> forward strand
            ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
        row = dict(rec, block=None, block_pos=None, query_base=None, n_block=None, n_total=None,
                   x=np.nan, S=np.nan, WGF=np.nan, WGF_full=np.nan, PHACTn=np.nan, prediction=None)
        name, bpos = find_block(idx, chrom, pos, get)
        if name is None:
            row["status"] = "not_in_results"
            out.append(row)
            continue
        blk = get(name)
        base = blk.query_seq[bpos - 1]                # forward strand
        row.update(block=name, block_pos=bpos, query_base=base.translate(COMPLEMENT) if minus else base,
                   n_block=blk.n_block, n_total=blk.n_total)
        if alt not in NTS or alt == ref:
            row["status"] = "alt_invalid"
        elif base != ref:
            row["status"] = "ref_mismatch"
        else:
            row.update(blk.lookup(bpos, alt))
            row["prediction"] = "deleterious" if row["PHACTn"] <= args.cutoff else "tolerated"
            row["status"] = "ok" if blk.n_block >= args.min_sequences else "low_depth"
        out.append(row)

    res = pd.DataFrame(out)
    res.to_csv(args.output, sep="\t", index=False, float_format="%.10g")
    print(f"{len(res)} variants -> {args.output}  " + str(res["status"].value_counts().to_dict()))


if __name__ == "__main__":
    main()
