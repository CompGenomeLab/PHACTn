"""Score hg38 SNVs with Evo 2 and report the ALT minus REF sequence score."""

import argparse
import os
from pathlib import Path

MODEL = "evo2_7b_base"
WINDOW = 8_192
COLUMNS = ["Chromosome", "Position", "REF", "ALT"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="CSV or TSV with Chromosome, Position (1-based), REF, ALT",
    )
    parser.add_argument("output", type=Path, help="Output TSV")
    parser.add_argument("batch_size", type=int, help="Sequences per Evo 2 batch")
    parser.add_argument(
        "--fasta", type=Path, default=Path("hg38.fa"), help="Reference FASTA (default: %(default)s)"
    )
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("batch_size must be positive")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("choose an output file distinct from the variant table and FASTA")
    return args


def get_sequence(row, genome):
    """Clip the 8,192 bp reference window at chromosome boundaries."""
    try:
        chrom = str(row["Chromosome"])
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        if chrom not in genome:
            return None
        p = int(row["Position"]) - 1
        start = max(0, p - WINDOW // 2)
        end = min(len(genome[chrom]), p + WINDOW // 2)
        return genome[chrom][start:end].seq.upper()
    except (KeyError, IndexError, TypeError, ValueError):
        return None


def generate_mutant_sequence(row):
    """Replace the reference base at its offset in the clipped window."""
    try:
        sequence = list(row["Context_Sequence"])
        offset = min(WINDOW // 2, int(row["Position"]) - 1)
        if len(row["REF"]) != 1 or len(row["ALT"]) != 1:
            return None
        if sequence[offset] != row["REF"]:
            return None
        sequence[offset] = row["ALT"]
        return "".join(sequence)
    except (KeyError, IndexError, TypeError, ValueError):
        return None


def prepare_sequences(df, genome):
    from tqdm import tqdm

    tqdm.pandas()
    n_input = len(df)
    df["Context_Sequence"] = df.progress_apply(get_sequence, axis=1, genome=genome)
    df = df.dropna(subset=["Context_Sequence"]).copy()
    print(f"Dropped {n_input - len(df)} rows without reference sequence.")

    n_context = len(df)
    df["Mutant_Sequence"] = df.progress_apply(generate_mutant_sequence, axis=1)
    df = df.dropna(subset=["Mutant_Sequence"]).copy()
    print(f"Dropped {n_context - len(df)} rows with non-SNV alleles or a REF mismatch.")

    df["N_count"] = df["Context_Sequence"].str.count("N")
    print(f"Retained {len(df)} rows, including {(df['N_count'] > 0).sum()} windows containing N.")
    return df


def main():
    args = parse_args()
    os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"
    import pandas as pd
    from evo2.models import Evo2
    from pyfaidx import Fasta

    sep = "\t" if args.input.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(args.input, sep=sep, usecols=COLUMNS)
    with Fasta(str(args.fasta)) as genome:
        df = prepare_sequences(df, genome)

    # Preserve the library's default scoring and strand handling for both calls.
    model = Evo2(MODEL)
    ref_scores = model.score_sequences(df["Context_Sequence"].tolist(), batch_size=args.batch_size)
    alt_scores = model.score_sequences(df["Mutant_Sequence"].tolist(), batch_size=args.batch_size)
    df["Ref_Score"] = ref_scores
    df["Var_Score"] = alt_scores
    df["Delta_Score"] = df["Var_Score"] - df["Ref_Score"]
    df.drop(columns=["Context_Sequence", "Mutant_Sequence"]).to_csv(
        args.output, sep="\t", index=False
    )
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
