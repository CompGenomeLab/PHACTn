"""Score hg38 SNVs with PhyloGPN using the model's single central prediction."""

import argparse
from pathlib import Path

COLUMNS = ["Chromosome", "Position", "REF", "ALT"]
FLANK = 240
WINDOW = 2 * FLANK + 1


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="CSV or TSV with Chromosome, Position (1-based), REF, ALT",
    )
    parser.add_argument("output", type=Path, help="Output TSV")
    parser.add_argument(
        "--fasta", type=Path, default=Path("hg38.fa"), help="Reference FASTA (default: %(default)s)"
    )
    parser.add_argument(
        "--batch-size", type=int, default=256, help="Sequences per batch (default: %(default)s)"
    )
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("choose an output file distinct from the variant table and FASTA")
    return args


def get_sequence(row, genome, cache, pad_token):
    """Return a 481 bp reference window with the variant at index 240, or a rejection reason."""
    chrom = str(row["Chromosome"])
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    if chrom not in genome:
        return None, "unknown_chromosome"
    if len(row["REF"]) != 1 or len(row["ALT"]) != 1:
        return None, "not_snv"

    p = int(row["Position"]) - 1
    if chrom not in cache:
        cache[chrom] = str(genome[chrom]).upper()
    chromosome = cache[chrom]
    start = max(0, p - FLANK)
    end = min(len(chromosome), p + FLANK + 1)
    sequence = chromosome[start:end]
    offset = p - start
    if offset >= len(sequence):
        return None, "position_out_of_range"
    if sequence[offset] != row["REF"]:
        return None, "ref_mismatch"

    left = FLANK - offset
    right = WINDOW - len(sequence) - left
    sequence = pad_token * left + sequence + pad_token * max(0, right)
    assert len(sequence) == WINDOW and sequence[FLANK] == row["REF"]
    return sequence, "ok"


def prepare_sequences(df, genome, pad_token):
    from collections import Counter

    from tqdm import tqdm

    cache = {}
    sequences = []
    dropped = Counter()
    errors = []
    for _, row in tqdm(df.iterrows(), total=len(df), desc="Extracting sequences"):
        try:
            sequence, reason = get_sequence(row, genome, cache, pad_token)
        except Exception as exc:
            # Keep a few examples without flooding the log for a large input table.
            if len(errors) < 5:
                errors.append(f"{type(exc).__name__}: {exc}")
            sequence, reason = None, "error"
        sequences.append(sequence)
        if sequence is None:
            dropped[reason] += 1

    print(f"Dropped {sum(dropped.values())} of {len(df)} rows.")
    for reason, count in dropped.most_common():
        print(f"  {reason}: {count} ({100 * count / len(df):.2f}%)")
    for error in errors:
        print(f"  {error}")
    if dropped["ref_mismatch"]:
        print("WARNING: REF mismatch detected. Check the genome build and 1-based positions.")

    df["Context_Sequence"] = sequences
    return df.dropna(subset=["Context_Sequence"]).copy()


def score_sequences(df, model, tokenizer, device, batch_size):
    """Subtract the REF logit from the ALT logit at output position zero."""
    import torch
    from tqdm import tqdm

    sequences = df["Context_Sequence"].tolist()
    refs = df["REF"].tolist()
    alts = df["ALT"].tolist()
    scores = []
    n_scored = 0
    for start in tqdm(range(0, len(sequences), batch_size), desc="PhyloGPN"):
        batch = sequences[start : start + batch_size]
        inputs = tokenizer(batch, return_tensors="pt", padding=True)["input_ids"].to(device)
        with torch.no_grad():
            logits = model(inputs)

        # The model reduces the sequence length by 480, leaving the center site.
        for i in range(len(batch)):
            ref, alt = refs[start + i], alts[start + i]
            try:
                score = logits[alt][i, 0].item() - logits[ref][i, 0].item()
                n_scored += 1
            except (KeyError, IndexError):
                score = float("nan")
            scores.append(score)
    print(f"Scored {n_scored} of {len(sequences)} retained rows.")
    return scores


def main():
    args = parse_args()

    import pandas as pd
    import torch
    from gpn.phylogpn import model, tokenizer
    from pyfaidx import Fasta

    sep = "\t" if args.input.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(args.input, sep=sep, usecols=COLUMNS)
    with Fasta(str(args.fasta)) as genome:
        df = prepare_sequences(df, genome, tokenizer.pad_token)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = model.to(device)
    model.eval()
    df["PhyloGPN_score"] = score_sequences(df, model, tokenizer, device, args.batch_size)
    df.drop(columns=["Context_Sequence"]).to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
