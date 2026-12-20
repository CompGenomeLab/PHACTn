"""Score hg38 SNVs with HyenaDNA on both strands and write a tab-separated table."""

import argparse
from pathlib import Path

FLANK = 65_536
DEFAULT_MODEL = "hyenadna-medium-160k-seqlen-hf"
COLUMNS = ["Chromosome", "Position", "REF", "ALT"]
COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")
SEQUENCE_COLUMNS = ("ref_seq", "alt_seq", "ref_seq_rc", "alt_seq_rc")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="CSV or TSV with Chromosome, Position (1-based), REF, ALT"
    )
    parser.add_argument("output", type=Path, help="Output TSV")
    parser.add_argument(
        "model_name",
        nargs="?",
        default=DEFAULT_MODEL,
        help="LongSafari model name (default: %(default)s)",
    )
    parser.add_argument(
        "--fasta", type=Path, default=Path("hg38.fa"), help="Reference FASTA (default: %(default)s)"
    )
    parser.add_argument(
        "--batch-size", type=int, default=4, help="Sequences per batch (default: %(default)s)"
    )
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("choose an output file distinct from the variant table and FASTA")
    return args


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def get_sequences(row, genome):
    """Clip the half-open interval [p - 65536, p + 65536) at chromosome ends."""
    try:
        chrom = str(row["Chromosome"])
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        p = int(row["Position"]) - 1
        start = max(0, p - FLANK)
        end = min(len(genome[chrom]), p + FLANK)
        ref = genome[chrom][start:end].seq.upper()
        center = p - start
        if ref[center] != row["REF"]:
            return None
        alt = list(ref)
        alt[center] = row["ALT"]
        alt = "".join(alt)
    except (KeyError, IndexError, TypeError, ValueError):
        return None

    # A full 131,072 bp window includes 65,536 bases upstream and 65,535 downstream.
    return {
        "ref_seq": ref,
        "alt_seq": alt,
        "ref_seq_rc": reverse_complement(ref),
        "alt_seq_rc": reverse_complement(alt),
        "truncated_window": center < FLANK or len(ref) - center - 1 < FLANK - 1,
    }


def sequence_log_likelihood(sequences, model, tokenizer, device, batch_size, description):
    """Sum next-token log probabilities, excluding right padding."""
    import torch
    from torch.utils.data import DataLoader
    from tqdm import tqdm

    likelihoods = []
    batches = DataLoader(range(len(sequences)), batch_size=batch_size)
    for indices in tqdm(batches, desc=description, leave=False):
        batch = [sequences[i] for i in indices]
        inputs = tokenizer(batch, add_special_tokens=False, padding=True, return_tensors="pt").to(
            device
        )
        logits = model(**inputs).logits
        log_probs = torch.log_softmax(logits, dim=-1)
        ids = inputs["input_ids"]
        if "attention_mask" in inputs:
            mask = inputs["attention_mask"]
        elif tokenizer.pad_token_id is not None:
            mask = (ids != tokenizer.pad_token_id).long()
        else:
            mask = torch.ones_like(ids)

        # Token t is predicted by the logits at t - 1.
        for i in range(len(indices)):
            probs = log_probs[i, :-1, :]
            targets = ids[i, 1:]
            valid = mask[i, 1:].bool()
            ll = probs[valid, :].gather(1, targets[valid].unsqueeze(1)).sum().item()
            likelihoods.append(ll)
    return likelihoods


def calculate_fullseq_llr(df, model, tokenizer, device, batch_size):
    """Average the forward and reverse-complement ALT minus REF differences."""
    import torch

    with torch.no_grad():
        ref, alt, ref_rc, alt_rc = (
            sequence_log_likelihood(
                df[column].tolist(), model, tokenizer, device, batch_size, column
            )
            for column in SEQUENCE_COLUMNS
        )
    return [((a - r) + (ar - rr)) / 2 for r, a, rr, ar in zip(ref, alt, ref_rc, alt_rc)]


def main():
    args = parse_args()

    import pandas as pd
    import torch
    from pyfaidx import Fasta
    from transformers import AutoModelForCausalLM, AutoTokenizer

    sep = "\t" if args.input.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(args.input, sep=sep, usecols=COLUMNS)

    n_input = len(df)
    with Fasta(str(args.fasta)) as genome:
        results = [get_sequences(row, genome) for _, row in df.iterrows()]
    for column in (*SEQUENCE_COLUMNS, "truncated_window"):
        df[column] = [result[column] if result is not None else None for result in results]
    del results
    df = df.dropna(subset=["ref_seq"]).copy()
    df["truncated_window"] = df["truncated_window"].astype(bool)
    print(
        f"Retained {len(df)} of {n_input} rows, including {df['truncated_window'].sum()} truncated windows."
    )

    repo = f"LongSafari/{args.model_name}"
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(repo, trust_remote_code=True)
    tokenizer.padding_side = "right"
    model = AutoModelForCausalLM.from_pretrained(repo, trust_remote_code=True)
    model.to(device).eval()

    df["HyenaDNA_FullSeqLLR"] = calculate_fullseq_llr(df, model, tokenizer, device, args.batch_size)
    df.drop(columns=list(SEQUENCE_COLUMNS)).to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
