"""Score hg38 SNVs with NTv3 using the ALT minus REF logit at the masked base."""

import argparse
from pathlib import Path

MODEL = "InstaDeepAI/NTv3_650M_pre"
WINDOW = 131_072
COLUMNS = ["Chromosome", "Position", "REF", "ALT"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="CSV or TSV with Chromosome, Position (1-based), REF, ALT"
    )
    parser.add_argument("output", type=Path, help="Output TSV")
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


def get_masked_context(row, genome, mask_token):
    """Shift the window at chromosome ends and keep the actual mask index."""
    try:
        chrom = str(row["Chromosome"])
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        p = int(row["Position"]) - 1
        length = len(genome[chrom])
        if length < WINDOW:
            return None

        # Shift right at the start or left at the end to retain a full window.
        start = max(0, min(p - WINDOW // 2, length - WINDOW))
        sequence = list(genome[chrom][start : start + WINDOW].seq.upper())
        center = p - start
        if sequence[center] != row["REF"]:
            return None
        sequence[center] = mask_token
        return "".join(sequence), center
    except (KeyError, IndexError, TypeError, ValueError):
        return None


def calculate_llr_batch(df, model, tokenizer, device, batch_size):
    """Use one token per base, with no special tokens before the masked sequence."""
    import torch
    from torch.utils.data import DataLoader
    from tqdm import tqdm

    sequences = df["Masked_Sequence"].tolist()
    positions = df["Mask_Index"].tolist()
    ref_ids = [tokenizer.convert_tokens_to_ids(base) for base in df["REF"]]
    alt_ids = [tokenizer.convert_tokens_to_ids(base) for base in df["ALT"]]
    scores = []
    batches = DataLoader(range(len(sequences)), batch_size=batch_size)
    with torch.no_grad():
        for indices in tqdm(batches, desc="NTv3"):
            batch = [sequences[i] for i in indices]
            inputs = tokenizer(
                batch, add_special_tokens=False, padding=False, return_tensors="pt"
            ).to(device)
            logits = model(**inputs).logits
            for i, idx in enumerate(indices):
                site = logits[i, positions[idx]]
                ref = site[ref_ids[idx]].item()
                alt = site[alt_ids[idx]].item()
                scores.append(alt - ref)
    return scores


def main():
    args = parse_args()

    import pandas as pd
    import torch
    from pyfaidx import Fasta
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    sep = "\t" if args.input.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(args.input, sep=sep, usecols=COLUMNS)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
    model = AutoModelForMaskedLM.from_pretrained(MODEL, trust_remote_code=True)
    model.to(device).eval()

    n_input = len(df)
    with Fasta(str(args.fasta)) as genome:
        contexts = [
            get_masked_context(row, genome, tokenizer.mask_token) for _, row in df.iterrows()
        ]
    df["Masked_Sequence"] = [item[0] if item else None for item in contexts]
    df["Mask_Index"] = [item[1] if item else None for item in contexts]
    del contexts
    df = df.dropna(subset=["Masked_Sequence"]).copy()
    df["Mask_Index"] = df["Mask_Index"].astype(int)
    print(f"Retained {len(df)} of {n_input} rows.")

    df["NTv3_LLR"] = calculate_llr_batch(df, model, tokenizer, device, args.batch_size)
    df.drop(columns=["Masked_Sequence", "Mask_Index"]).to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
