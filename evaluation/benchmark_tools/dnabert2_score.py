"""Compute DNAbert2_Max_L1 for hg38 SNVs using DNABERT-2.

The score is the L1 distance between max-pooled REF and ALT embeddings.
"""

import argparse
import random
import sys
from pathlib import Path

MODEL = "zhihan1996/DNABERT-2-117M"
WINDOW = 1_024
MAX_TOKENS = 512
COLUMNS = ["Chromosome", "Position", "REF", "ALT"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="CSV, TSV or tab-separated TXT with Chromosome, Position (1-based), REF, ALT",
    )
    parser.add_argument(
        "output", type=Path, help="Output TSV with the four variant columns and DNAbert2_Max_L1"
    )
    parser.add_argument(
        "--fasta", type=Path, default=Path("hg38.fa"), help="Reference FASTA (default: %(default)s)"
    )
    parser.add_argument(
        "--batch-size", type=int, default=128, help="Sequences per batch (default: %(default)s)"
    )
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if args.input.suffix.lower() not in {".csv", ".tsv", ".txt"}:
        parser.error("expected a .csv, .tsv or .txt input")
    if args.output.resolve() in (args.input.resolve(), args.fasta.resolve()):
        parser.error("choose an output file distinct from the variant table and FASTA")
    return args


def get_sequence_and_mutant(row, genome, cache):
    """Clip the window at chromosome ends and substitute one base after checking REF."""
    try:
        chrom = str(row["Chromosome"])
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        if chrom not in genome:
            return None, None
        p = int(row["Position"]) - 1
        if chrom not in cache:
            cache[chrom] = str(genome[chrom]).upper()
        chromosome = cache[chrom]
        start = max(0, p - WINDOW // 2)
        end = min(len(chromosome), p + WINDOW // 2)
        ref = chromosome[start:end]
        offset = p - start
        if len(row["REF"]) != 1 or len(row["ALT"]) != 1:
            return None, None
        if offset >= len(ref) or ref[offset] != row["REF"]:
            return None, None
        alt = ref[:offset] + row["ALT"] + ref[offset + 1 :]
        assert len(alt) == len(ref) and alt[offset] == row["ALT"]
        return ref, alt
    except (KeyError, IndexError, TypeError, ValueError):
        return None, None


def load_model(device):
    """Load the checkpoint's custom architecture and use its PyTorch attention path."""
    import numpy as np
    import torch
    from transformers import AutoModel, AutoTokenizer

    random.seed(42)
    np.random.seed(42)
    torch.manual_seed(42)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(42)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False

    model = AutoModel.from_pretrained(MODEL, trust_remote_code=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
    module = type(model).__module__
    if "bert_layers" not in module:
        raise RuntimeError(
            f"Expected the custom DNABERT-2 bert_layers model, got {module}.{type(model).__name__}"
        )

    # Keep the benchmark's fallback for the bundled Triton attention kernel.
    sys.modules[module].flash_attn_qkvpacked_func = None
    if torch.cuda.device_count() > 1:
        model = torch.nn.DataParallel(model)
    model = model.to(device)
    model.eval()
    return model, tokenizer


def max_pool_embeddings(sequences, model, tokenizer, device, batch_size):
    """Max-pool the final hidden states over non-padding tokens in each sequence."""
    import torch
    from torch.utils.data import DataLoader
    from tqdm import tqdm

    maxima = []
    batches = DataLoader(sequences, batch_size=batch_size)
    with torch.no_grad():
        for batch in tqdm(batches, desc="DNABERT-2"):
            inputs = tokenizer(
                list(batch),
                return_tensors="pt",
                padding=True,
                truncation=True,
                max_length=MAX_TOKENS,
            )
            inputs = {key: value.to(device) for key, value in inputs.items()}
            hidden = model(**inputs)[0]
            # Exclude padding even when all real token values are negative.
            padding = inputs["attention_mask"].unsqueeze(-1) == 0
            masked = hidden.masked_fill(padding, float("-inf"))
            maxima.append(masked.max(dim=1).values.cpu())

    return torch.cat(maxima, dim=0).numpy()


def main():
    args = parse_args()

    import numpy as np
    import pandas as pd
    import torch
    from pyfaidx import Fasta
    from tqdm import tqdm

    sep = "," if args.input.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(args.input, sep=sep, usecols=COLUMNS)
    n_input = len(df)
    cache = {}
    with Fasta(str(args.fasta)) as genome:
        pairs = [
            get_sequence_and_mutant(row, genome, cache)
            for _, row in tqdm(df.iterrows(), total=n_input, desc="Extracting sequences")
        ]
    del cache
    df["Context_Sequence"] = [ref for ref, _ in pairs]
    df["Mutant_Sequence"] = [alt for _, alt in pairs]
    del pairs
    df = df.dropna(subset=["Context_Sequence", "Mutant_Sequence"]).copy()
    print(f"Retained {len(df)} of {n_input} rows.")
    if df.empty:
        raise ValueError(
            "No valid SNVs. Check chromosome names, 1-based positions and REF alleles."
        )

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model, tokenizer = load_model(device)
    refs = df.pop("Context_Sequence").tolist()
    alts = df.pop("Mutant_Sequence").tolist()

    ref_embeddings = max_pool_embeddings(refs, model, tokenizer, device, args.batch_size)
    alt_embeddings = max_pool_embeddings(alts, model, tokenizer, device, args.batch_size)
    df["DNAbert2_Max_L1"] = np.abs(ref_embeddings - alt_embeddings).sum(axis=1)
    df.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
