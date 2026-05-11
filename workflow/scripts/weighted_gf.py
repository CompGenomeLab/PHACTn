"""
gap_scores.py
-------------
Computes weighted gap frequency with the distance to query
    from gap_scores import load_gap_scorer, get_gap_scores, write_tsv

Usage example
-------------
    scorer = load_gap_scorer(
        tree_path  = "tree.nwk",
        fasta_path = "alignment.fasta",
        human_id   = "Homo_sapiens",
    )

    # Single position (1-based)
    score = get_gap_scores(scorer, positions=42)
    # → {"pos": 42, "wgf": 0.12}

    # List of positions
    rows = get_gap_scores(scorer, positions=[10, 42, 100])

    # All positions
    rows = get_gap_scores(scorer, positions="all")

    # Write to TSV
    write_tsv(rows, "gap_scores.tsv")
"""

import csv
import numpy as np
from ete3 import Tree


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------
def _read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf).upper()
    return seqs


# ---------------------------------------------------------------------------
# Tree preprocessing
# ---------------------------------------------------------------------------
def _build_leaf_info(tree, human_name):
    leaves     = tree.get_leaves()
    leaf_names = [lf.name for lf in leaves]

    human_leaf = next(
        (lf for lf in leaves if human_name in lf.name), None
    )
    
    if human_leaf is None:
        raise ValueError(f"Human id '{human_name}' not found among leaves.")
    human_idx = leaf_names.index(human_leaf.name)

    

    n          = len(leaves)
    d_l        = np.zeros(n, dtype=float)
    leaves_conn = np.zeros(n, dtype=float)

    for i, lf in enumerate(leaves):
        if lf is human_leaf:
            leaves_conn[i] = 1.0
            continue
        d_l[i]         = human_leaf.get_distance(lf)
        edges           = human_leaf.get_distance(lf, topology_only=True)
        leaves_conn[i] = max(edges - 1, 1)

    return leaf_names, d_l, leaves_conn, human_idx


# ---------------------------------------------------------------------------
# Weight function — dist_topo_weight
# ---------------------------------------------------------------------------
def _dist_topo_weights(d_l, leaves_conn):
    return np.sqrt(np.exp(-(d_l ** 2)) * (1.0 / leaves_conn))


# ---------------------------------------------------------------------------
# Per-position weighted gap frequency
# ---------------------------------------------------------------------------
def _wgf_for_positions(msa, leaf_weights, human_idx, positions_0based):
    cols  = msa[:, positions_0based]
    gap   = (cols == "-") | (cols == ".")

    w     = leaf_weights.copy()
    w[human_idx] = 0.0
    total_w = w.sum()
    if total_w == 0:
        return np.zeros(len(positions_0based), dtype=float)

    return (w @ gap.astype(float)) / total_w


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def load_gap_scorer(tree_path, fasta_path, human_id):
    """
    Pre-load tree + MSA once. Returns a scorer dict you pass to get_gap_scores().

    Parameters
    ----------
    tree_path  : str – Newick file
    fasta_path : str – FASTA MSA file
    human_id   : str – substring that identifies the human leaf
    """
    tree = Tree(tree_path, format=1)
    leaf_names, d_l, leaves_conn, human_idx = _build_leaf_info(tree, human_id)

    fasta   = _read_fasta(fasta_path)
    missing = [n for n in leaf_names if n not in fasta]
    if missing:
        raise ValueError(f"{len(missing)} leaf(s) missing from FASTA: {missing[:3]}")

    seq_len = len(next(iter(fasta.values())))
    msa = np.empty((len(leaf_names), seq_len), dtype="<U1")
    for i, name in enumerate(leaf_names):
        seq = fasta[name]
        if len(seq) != seq_len:
            raise ValueError(f"Sequence length mismatch for '{name}'")
        msa[i] = list(seq)

    weights = _dist_topo_weights(d_l, leaves_conn)

    return dict(
        msa       = msa,
        human_idx = human_idx,
        weights   = weights,
        seq_len   = seq_len,
    )


def get_gap_scores(scorer, positions):
    """
    Compute weighted gap frequencies for one or more MSA positions.

    Parameters
    ----------
    scorer    : dict returned by load_gap_scorer()
    positions : int, list[int], or "all" – 1-based position(s)

    Returns
    -------
    Single position  → dict  {"pos": p, "wgf": score}
    Multiple positions → list of such dicts
    """
    if positions == "all":
        positions = list(range(1, scorer["seq_len"] + 1))
        scalar = False
    else:
        scalar = isinstance(positions, (int, np.integer))
        positions = [positions] if scalar else list(positions)

    msa       = scorer["msa"]
    human_idx = scorer["human_idx"]
    seq_len   = scorer["seq_len"]
    weights   = scorer["weights"]

    out_of_range = [p for p in positions if not (1 <= p <= seq_len)]
    if out_of_range:
        raise ValueError(f"Position(s) out of range [1, {seq_len}]: {out_of_range[:5]}")

    positions_0based = [p - 1 for p in positions]
    freqs = _wgf_for_positions(msa, weights, human_idx, positions_0based)
    results = [{"pos": p, "wgf": float(f)} for p, f in zip(positions, freqs)]

    return results[0] if scalar else results


def load_wgfs(tsv_path):
    """
    Read a TSV saved by write_tsv() and return a {pos: wgf} dict.

    Parameters
    ----------
    tsv_path : str – path to a TSV written by write_tsv()

    Returns
    -------
    dict {int pos -> float wgf}
    """
    result = {}
    with open(tsv_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            result[int(row["pos"])] = float(row["wgf"])
    return result


def write_tsv(scores, output_path):
    """
    Write get_gap_scores() output to a TSV file.

    Parameters
    ----------
    scores      : dict or list[dict] returned by get_gap_scores()
    output_path : str – path to the output TSV file
    """
    rows = [scores] if isinstance(scores, dict) else scores
    if not rows:
        return

    fieldnames = list(rows[0].keys())
    with open(output_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
