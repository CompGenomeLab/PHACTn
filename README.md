# PHACTn — Phylogeny-Aware Computing of Tolerance for Single Nucleotide Variants

PHACTn is a fully automated, HPC-ready bioinformatics pipeline for computing per-position, per-nucleotide **phylogeny-aware tolerance scores** for single nucleotide variants (SNVs). By integrating ancestral sequence reconstruction (ASR), phylogenetic branch-length weighting, and gap-frequency correction across a multi-species whole-genome alignment, PHACTn produces tolerability scores that quantify how disruptive each possible nucleotide substitution is at every position in a genomic region of interest. The core framework is adapted from [PHACT (Phylogeny-Aware Computing of Tolerance for Missense Mutations)](10.1093/molbev/msac114) (Kuru, et al., 2022) and enhanced by explicitly handling alignment gaps with gap-aware ancestral reconstruction and a weighted gap-frequency score that models indels across species.

---

## Key Features

- **Phylogeny-aware scoring** — Weights contributions from each species and ancestral node by phylogenetic distance and topological connectivity to the query lineage, with support for multiple distance-weighting functions (Gaussian, inverse-distance, topological node-count, and hybrids).
- **Dual-channel ASR** — Runs IQ-TREE2 independently for nucleotide substitutions and for binary (gap/no-gap) indel evolution, then combines both channels into gap-corrected weighted probabilities.
- **Multiple normalization modes** — Supports normalization by the total number of nodes (`NN`) and by the observed frequency of the query nucleotide at that position across the alignment (`FN`).
- **Weighted Gap Frequency (WGF) correction** — Applies a sigmoid correction to scores at alignment columns with high gap frequency, increasing tolerability of positions that are poorly covered across the species tree.
- **Scalable Snakemake workflow** — Handles arbitrary lists of genomic regions, with full SLURM/HPC integration, reproducible Conda environments, and per-rule resource control.
- **Parallel processing** — Multi-threaded execution at the IQ-TREE2 and score-correction steps; process-pool parallelism for the final WGF correction.

---

## Methodology and Workflow

PHACTn processes each genomic region (query block) through six ordered stages:

```
Input MSA + Phylogenetic Tree
           │
           ▼
 ┌─────────────────────────┐
 │  Step 1 · Preprocessing │
 │  Filter all-gap seqs    │
 │  Prune & unroot tree    │
 └────────────┬────────────┘
              │
      ┌───────┴────────┐
      ▼                ▼
 ┌──────────┐   ┌────────────────┐
 │ Step 2   │   │   Step 3       │
 │ NT ASR   │   │ Binary ASR     │
 │ IQ-TREE2 │   │ (gap/no-gap)   │
 │ (DNA)    │   │ IQ-TREE2 JC2   │
 └────┬─────┘   └──────┬─────────┘
      │                │
      └──────┬──────────┘
             ▼
 ┌────────────────────────────┐
 │  Step 4 · Gap-Aware        │
 │  Posterior Probabilities   │
 │  p_nt_corrected =          │
 │    p_nt_prior × (1−p_gap)  │
 └────────────┬───────────────┘
              │
              ▼
 ┌────────────────────────────┐
 │  Step 5 · Score Computation│
 │  Phylogenetically weighted │
 │  Δ-probability across tree │
 │  (R: NN and FN modes)      │
 └────────────┬───────────────┘
              │
              ▼
 ┌────────────────────────────┐
 │  Step 6 · WGF Correction   │
 │  Sigmoid correction on     │
 │  gap-rich alignment columns│
 └────────────┬───────────────┘
              │
              ▼
     PHACTn Score CSVs
     (per-position, per-NT)
```

### Step 1 — Preprocessing

`process_MSA.py` parses the input FASTA alignment, removes sequences that are entirely composed of gap characters (`-`), and prunes the reference phylogenetic tree to retain only the species present in the filtered alignment. The pruned tree is then unrooted via `unroot_tree.R` (using the `ape` package).

### Step 2 — Nucleotide Ancestral Sequence Reconstruction

IQ-TREE2 reconstructs the marginal posterior probability distributions (P(A), P(C), P(G), P(T)) at every internal node, using a fixed substitution model (see [ASR Substitution Model](#asr-substitution-model)) and the pruned unrooted tree as a fixed topology (`-te`). Branch lengths are re-optimized, producing a `.treefile`. The `.state` table that contains ancestral probabilities is compressed to `.state.gz` for storage efficiency.

### Step 3 — Binary (Indel) Ancestral Sequence Reconstruction

`binary_msa.py` converts the alignment to a binary encoding (nucleotide present = 1, gap = 0). A second IQ-TREE2 run reconstructs the probability of a gap at each ancestral node under the JC2 model (`-m JC2`), with branch lengths fixed from Step 2 (`-blfix`) to ensure both reconstructions are on the same phylogenetic scale.

### Step 4 — Gap-Aware Posterior Probabilities

`postProba_indelPerc.py` joins the nucleotide and indel state tables on `(Node, Site)` and computes gap-weighted posteriors:

```
p_nt_weighted = p_nt_prior × (1 − p_gap)
```

This down-weights nucleotide probabilities at ancestral nodes inferred to carry an insertion or deletion, producing a single unified table for downstream scoring.

### Step 5 — Score Computation (PHACT Framework)

`computescores_NN.R` / `computescores_FN.R` traverse the tree and, for each position and target nucleotide, compute a weighted sum of probability differences across all branches (leaf→parent, node→node). Scores are output in two variants:

- **`_wl_`** (with-leaf): includes the leaf contribution.
- **`_wol_`** (without-leaf): excludes leaves, useful for leave-one-out analyses.

See [Phylogenetic Distance-Weighting Schemes](#phylogenetic-distance-weighting-schemes) and [Normalization Modes](#normalization-modes) for details on weighting and normalization options.

### Step 6 — Weighted Gap Frequency Correction

`save_wgf.py` computes, for every alignment column, a phylogenetically weighted gap frequency (WGF) that down-weights species distant from the query:

```
WGF(col) = Σ_i w_i × gap_i  /  Σ_i w_i
where  w_i = sqrt(exp(−d_i²) × 1/conn_i)
```

`apply_wgf_correction.py` then applies a sigmoid correction to the raw PHACTn scores:

```
PHACTn_final(S, gf) = S + (1 − S) × [σ((gf − t) / s) − σ(−t / s)]
# S is the normalized tolerability score from Step 5; σ is the logistic sigmoid
```

Positions with WGF above the threshold (default `0.3`) receive a score pushed toward `1.0` (high tolerance). See [WGF Sigmoid Correction Parameters](#wgf-sigmoid-correction-parameters) for tuning options.

---

## Detailed Model Parameters

### ASR Substitution Model

The nucleotide ancestral reconstruction (Step 2) uses a custom IQ-TREE2 model defined in `scripts/notr_model.txt`:

```
1
1 1
1 1 1

0.25 0.25 0.25 0.25
```

This specifies a **model with equal substitution rates and equal base frequencies**, equivalent to the Jukes-Cantor (JC69) model:

| Rate | Substitution pair | Value |
|---|---|---|
| r(A↔C) | A ↔ C | 1 |
| r(A↔G) | A ↔ G | 1 |
| r(C↔G) | C ↔ G | 1 |
| r(A↔T) | A ↔ T | 1 |
| r(C↔T) | C ↔ T | 1 |
| r(G↔T) | G ↔ T | 1 |

Base frequencies: π(A) = π(C) = π(G) = π(T) = 0.25

This fixed, parameter-free model is intentional: it avoids overfitting when estimating ancestral states across a highly heterogeneous multi-species alignment and ensures that scoring differences reflect genuine conservation signal rather than model artefacts. The IQ-TREE2 call uses `-te` (fixed topology) and only re-optimizes branch lengths.

For gap evolution (Step 3), IQ-TREE2 uses `-m JC2` — the two-state Jukes-Cantor model (equal rates of gap gain and loss). Branch lengths are fixed from the nucleotide tree (`-blfix`) to keep both reconstructions on the same phylogenetic scale.

Both IQ-TREE2 runs use a fixed random seed to ensure bit-reproducible ancestral state estimates across reruns.

### Phylogenetic Distance-Weighting Schemes

The `weights` config key selects how each species and ancestral node is weighted when aggregating probability differences across the tree. The schemes use these distance measures computed from the reconstructed tree:

- **`d`** — total branch-length distance from the query (human) leaf
- **`conn`** — number of nodes (edges) separating the species from the query leaf (topological distance)

| `pattern` key | Weight formula | Behaviour |
|---|---|---|
|`CountNodes_4` *(default)* | `w = exp(−(sqrt(d × conn))²)` | Joint decay over the product of distance and depth |
| `CountNodes_3` | `w = sqrt(exp(−d²) × 1/conn)` | Geometric mean of Gaussian decay and inverse topological depth |
| `CountNodes_1` | `w = (exp(−d²) + 1/conn) / 2` | Arithmetic mean of the two components |
| `CountNodes_2` | `w = (exp(−d²) + exp(−conn²)) / 2` | Both components Gaussian-decayed | 
| `mean` | `w = exp(−d² / μ²)` where μ = mean(all d) | Gaussian with data-driven bandwidth |
| `median` | `w = exp(−d² / m²)` where m = median(all d) | Gaussian with robust bandwidth |
| Numeric (e.g. `0.5`) | `w = exp(−d² / param²)` | Gaussian with fixed bandwidth |
| `0` | `w = 1 / (d / min_d + 1)` | Inverse-distance, normalized to closest leaf |
| `0_MinNode_Mix` | `w = sqrt(w_inv × w_gauss)` | Hybrid: geometric mean of inverse and Gaussian weights |
| `X` | `w = exp(−d²) / 2`, human leaf fixed to 1 | Gaussian, with query leaf contribution always maximal |

`CountNodes_4, 0.5, 0.1` is recommended for most use cases as it performed best in validation benchmarks.

### Normalization Modes

| Mode | Config key | Formula |
|---|---|---|
| **Node Normalization** | `NN` | `score_wl = raw / (N_nodes + N_leaves)` |
| **Frequency Normalization** | `FN` | Score divided by the observed frequency of the query nucleotide across the MSA column |

Both modes produce `_wl_` (with-leaf) and `_wol_` (without-leaf) score variants.

### WGF Sigmoid Correction Parameters

| Parameter | Config key | Default | Effect |
|---|---|---|---|
| Gap frequency threshold | `threshold` | `0.3` | WGF value at which the correction begins to activate; positions below this are minimally affected |
| Slope (steepness) | `slope` | `0.05` | Controls how sharply the correction rises around the threshold; smaller values = more abrupt transition |
| Log-transform epsilon | `epsilon` | `1e-10` | Regularization constant added before log-transforming raw scores to prevent log(0) |

To disable WGF correction entirely, set `threshold: 1.0` (correction never activates) or `slope: 0.0` (flat correction).

---

## Installation

### Prerequisites

- [Conda](https://docs.conda.io/)
- [Snakemake](https://snakemake.readthedocs.io/)
- A SLURM cluster and [snakemake-executor-plugin-cluster-generic package](https://pypi.org/project/snakemake-executor-plugin-cluster-generic/) (optional, for HPC execution)


**Clone the repository**

```bash
git clone https://github.com/CompGenomeLab/PHACTn.git
cd PHACTn
```


---

## Configuration

Edit `config/config.yaml` before running:

```yaml
# Path to the Snakemake working directory
workdir: /path/to/PHACTn/workflow

# File listing genomic region IDs to process (one per line)
query_ids_file: /path/to/query_ids.txt

# Result directory to save scores
result_dirname: "/path/to/results" # saved under {query_id} subdirectory

# MSA file pattern — {query_id} is substituted per region
msa_file_pattern: /path/to/alignments/{query_id}.fasta

# Reference phylogenetic tree (Newick format, all species)
# Use a single shared tree, or a per-region tree by including {query_id}:
#   tree_file_path: /path/to/trees/{query_id}.nwk
tree_file_path: /path/to/species_tree.nwk

# Identifier substring for the query species in the alignment
query_species: "hg38"

# Normalization modes to run
nt_norms:
  - "NN"
  - "FN"

# Distance-weighting scheme(s) to apply
pattern: ["CountNodes_4"]

# WGF correction parameters
threshold: 0.3    # Gap frequency above which the correction activates
slope: 0.05       # Sigmoid steepness
epsilon: 1e-10    # Score log-transform regularization
```

For HPC/SLURM execution, adjust `config/hpc/config.yaml` (SLURM account, partition, memory, and time limits).

---

## First-Time Setup

### 1. Prepare input data

**a) Multi-species alignment (MSA)**

PHACTn accepts any multi-FASTA alignment — whole-genome, targeted loci, or custom — as long as sequence IDs match the tree leaves. Two common approaches:

**Option 1 — Download a pre-built whole-genome alignment (WGA)**

Fetch a ready-made alignment for a specific genomic window from UCSC. For example, download MAF (multiple alignment file) chunks from the [UCSC 470-way track](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz470way/) and convert to per-region FASTA with `maf_view` (from the PHAST package) or a custom script:

```bash
msa_view species_chr1.maf \
    --refseq chr1.fa \
    --refidx 1 \
    --start 68862291 \
    --end 68872290 > chr1_68862291-68872290.fasta
```

**Option 2 — Build a custom MSA from BLAST results**

Retrieve homologous sequences across species, then align:

```bash
# 1. Retrieve homologs
blastn -query region.fasta -db nt -out hits.fasta -outfmt 6

# 2. Align
mafft --auto hits.fasta > chr1_68862291-68872290.fasta
```

Place each region's alignment at the path matched by `msa_file_pattern` in `config.yaml`.

**b) Reference phylogenetic tree**

The tree must be in Newick format with leaf labels matching the MSA sequence IDs. Two options:

- **WGA**: use the pre-built species tree from the alignment source (e.g., [UCSC 470-way tree](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz470way/hg38.470way.scientificNames.nh)).
- **Custom MSA**: infer a maximum-likelihood tree with IQ-TREE2 directly from the alignment:

```bash
iqtree2 -s alignment.fasta -m GTR+G -T AUTO --prefix species_tree
# produces species_tree.treefile → rename to species_tree.nwk
```

The tree may be rooted; `unroot_tree.R` handles unrooting internally per region.

### 2. Create the query IDs file

Create a plain-text file listing one ID per line. Each ID is substituted into both `msa_file_pattern` and `tree_file_path`:

```yaml
msa_file_pattern: "/path/to/alignments/{query_id}.fasta"
tree_file_path:   "/path/to/trees/{query_id}.nwk"
```

```
chr1_68862291-68872290   →  alignments/chr1_68862291-68872290.fasta  +  trees/chr1_68862291-68872290.nwk
BRCA1                    →  alignments/BRCA1.fasta                   +  trees/BRCA1.nwk
region_001               →  alignments/region_001.fasta              +  trees/region_001.nwk
```

Save this file, e.g. as `query_ids.txt`.

### 3. Update `config/config.yaml`

Replace placeholder paths with your actual locations:

```yaml
workdir: /absolute/path/to/PHACTn/workflow
query_ids_file: /absolute/path/to/config/query_ids.txt
msa_file_pattern: /absolute/path/to/alignments/{query_id}.fasta
tree_file_path: /absolute/path/to/species_tree.nwk
query_species: "hg38"  # Must match the query species ID in the FASTA headers
```

### 4. Do a dry run

```bash
cd /absolute/path/to/PHACTn/workflow
snakemake --cores 1 --use-conda -n
```
If a problem occurs with mamba, use:
```bash
snakemake --cores 1 --use-conda --conda-frontend conda -n
```

Review the printed job list — you should see one job per rule per query region. If Snakemake reports errors about missing input files, double-check your `msa_file_pattern` and `tree_file_path`.

### 5. Run a smoke test

Before submitting the full dataset, test with one region locally:

```bash
# Edit config/test.txt to contain just one query ID, then:
snakemake --cores 8 --use-conda
```

### 6. Verify the output

After a successful run, confirm the final score file exists and is non-empty:

```bash
ls -lh /path/to/results/<query_id>/5_PHACTn_NN/<query_id>_wl_param_CountNodes_4.csv
head /path/to/results/<query_id>/5_PHACTn_NN/<query_id>_wl_param_CountNodes_4.csv
```

The output CSV should have a `Pos/NT` column followed by `A`, `T`, `G`, `C` columns with numeric scores between 0 and 1.

### 7. Scale up to the full dataset (HPC)

Once the smoke test passes, update `query_ids_file` to your full list and submit via SLURM:

```bash
snakemake --profile ../config/hpc --use-conda
```

Monitor job status with `squeue -u $USER`.

---

## Usage Summary

### Local execution

```bash
cd workflow
snakemake --cores 16 --use-conda
```

### HPC / SLURM execution

```bash
cd workflow
snakemake --profile ../config/hpc --use-conda
```

The HPC profile submits each rule as a separate SLURM job (`sbatch`) with per-rule CPU and time allocations.

### Dry run

```bash
snakemake --cores 1 --use-conda -n
```

### Run a specific rule

```bash
snakemake --cores 4 --use-conda results/sample/chr1_68862291-68872290/2_iqtree_ancestral/chr1_68862291-68872290.state.gz
```

---

## Output Structure

For each genomic region `{query_id}`, PHACTn produces the following directory structure under `results/`:

```
results/
└── {query_id}/
    ├── 1_preprocessed/
    │   ├── block-{query_id}_noGapped.fasta      # Filtered MSA
    │   ├── prunedtree_{query_id}.nwk             # Pruned Newick tree
    │   ├── prunedtree_{query_id}.nwk_unrooted    # Unrooted tree for IQ-TREE2
    │   └── {query_id}_WGF.tsv                    # Weighted gap frequencies
    ├── 2_iqtree_ancestral/
    │   ├── {query_id}.state.gz                   # Nucleotide ASR posteriors
    │   ├── {query_id}.treefile                   # IQ-TREE2 annotated tree
    │   └── {query_id}_gapAware_probabilities.tsv # Gap-corrected posteriors
    ├── 3_binary_iqtree_ancestral/
    │   ├── {query_id}.state.gz                   # Binary (gap) ASR posteriors
    │   └── {query_id}.treefile
    ├── 4_gapAware_scores_{NN|FN}/
    │   ├── {query_id}_wl_param_CountNodes_4.csv  # Scores with human leaf
    │   └── {query_id}_wol_param_CountNodes_4.csv # Scores without human leaf
    └── 5_PHACTn_{NN|FN}/
        └── {query_id}_wl_param_CountNodes_4.csv  # Final PHACTn scores
```

The final score files contain one row per alignment position with columns `Pos/NT`, `A`, `T`, `G`, `C` — the tolerance score for each possible nucleotide at that position (higher = more tolerated / less conserved).

---

## Technical Stack

| Component | Tool / Library | Version |
|---|---|---|
| Workflow management | Snakemake | 8.20 |
| Ancestral reconstruction | IQ-TREE2 | 2.3.6 |
| Phylogenetic tree manipulation | ETE3, ape (R) | 3.1 / 5.8 |
| MSA processing | BioPython | 1.84 |
| Numerical computing | NumPy, Pandas | 2.1 / 2.x |
| Score computation | R (bio3d, tidytree, dplyr) | 4.4.1 |
| Environment management | Conda / conda-forge | 24.9 |
| HPC job scheduling | SLURM (via cluster-generic) | — |
| Language runtimes | Python 3.11, R 4.4 | — |

---

## SLURM Resource Allocation

Default per-rule CPU and time allocations (defined in `config/hpc/config.yaml`):

| Resource | Default | Notes |
|---|---|---|
| CPUs per job | 4 (preprocessing, scoring) / 8 (IQ-TREE2) | IQ-TREE2 benefits from 8 threads for large alignments |
| Memory per CPU | 6000 MB | Increase for alignments with >500 species |
| Wall time | 9600 minutes | Conservative; most regions finish in <30 minutes |
| Max concurrent jobs | 100 | Adjust with `jobs:` in the HPC config |

---

## Citing This Work
