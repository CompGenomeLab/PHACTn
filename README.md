# PHACTn — Phylogeny-Aware Computing of Tolerance for Single Nucleotide Variants

PHACTn scores every possible single-nucleotide substitution at every position of a genome from a multi-species alignment and its species tree. For each position it reconstructs the ancestral nucleotides and the ancestral presence or absence of sequence (gaps) along the tree, sums the increases in the probability of the alternative nucleotide along the branches of the tree, weighting each branch by its phylogenetic distance to the query species, and corrects the result for alignment gaps. The output is a **tolerance score in [0, 1]: high = tolerated, low = deleterious**.

The framework extends [PHACT](https://doi.org/10.1093/molbev/msac114) (Kuru et al., 2022), which scores missense variants from protein alignments, to nucleotides in coding and non-coding regions, with gap-aware ancestral reconstruction and a weighted gap-frequency correction.

* [How a position is scored](#how-a-position-is-scored)
* [Installation](#installation)
* [Quick start: human example](#quick-start-human-example)
* [Inputs](#inputs) · [Outputs](#outputs) · [Scoring variants](#scoring-variants)
* [Non-human species: mouse example](#non-human-species-mouse-example)
* [Computational requirements](#computational-requirements)
* [Running on a cluster](#running-on-a-cluster)
* [Model details](#model-details) · [Tested software versions](#tested-software-versions)
* [Benchmark notebooks and scoring scripts](#benchmark-notebooks-and-scoring-scripts)
* [Citation](#citation) · [License](#license)

---

## How a position is scored

The genome is processed in **blocks** (one FASTA alignment each). Every block goes through the same steps (Snakemake rule names in brackets):

```
block alignment (FASTA) + species tree (Newick)
        │
 1  remove all-gap / all-N sequences, prune and unroot the tree           [process_msa, unroot_pruned]
        │
        ├── 2  nucleotide ancestral reconstruction, IQ-TREE 2 (-asr)       [iqtree_ancestral]
        │          fixed topology, equal-rates model (scripts/notr_model.txt)
        │
        ├── 3  gap/non-gap (0/1) ancestral reconstruction, IQ-TREE 2       [binary_msa, binary_asr]
        │          JC2 model, branch lengths fixed from step 2
        │
 4  gap-aware phylogenetic score x (C++)                                   [gap_aware_scores]
        p_nt(node) = p_nt(step 2) × (1 − p_gap(step 3))
        x = Σ over branches of w · max(0, p_alt(node farther from the query) − p_alt(node closer)),
            w = exp(−d · c)  (d: branch-length distance to the query, c: internal nodes on the path;
            "CountNodes_4"), divided by the number of species carrying the query nucleotide ("FN")
        │
 5  weighted gap frequency WGF of the position (species present in the block)   [calculate_wgf]
        │
 6  final score                                                            [block_info, compute_phactn]
        tolerance = min(1, 1 − ln(x + ε) / ln ε),            ε = 1e−10
        WGF_full = 1 − (1 − WGF) · n_block / n_total
        PHACTn   = tolerance + (1 − tolerance) · WGF_full
```

* **tolerance** puts x on a logarithmic tolerance scale: tolerance = 0 for x ≤ ε (alternative nucleotide never gained), tolerance = 1 for x ≥ 1, and e.g. tolerance = 0.4 for x = 10⁻⁶.
* **WGF** is the fraction of the species present in the block that have a gap at the position, weighted by their closeness to the query (`scripts/weighted_gf.py`).
* **WGF_full** also counts the species that are absent from the whole block as gaps: n_block = species present in the block (query included) = leaves of the pruned tree of the block, n_total = species in the analysis = leaves of `tree_file` (e.g. 470).
* **PHACTn** moves tolerance towards 1 in proportion to the gaps: a position that most species do not align is not called deleterious just because the alternative nucleotide was never observed. Nothing in the formula is fitted to labelled variants.

---

## Installation

```bash
git clone https://github.com/CompGenomeLab/PHACTn.git
cd PHACTn
conda env create -f environment.yml      # Snakemake, IQ-TREE 2.3.6, Python, R + ape, C++ compiler
conda activate phactn
```

The C++ scorer is compiled automatically on the first run (`bin/computescores_FN_gapaware`). Alternatively, install only Snakemake and let it build the per-rule environments in `workflow/envs/` with `--use-conda`.

---

## Quick start: human example

`examples/human/` holds one 10-kb block of the UCSC hg38 470-way alignment around *HBB* (`data/HBB.fasta.gz`), the 470-species tree, and 198 example SNVs in this block (`variants.tsv`). `blocks.tsv` records where the block lies in the genome:

```
block   chrom   start
HBB     chr11   5220001
```

```bash
# 1. score every position of the block (~20 s on 8 cores)
snakemake -s workflow/Snakefile --configfile examples/human/config.yaml --cores 8

# 2. look up the variants
python workflow/scripts/score_variants.py --results results/human --blocks examples/human/blocks.tsv \
    --variants examples/human/variants.tsv --output results/human_variants_scored.tsv

# 3. compare with the expected output
python examples/check_example.py results/human_variants_scored.tsv examples/human/expected/variants_scored.tsv
```

Part of the output (`results/human_variants_scored.tsv`):

| chrom | pos | ref | alt | strand | n_block | x | S | WGF | WGF_full | PHACTn | prediction |
|---|---|---|---|---|---|---|---|---|---|---|---|
| chr11 | 5220052 | G | C | + | 462 | 8.69e−06 | 0.494 | 0.962 | 0.963 | 0.981 | tolerated |
| chr11 | 5227071 | T | G | + | 462 | 7.91e−07 | 0.390 | 0.032 | 0.049 | 0.420 | deleterious |




---

## Inputs

| Input | Format | Config key |
|---|---|---|
| Block alignments | One FASTA per block, named `<query_id>.fasta` (or `.fasta.gz`). All sequences have the same length; the query sequence has **no gap columns**, so column *k* is the *k*-th base of the query sequence. Gaps are `-`; `N` and other characters are treated as missing. | `msa_file_pattern` (contains `{query_id}`) |
| Block ids | Text file, one id per line. Any name works (e.g. `BRCA1`, `region_001`); it fills `{query_id}` in `msa_file_pattern` and names the result folder. | `query_ids_file` |
| Species tree | Newick with branch lengths; leaf labels = FASTA sequence names. Species missing from a block are pruned automatically. | `tree_file` |
| Query species | Name (or a unique part of it) of the query sequence in the FASTA and the tree, e.g. `hg38`, `mm39`. | `query_species` |

**Making blocks from your own alignment.** Remove the columns where the query has a gap and cut the alignment into blocks (we used blocks of at most 10 kb, split at runs of `N`); UCSC Multiz alignments (MAF) can first be converted to FASTA with `msa_view` from PHAST. Each block needs at least 3 sequences; the paper evaluated only blocks with at least 10. If there is no species tree, one can be inferred first, e.g. `iqtree2 -s alignment.fasta -m GTR+G -T AUTO`.

Other settings (`config/config.yaml`): `results_dir`, `logs_dir`, `nt_norms` (`FN` = PHACTn; `NN` also possible), `pattern` (weight kernel, `CountNodes_4` = PHACTn), `epsilon`, IQ-TREE model/seed/threads, and `keep_intermediate`. Keys in the file given with `--configfile` override the defaults.

---

## Outputs

```
results/<query_id>/
├── 1_preprocessed/
│   ├── block-<query_id>_noGapped.fasta         alignment without all-gap sequences
│   ├── prunedtree_<query_id>.nwk[_unrooted]    tree pruned to those species
│   ├── <query_id>.fasta_Binary                 0/1 gap alignment            (intermediate)
│   ├── <query_id>_WGF.tsv                      pos, wgf
│   └── <query_id>_block_info.tsv               query_id, n_block, n_total
├── 2_iqtree_ancestral/                         nucleotide ASR: <query_id>.treefile, .state.gz (intermediate), IQ-TREE logs
├── 3_binary_iqtree_ancestral/                  gap ASR:        <query_id>.treefile, .state.gz (intermediate), IQ-TREE logs
├── 4_gapAware_scores_FN/
│   ├── <query_id>_wl_param_CountNodes_4.csv    x (with leaves; used by PHACTn)
│   └── <query_id>_wol_param_CountNodes_4.csv   x from ancestral nodes only
└── 5_PHACTn_FN/
    └── <query_id>_wl_param_CountNodes_4.csv    final PHACTn scores
```

The final file has one row per block position and one column per alternative nucleotide:

```
Pos/NT,A,T,G,C
1,0.9906021499310758,0.9963784311890753,0.9727500421460037,0.9727500421460037
2,0.9680276005805155,0.9950908297675949,0.9777250295933093,0.9883283349000935
...
```

Row `Pos/NT` = *k* is the *k*-th base of the query sequence in the block.

With `keep_intermediate: false` the files marked *intermediate* (about 45 of the ~53 MB per 470-way block) are deleted once they are no longer needed.

**Interpreting the score.** PHACTn is a tolerance: low values are deleterious. For the human 470-way alignment, the cut-off **0.5466** (deleterious if PHACTn ≤ 0.5466) maximises the harmonic mean of sensitivity and specificity on the paper's ClinVar/gnomAD benchmark (1:9 draws matched on VEP consequence). Blocks with fewer than 10 species were not evaluated in the paper.

---

## Scoring variants

The workflow scores every possible substitution in each block. To get the scores of specific variants, run `score_variants.py` with two small tables.

**`blocks.tsv`: where each block lies in the genome.** One row per block: the block id (as in `query_ids_file`), the chromosome, and the genomic position of the block's first base (1-based, as in `variants.tsv`).

```
block   chrom   start
HBB     chr11   5220001
```

**`variants.tsv`: the variants to score.** One row per variant, with five required columns:

* `chrom`, `pos`: the 1-based genomic position on the query genome, as in a VCF;
* `ref`, `alt`: the reference and alternative nucleotide;
* `strand`: `+` if `ref` and `alt` are given on the forward strand of the query genome (as in a VCF), `-` if they are given on the reverse strand (e.g. in gene orientation for a minus-strand gene such as *HBB*). `-` alleles are complemented before the lookup; `pos` is always the genomic position.

Any other columns (e.g. gene name, your own notes) are kept and appear in the output next to the scores. The last two rows below are the same variant, written on the two strands:

```
chrom   pos       ref   alt   strand
chr11   5220052   G     C     +
chr11   5227071   T     G     +
chr11   5227071   A     C     -
```

**Run** (`--results` is the `results_dir` of the workflow run, `--query` the name of the query sequence):

```bash
python workflow/scripts/score_variants.py --results results/human --blocks blocks.tsv \
    --variants variants.tsv --query hg38 --output scored.tsv
```

**Output**, one row per variant (values rounded here):

```
chrom  pos      ref  alt  strand  block  block_pos  query_base  n_block  n_total  x          S       WGF     WGF_full  PHACTn  prediction   status
chr11  5220052  G    C    +       HBB    52         G           462      470      8.690e-06  0.4939  0.9619  0.9626    0.9811  tolerated    ok
chr11  5227071  T    G    +       HBB    7071       T           462      470      7.906e-07  0.3898  0.0322  0.0487    0.4195  deleterious  ok
chr11  5227071  A    C    -       HBB    7071       A           462      470      7.906e-07  0.3898  0.0322  0.0487    0.4195  deleterious  ok
```

| Column | Meaning |
|---|---|
| `block`, `block_pos` | the block that contains the variant, and the variant's position in it |
| `query_base` | the reference base at that position, on the strand of the variant (must equal `ref`) |
| `n_block`, `n_total` | species present in the block (leaves of its pruned tree), and species in `tree_file` |
| `x`, `S`, `WGF`, `WGF_full` | the parts of the score (see [How a position is scored](#how-a-position-is-scored)) |
| `PHACTn` | the final score, from 0 to 1: low = deleterious, high = tolerated |
| `prediction` | `deleterious` if PHACTn ≤ 0.5466 (human 470-way cut-off; change it with `--cutoff`), else `tolerated` |
| `status` | whether the variant could be scored (below) |

`status` is one of:

* `ok`: scored.
* `low_depth`: scored, but the block has fewer than 10 sequences (change with `--min_sequences`).
* `ref_mismatch`: not scored, because `ref` differs from the genome; check the genome build, the coordinates and the strand.
* `alt_invalid`: not scored, because `alt` is not A, C, G or T, or equals `ref`.
* `not_in_results`: not scored, because no block in `blocks.tsv` contains the position.

**Every substitution of a region.** Replace `--variants variants.tsv` with `--all_snvs` to list all three possible substitutions at every position of the blocks in `blocks.tsv` (30,000 rows per 10-kb block).

---

## Non-human species: mouse example

Any species that is the reference of a Multiz alignment, or of an alignment you build, can be scored the same way. `examples/mouse/` holds one 10-kb block of the UCSC mm39 35-way alignment around the mouse *Hbb-bs* (β-globin) gene (`data/Hbb-bs.fasta.gz`), the 35-species tree, and 7 example SNVs in this block (`variants.tsv`). `blocks.tsv` records where the block lies in the genome:

```
block    chrom   start
Hbb-bs   chr7    103470001
```

```bash
# 1. score every position of the block (a few seconds)
snakemake -s workflow/Snakefile --configfile examples/mouse/config.yaml --cores 8

# 2. look up the variants
python workflow/scripts/score_variants.py --results results/mouse --blocks examples/mouse/blocks.tsv --query mm39 \
    --variants examples/mouse/variants.tsv --output results/mouse_variants_scored.tsv

# 3. compare with the expected output
python examples/check_example.py results/mouse_variants_scored.tsv examples/mouse/expected/variants_scored.tsv
```

Output (`results/mouse_variants_scored.tsv`, values rounded):

| chrom | pos | ref | alt | strand | n_block | x | S | WGF | WGF_full | PHACTn |
|---|---|---|---|---|---|---|---|---|---|---|
| chr7 | 103477082 | T | C | + | 34 | 4.45e−06 | 0.465 | 0.104 | 0.129 | 0.534 |
| chr7 | 103476990 | C | T | + | 34 | 4.45e−06 | 0.465 | 0.104 | 0.129 | 0.534 |
| chr7 | 103476701 | C | T | + | 34 | 1.22e−04 | 0.609 | 0.082 | 0.108 | 0.651 |
| chr7 | 103476700 | A | G | + | 34 | 3.48e−03 | 0.754 | 0.082 | 0.108 | 0.781 |
| chr7 | 103476400 | A | G | + | 34 | 3.29e−03 | 0.752 | 0.853 | 0.857 | 0.965 |
| chr7 | 103475800 | T | C | + | 34 | 1.07e−05 | 0.503 | 0.194 | 0.217 | 0.611 |
| chr7 | 103472000 | T | C | + | 34 | 5.28e−05 | 0.572 | 0.748 | 0.755 | 0.895 |

The absolute scale depends on the alignment (number of species, branch lengths): no substitution in this 35-way block scores below 0.49, whereas the human 470-way example goes down to 0.26. **Use the human cut-off only for the 470-way alignment**; for other alignments rank the variants or recalibrate the cut-off with labelled variants of that species.

---

## Computational requirements

Measured on an AMD EPYC 9745 node (IQ-TREE uses 8 threads, the other steps 1):

| Run | Species in block | Time (sum of steps) | CPU time | Peak memory | Disk (all / without intermediates) |
|---|---|---|---|---|---|
| Human example (*HBB*, 470-way) | 462 | 18 s | 40 s | 0.18 GB | 54 MB / 8 MB |
| 11 random human blocks (470-way), median [range] | 459 [239–469] | 18 s [10–20] | 40 s [26–48] | 0.20 GB [0.09–0.22] | 53 MB [26–58] / 8 MB [6–8] |
| Mouse example (*Hbb-bs*, 35-way) | 34 | 2 s | 4 s | 0.08 GB | 6 MB / 3 MB |

Every step was timed with GNU `time` (wall time, user + system CPU time, peak memory of the largest process), in the environment of `environment.yml`; the per-step values of the two examples are in `examples/*/expected/benchmark.tsv`. A complete `snakemake` call, including start-up and compiling the scorer, took 20 s (human) and 5 s (mouse) with `--cores 8`. 

IQ-TREE ancestral reconstruction is the slowest step (≈ 9 s and ≈ 31 CPU-s per 470-way block). Run time grows with the number of species and does not depend on the number of variants, since every position and nucleotide of a block is scored at once.

**A typical analysis** — a few genes or regions of interest, i.e. tens of blocks — takes minutes on one machine: the 11 random blocks above ran in 41 s with `--cores 32`. **The whole human genome** (294,250 blocks of the 470-way alignment; median of the 11 blocks above × 294,250) needs about 3,300 CPU hours (about 4.3 days on 32 cores, or 13 hours on 256 cores of a cluster), about 0.2 GB of memory per job, and about 2.3 TB of disk with `keep_intermediate: false` (15 TB with all intermediate files; 0.23 TB for the final score files alone).

---

## Running on a cluster

```bash
pip install snakemake-executor-plugin-slurm
# set slurm_account and slurm_partition in config/slurm/config.yaml
snakemake -s workflow/Snakefile --configfile <config.yaml> --profile config/slurm
```

Each rule of each block is one job (≤ 2 GB, ≤ 1 h). For genome-wide runs, use `keep_intermediate: false` and split the block list into batches of a few thousand ids to keep the Snakemake DAG small.

---

## Model details

**Nucleotide ASR** (`scripts/notr_model.txt`): equal substitution rates and equal base frequencies (JC69-equivalent), fixed tree topology (`-te`), branch lengths re-estimated, seed 777. **Gap ASR**: two-state `JC2` model on the 0/1 alignment, branch lengths fixed from the nucleotide tree (`-blfix`), so both reconstructions share one tree.

**Weights** (`pattern`). PHACTn uses `CountNodes_4`, w = exp(−d·c), where d is the branch-length distance from the query leaf and c the number of internal nodes on the path from the query (for a leaf, that of its parent). Other kernels can be selected for comparison: a number σ (e.g. `0.1`, `0.5`; w = exp(−d²/σ²)), `CountNodes_1/2/3`, `mean`, `median`, `0`, `0_MinNode_Mix` (see `weightFnc` in `scripts/phactn_score_gapaware.cpp`).

**Normalisation** (`nt_norms`). `FN` (PHACTn) divides the weighted sum by the number of species that carry the query nucleotide at the position; `NN` divides by the number of nodes plus leaves.

**WGF** (`scripts/weighted_gf.py`): WGF = Σᵢ wᵢ·gapᵢ / Σᵢ wᵢ over the non-query leaves present in the block, with wᵢ = √(exp(−dᵢ²) / cᵢ) (dᵢ: distance to the query, cᵢ = max(edges − 1, 1)).

---

## Tested software versions

| Component | Versions tested |
|---|---|
| Snakemake | 9.20, 9.27 |
| IQ-TREE | 2.3.6 |
| Python / NumPy / pandas / Biopython / ete3 | 3.12 / 1.26, 2.5 / 3.0, 3.1 / 1.87, 1.88 / 3.1.3 |
| R / ape | 4.4 / 5.8 |
| C++ compiler | g++ 13 and 15 (C++17) with zlib |

---

## Benchmark notebooks and scoring scripts

The Jupyter notebooks in [`evaluation/`](evaluation/) reproduce the benchmark results in the paper. They cover the full ClinVar–gnomAD set, the two 1:9 matching designs (10 disjoint draws each), hard cases on which other tools disagree, and the TraitGym Mendelian and complex-trait sets. They also examine how performance changes after excluding benign variants whose alternative allele is absent from well-aligned positions. Each notebook includes saved outputs so you can read the results without running it. [`evaluation/README.md`](evaluation/README.md) lists the input data, run order, and figures and tables each notebook produces.

The scripts in [`evaluation/benchmark_tools/`](evaluation/benchmark_tools/) show how we calculated zero-shot variant effect scores for six genomic language models (HyenaDNA, Nucleotide Transformer v3, DNABERT-2, Evo 2, PhyloGPN and AIDO.DNA). The [scoring guide](evaluation/benchmark_tools/README.md) describes the inputs, commands and scoring method for each model.

---

## Citation

If you use PHACTn, please cite:

Yildirim C, Kuru N, Adebali O. PHACTn enables training-free, context-independent inference of nucleotide variant tolerance across the genome. *bioRxiv* (2026). https://doi.org/10.64898/2026.09.08.750126

```bibtex
@article{yildirim2026phactn,
  title   = {PHACTn enables training-free, context-independent inference of nucleotide variant tolerance across the genome},
  author  = {Yildirim, Ceren and Kuru, Nurdan and Adebali, Og{\"u}n},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.09.08.750126},
  url     = {https://doi.org/10.64898/2026.09.08.750126}
}
```

---


## License

Unless otherwise noted, the PHACTn code in this repository, and the original PHACTn scores and accompanying documentation in the [Zenodo dataset](https://doi.org/10.5281/zenodo.25458419), are licensed under the [Creative Commons Attribution-NonCommercial 4.0 International License](https://creativecommons.org/licenses/by-nc/4.0/) (CC BY-NC 4.0). See [LICENSE](LICENSE).
 
Third-party data and comparator scores retain their own terms. The Nucleotide Transformer (NTv3) and AIDO.DNA scores have separate restrictions on commercial use and model training. AIDO.DNA scores: Powered by GenBio AI. See the dataset's `NOTICE.txt` for details.
