# Benchmark notebooks

The six notebooks reproduce the analyses for Figures 2–5, Supplementary Figures S1–S12 and S15–S18, and Supplementary Tables S1–S6 of the PHACTn paper. Each notebook includes saved outputs. Running the notebooks generates the complete tables and individual figure files.

The [four input files](#input-data) contain GRCh38 single-nucleotide variants, labels and precomputed scores. Both ClinVar–gnomAD (CG) files include the most severe VEP consequence and a coding, splicing or non-coding stratum. The matched CG file also contains the preselected 1:9 draws. TraitGym supplies its own consequence classes and match groups.

---

## Notebooks

| Notebook | What it does | Paper |
|---|---|---|
| [1_full_set_performance](1_full_set_performance.ipynb) | Checks the PHACTn formula and evaluates FN and NN before and after gap correction on the full CG set and its strata. Compares PHACTn with single-column alignment statistics. | Fig. 2a, 2b and S1, Table S1 |
| [2_downsampled_performance](2_downsampled_performance.ipynb) | Checks the ten 1:9 draws in each design. Reports AUROC, AUPRC, MCC and F1, with paired t-tests across draws and Holm correction across 15 comparators. | Fig. 3, S2, S15 and S16, Tables S2–S5 |
| [3_hard_case_performance](3_hard_case_performance.ipynb) | Compares PHACTn with 14 tools on variants called pathogenic by 3–5 of eight voters. PHACTn does not vote. HyenaDNA is excluded. Includes leave-one-voter-out tests and the filter in notebook 4. | Fig. 4a, 4b, S3–S5 and S12 |
| [4_filtered_performance](4_filtered_performance.ipynb) | Repeats the comparisons in notebook 2 after removing labelled benign variants with no observed ALT allele and a within-block gap frequency below 0.1. This is a label-dependent diagnostic. | Fig. S7–S11, Table S6 |
| [5_traitgym](5_traitgym.ipynb) | Evaluates the TraitGym Mendelian set overall and in pairwise comparisons. Uses 10,000 cluster bootstrap replicates for confidence intervals and paired tests. | Fig. 5 and S17 |
| [5_traitgym_complex](5_traitgym_complex.ipynb) | Applies the same analysis to the TraitGym complex-trait set. | Fig. S6 and S18 |

Figure files (PDF, PNG, SVG), tables (TSV) and LaTeX tables are written to `results/<notebook>/` (e.g. `results/2_downsampled_performance/B_phactn_vs_tools_downsampled.pdf` is Fig. 3 and `results/2_downsampled_performance/tables/tab_MCC_downsampled.tex` is Table S2). Figures 2 and 4 are assembled from separate notebook panels.

Figure 1 (schematic), Figure 6, Supplementary Figures S13–S14 and Supplementary Tables S7–S8 are not
made by these notebooks.

### Run order

```
1_full_set_performance            (independent)

2_downsampled_performance ──► 3_hard_case_performance
                          ├─► 4_filtered_performance
                          ├─► 5_traitgym
                          └─► 5_traitgym_complex
```

| Notebook | Reads |
|---|---|
| `1` | `data/PHACTn_fullbenchmark.parquet` |
| `2` | `data/PHACTn_fullbenchmark.parquet` (all CG variants: genome groups and units of the draws), `data/CG_set_all_tools_benchmark.parquet` (the draws with all scores) |
| `3`, `4` | `data/CG_set_all_tools_benchmark.parquet`; the leave-one-draw-out thresholds, per-draw metrics and (`4`) paired tests of `2` (`results/2_downsampled_performance/`) |
| `5_traitgym`, `5_traitgym_complex` | `data/traitgym_mendelian_all_tools_benchmark.parquet` or `data/traitgym_complex_all_tools_benchmark.parquet`; the YAML file from `2` to check score directions only |



---

## Input data

Place the four Parquet files from the PHACTn benchmark dataset in `evaluation/data/`. The benchmark files are separate from the code repository and can be found in [Zenodo](https://zenodo.org/records/25458419) (10.5281/zenodo.25458419). 

Run the notebooks from `evaluation/`. They read from `data/` and write to `results/` by default. To use other locations, set `DATA_DIR` and `RESULTS_DIR` in each notebook’s setup cell. Use the same `RESULTS_DIR` for notebook 2 and the notebooks that read its results.

```
data/
├── PHACTn_fullbenchmark.parquet                    632 MB   7,489,212 rows
├── CG_set_all_tools_benchmark.parquet               96 MB   1,552,440 rows
├── traitgym_mendelian_all_tools_benchmark.parquet  < 1 MB       3,380 rows
└── traitgym_complex_all_tools_benchmark.parquet      1 MB      11,390 rows
```

Positions are 1-based on GRCh38. In CG, `label` is 1 for a pathogenic or likely pathogenic variant and 0 for a common variant treated as benign. In TraitGym, 1 denotes a causal variant and 0 a matched control. The three files with comparator scores use one column per method.

### `PHACTn_fullbenchmark.parquet`: the CG set with PHACTn

One row per variant of the CG set (7,489,212 variants, 154,071 pathogenic).

| Column | Content |
|---|---|
| `variant_id` | `chrN_position_REF/ALT` |
| `Chromosome`, `Position`, `REF`, `ALT` | the variant |
| `label` | 1 = ClinVar pathogenic / likely pathogenic, 0 = common gnomAD v4.1 variant treated as benign (AF > 0.05, allele number ≥ 25,000) |
| `consequence` | most severe Ensembl VEP v115.2 consequence |
| `stratum` | `coding`, `splicing` or `non-coding`, from `consequence` (rule in notebook 1, section 1) |
| `inputBlock` | alignment block (`chrN_start-end`, 1-based inclusive coordinates) |
| `precomputed_scores_available` | True if the precomputed GPN-MSA, GERP, phyloP (30-, 100-, 447-, 470-way) and phastCons (30-, 100-, 470-way) scores are all available for the variant: the common set from which the draws of notebook 2 were made (6,908,865 variants, 149,735 pathogenic) |
| `x_FN`, `x_NN` | gap-aware `CountNodes_4` scores with query nucleotide (FN) or tree node count (NN) normalisation |
| `WGF`, `n_block` | weighted gap frequency within the block and number of the 470 species present in the block, respectively |
| `WGF_full` | weighted gap frequency adjusted for species absent from the block, `1 - (1 - WGF) * n_block / 470` |
| `PHACTn_base`, `PHACTn` | tolerance from `x_FN` before and after the gap correction; `PHACTn` is the score of the paper |
| `PHACTn_NN_base`, `PHACTn_NN` | the same from `x_NN` (comparison only, notebook 1) |
| `gap_freq`, `entropy`, `entropy_no_gaps`, `alt_freq` | single-column alignment statistics (notebook 1, section 6) |

### `CG_set_all_tools_benchmark.parquet`: the 1:9 draws with all scores

The file contains one row per variant and design. Each design has ten draws. Within a design, each variant appears only once.

| Design (`type`) | Rows | Pathogenic | Matching rule |
|---|---:|---:|---|
| `VEP-matched` | 55,090 | 5,509 | Nine benign variants per pathogenic variant within each VEP consequence. |
| `block-matched` | 1,497,350 | 149,735 | Nine benign variants per pathogenic variant, prioritising the same alignment block regardless of consequence. |

Notebook 2 reads the stored draws, reconstructs the genome groups and linked blocks, and checks
the 1:9 ratios, partner assignments and separation between draws within each design.

| Column | Content |
|---|---|
| `type` | `VEP-matched` or `block-matched` |
| `draw` | 0–9 |
| `variant_id`, `Chromosome`, `Position`, `REF`, `ALT`, `label`, `consequence`, `stratum`, `inputBlock` | as in `PHACTn_fullbenchmark.parquet` |
| `alt_freq`, `gap_freq` | ALT and gap frequency of the alignment column (filter of notebooks 3 and 4) |
| `borrowed` | `VEP-matched` rows: True for a benign variant borrowed from another genome group; empty for `block-matched` rows |
| `matched_to` | `block-matched` rows: `variant_id` of the pathogenic variant of the matched set (its own id for a pathogenic row); empty for `VEP-matched` rows |
| `PHACTn` | as in `PHACTn_fullbenchmark.parquet` |
| one column per benchmark tools | raw score (see the table below) |

### TraitGym files downloaded from [Hugging Face](https://huggingface.co/datasets/songlab/TraitGym)

`traitgym_mendelian_all_tools_benchmark.parquet`: the TraitGym Mendelian set (338 causal non-coding variants, each with 9 matched controls). 

`traitgym_complex_all_tools_benchmark.parquet`: the TraitGym complex-traits set (1,139 causal variants, each with 9 matched controls).

| Column | Content |
|---|---|
| `Chromosome`, `Position`, `REF`, `ALT`, `label` | variant coordinates and alleles, with 1 for a causal variant and 0 for a control |
| `trait` | trait on the causal row of the complex-trait file, blank for controls |
| `consequence` | TraitGym's consequence class |
| `match_group` | TraitGym's match group (a causal variant and its controls), used by the cluster bootstrap |
| `inputBlock` | alignment block (`chrN_start-end`, 1-based inclusive coordinates) |
| `PHACTn` | computed with the formula above from the pipeline values of the variant |
| one column per benchmark tools | raw score (see the table below) |



### The 15 other tools

Computed as described in the paper's Methods.

| Column | Score |
|---|---|
| `GPN-MSA` | GPN-MSA score |
| `GERP` | GERP score |
| `phyloP30way`, `phyloP100way`, `phyloP447way`, `phyloP470way` | phyloP |
| `phastCons30way`, `phastCons100way`, `phastCons470way` | phastCons |
| `PhyloGPN` | PhyloGPN score |
| `Evo2 7B` | Evo2 7B delta score |
| `HyenaDNA` | HyenaDNA log-likelihood ratio (full sequence) |
| `Nucleotide Transformer` | Nucleotide Transformer v3 (650M) log-likelihood ratio ALT − REF |
| `AIDO.DNA` | AIDO.DNA-300M log-likelihood ratio ALT − REF |
| `DNABERT2` | DNABERT2 `Max_L1`: L1 distance between the max-pooled REF and ALT embeddings |

---

## Running

Use a Python 3.12 environment. We generated the saved outputs with Python 3.12.12 and the package versions below. Run these commands from the repository root in the active environment. 

```bash
python -m pip install numpy==1.26.4 pandas==3.0.1 pyarrow==21.0.0 scipy==1.17.1 scikit-learn==1.8.0 \
    matplotlib==3.10.8 pyyaml==6.0.3 ipykernel==7.2.0 nbconvert
python -m ipykernel install --user --name phactn-evaluation --display-name "Python (PHACTn evaluation)"
```

Place the [input files](#input-data) in `evaluation/data/` before starting. **The command below
replaces the notebooks’ saved outputs.** To keep the originals, replace `--inplace` with `--output "${nb}_executed.ipynb"`. Allow about ten minutes for all six notebooks, depending on hardware.

```bash
cd evaluation
for nb in 1_full_set_performance 2_downsampled_performance 3_hard_case_performance \
          4_filtered_performance 5_traitgym 5_traitgym_complex; do
    jupyter nbconvert --to notebook --execute --inplace \
        --ExecutePreprocessor.kernel_name=phactn-evaluation "$nb.ipynb" || break
done
```

In Jupyter, select **Python (PHACTn evaluation)** and follow the [run order](#run-order). 

Figures use Helvetica, Arial or Liberation Sans, in order of availability. Font differences may change the appearance of the figures.
