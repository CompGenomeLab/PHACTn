# Zero-shot variant effect scores for the PHACTn benchmarks

These scripts show how we calculated zero-shot variant effect scores for six genomic language models we compared with PHACTn (HyenaDNA, Nucleotide Transformer v3, DNABERT-2, Evo 2, PhyloGPN and AIDO.DNA).

For each human single-nucleotide variant (SNV), we compared the reference and alternate alleles in the surrounding GRCh38 sequence. The sections below describe the sequence window and scoring method we used for each model.


## Python scorers

Run each command in the corresponding model environment. All five scripts use pandas, pyfaidx, PyTorch and tqdm. HyenaDNA, NTv3 and DNABERT-2 use Transformers with `trust_remote_code=True`. Review the model code before running these checkpoints. DNABERT-2 also uses NumPy. Evo 2 requires `evo2.models.Evo2` and PhyloGPN requires the model and tokenizer from `gpn.phylogpn`.

Use a CSV or TSV with a header and one hg38 SNV per row. All five Python scripts read only the four columns below and ignore extra columns. The FASTA should use chromosome names such as `chr1`. The scripts accept either `1` or `chr1` in the table.

| Column | Contents |
| --- | --- |
| `Chromosome` | Chromosome name |
| `Position` | 1-based position in hg38 |
| `REF` | Single uppercase reference base matching hg38 |
| `ALT` | Single uppercase alternate base |

Run the commands below from this directory with `variants.tsv` and `hg38.fa` in the working directory. Use `--fasta /path/to/hg38.fa` for a different location. Every script provides `--help`.

```bash
python HyenaDNA_score.py variants.tsv hyena.tsv
python NTv3_score.py variants.tsv ntv3.tsv
python dnabert2_score.py variants.tsv dnabert2.tsv
python evo2_score.py variants.tsv evo2.tsv 4
python phylogpn_score.py variants.tsv phylogpn.tsv
```

Evo 2 takes a required batch size as its third argument. The example uses 4. HyenaDNA accepts an optional third argument for the LongSafari model name, defaulting to `hyenadna-medium-160k-seqlen-hf`. The other batch sizes can be set with `--batch-size`. Defaults are 4 for HyenaDNA and NTv3, 128 for DNABERT-2 and 256 for PhyloGPN.

| Model | Sequence window | Raw score used in the benchmark |
| --- | --- | --- |
| HyenaDNA | 131,072 bp, clipped at chromosome ends | `HyenaDNA_FullSeqLLR` averages the ALT minus REF sequence log likelihood over the forward and reverse-complement strands. |
| NTv3 650M | 131,072 bp, shifted near chromosome ends | `NTv3_LLR` is the ALT minus REF logit at the masked site. Chromosomes shorter than the window are skipped. |
| DNABERT-2 117M | Up to 1,024 bp, capped at 512 tokens | `DNAbert2_Max_L1` is the L1 distance between max-pooled REF and ALT embeddings. It is the only score column. |
| Evo 2 7B base | Up to 8,192 bp | `Delta_Score` is `Var_Score` minus `Ref_Score` using the model's default sequence scoring. |
| PhyloGPN | 481 bp, padded at chromosome ends | `PhyloGPN_score` is the ALT minus REF logit at the single output position. |

Outputs are tab-separated. Check the retained row counts before joining by `Chromosome`, `Position`, `REF` and `ALT`. Unknown chromosomes and REF mismatches can cause rows to be dropped. HyenaDNA flags shortened windows in `truncated_window`. Evo 2 reports `N_count`. PhyloGPN can retain a missing score for an unsupported allele.

For large inputs, split the table into smaller files before scoring. The scripts prepare the sequence windows for the entire input file before batching inference. Reducing the batch size only reduces memory needed during inference.

## AIDO.DNA 300M

Use Bash and an environment with Python, PyYAML and the ModelGenerator `mgen` command.
The launcher uses [the bundled Diff configuration](Clinvar_300M_zeroshot_Diff.yaml) with a frozen backbone, 512 flanking bases per side and a batch size of 5.

The ModelGenerator input is a separate TSV with columns `chrom`, `start`, `end`, `ref`, `mutate` and `effect`. 

For a 1-based SNV at position `P`, set `start` to `P - 1` and `end` to `P`. Use the FASTA chromosome name, the ALT base in `mutate` and the binary label in `effect`.

```bash
bash run_aidodna.sh --input CG.tsv --fasta hg38.fa --output-dir aido_predictions
```

Without flags, the launcher looks for `CG.tsv` and `hg38.fa` under `$GENBIO_DATA_DIR/genbio_finetune/dna_datasets/` and writes to `output_logs_CG`. The default for `GENBIO_DATA_DIR` is `./genbio_data`. The launcher resolves the paths in a temporary YAML file. On a cluster, request resources separately and run the same command inside the job.

Use a fresh prediction directory for each run. The writer exports `refs`, `mutations`, `score` and `label`. Keep the input table and verify the row count, alleles and labels before assigning scores back to variants.
