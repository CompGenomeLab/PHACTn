# Human example: *HBB* locus, UCSC hg38 470-way alignment

| File | Content |
|---|---|
| `data/HBB.fasta.gz` | One block of the UCSC hg38 470-way Multiz alignment (chr11:5,220,001–5,230,000, hg38), with the columns where hg38 has a gap removed, so column *k* = position 5,220,000 + *k*. 470 rows; 462 contain sequence. |
| `data/hg38.470way.nwk` | UCSC species tree `hg38.470way.nh` (identical apart from whitespace). |
| `query_ids.txt` | The block id (`HBB`). |
| `blocks.tsv` | Where the block lies in hg38 (block, chrom, start), used by `score_variants.py`. |
| `config.yaml` | Workflow settings (`query_species: hg38`). |
| `variants.tsv` | 198 example SNVs in this block (`chrom pos ref alt strand`), the input of `score_variants.py`. |
| `expected/` | Output of the run: `variants_scored.tsv` (from `score_variants.py`), the per-position PHACTn scores of the block (`*_PHACTn_FN_CountNodes_4.csv.gz`) and the run time and memory of every step (`benchmark.tsv`). |

```bash
snakemake -s workflow/Snakefile --configfile examples/human/config.yaml --cores 8
python workflow/scripts/score_variants.py --results results/human --blocks examples/human/blocks.tsv \
    --variants examples/human/variants.tsv --output results/human_variants_scored.tsv
python examples/check_example.py results/human_variants_scored.tsv examples/human/expected/variants_scored.tsv
```

The scores equal those used in the PHACTn paper (maximum absolute difference < 1e−13).
