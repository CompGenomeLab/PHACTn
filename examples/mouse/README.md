# Mouse example: *Hbb-bs* locus, UCSC mm39 35-way alignment

The same workflow as for human, applied to mouse: the query genome is mm39 and the alignment is the
UCSC mm39 35-way Multiz alignment (35 vertebrates).

| File | Content |
|---|---|
| `data/Hbb-bs.fasta.gz` | One block of the UCSC mm39 35-way Multiz alignment (chr7:103,470,001–103,480,000, mm39), with the columns where mm39 has a gap removed, so column *k* = position 103,470,000 + *k*. mm39 first, the other 34 species in tree order; 35 rows, 34 contain sequence. |
| `data/mm39.35way.nwk` | UCSC species tree `mm39.35way.nh`. |
| `query_ids.txt` | The block id (`Hbb-bs`). |
| `blocks.tsv` | Where the block lies in mm39 (block, chrom, start), used by `score_variants.py`. |
| `config.yaml` | Workflow settings (`query_species: mm39`). |
| `variants.tsv` | 7 example SNVs in and around *Hbb-bs* (`chrom pos ref alt strand`), the input of `score_variants.py`. |
| `expected/` | Output of the run: `variants_scored.tsv` (from `score_variants.py`), the per-position PHACTn scores of the block (`*_PHACTn_FN_CountNodes_4.csv.gz`) and the run time and memory of every step (`benchmark.tsv`). |

```bash
snakemake -s workflow/Snakefile --configfile examples/mouse/config.yaml --cores 8
python workflow/scripts/score_variants.py --results results/mouse --blocks examples/mouse/blocks.tsv --query mm39 \
    --variants examples/mouse/variants.tsv --output results/mouse_variants_scored.tsv
python examples/check_example.py results/mouse_variants_scored.tsv examples/mouse/expected/variants_scored.tsv
```

The 0.5466 cut-off printed in `prediction` was set on the human 470-way alignment and is shown only for
illustration; scores from a 35-species alignment lie on a different scale (here none is below 0.49).
