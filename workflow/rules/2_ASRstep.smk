# Nucleotide ancestral sequence reconstruction on the fixed, pruned tree.
rule iqtree_ancestral:
    input:
        msa = RES + "/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
        tree = RES + "/{query_id}/1_preprocessed/prunedtree_{query_id}.nwk_unrooted",
    output:
        state = intermediate(RES + "/{query_id}/2_iqtree_ancestral/{query_id}.state.gz"),
        tree = RES + "/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
    params:
        prefix = RES + "/{query_id}/2_iqtree_ancestral/{query_id}",
        model = IQTREE_MODEL,
        seed = config["iqtree_seed"],
    threads: config.get("iqtree_threads", 8)
    log:
        LOGS + "/{query_id}/iqtree_ancestral.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/iqtree_ancestral.tsv"
    conda:
        "../envs/asr.yml"
    shell:
        """
        iqtree2 -redo -s {input.msa} -te {input.tree} -m {params.model} \
            -asr --seqtype DNA --seed {params.seed} --safe -nt {threads} \
            --prefix {params.prefix} > {log} 2>&1
        gzip -c {params.prefix}.state > {output.state} && rm {params.prefix}.state
        test -s {output.state} && test -s {output.tree}
        """
