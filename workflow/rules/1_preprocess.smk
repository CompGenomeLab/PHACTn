# Remove sequences that are only gaps / N from the block and prune the tree to the remaining species.
rule process_msa:
    input:
        msa = lambda wc: config["msa_file_pattern"].format(query_id=wc.query_id),
        tree = config["tree_file"],
    output:
        msa = RES + "/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
        tree = RES + "/{query_id}/1_preprocessed/prunedtree_{query_id}.nwk",
    log:
        LOGS + "/{query_id}/process_msa.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/process_msa.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        python3 {SCRIPTS}/process_MSA.py \
            --input_msa {input.msa} --input_tree {input.tree} \
            --output_msa {output.msa} --output_tree {output.tree} > {log} 2>&1
        test -s {output.msa} && test -s {output.tree}
        """


rule unroot_pruned:
    input:
        RES + "/{query_id}/1_preprocessed/prunedtree_{query_id}.nwk",
    output:
        RES + "/{query_id}/1_preprocessed/prunedtree_{query_id}.nwk_unrooted",
    log:
        LOGS + "/{query_id}/unroot.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/unroot.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        Rscript {SCRIPTS}/unroot_tree.R {input} {output} > {log} 2>&1
        test -s {output}
        """
