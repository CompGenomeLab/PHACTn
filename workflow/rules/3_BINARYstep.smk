# Gap / non-gap (0/1) alignment and its ancestral reconstruction on the tree from step 2 (branch lengths fixed).
rule binary_msa:
    input:
        RES + "/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
    output:
        intermediate(RES + "/{query_id}/1_preprocessed/block-{query_id}.fasta_Binary"),
    log:
        LOGS + "/{query_id}/binary_msa.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/binary_msa.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        python3 {SCRIPTS}/binary_msa.py --msa_file {input} --binary_out {output} > {log} 2>&1
        test -s {output}
        """


rule binary_asr:
    input:
        msa = RES + "/{query_id}/1_preprocessed/block-{query_id}.fasta_Binary",
        tree = RES + "/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
    output:
        state = intermediate(RES + "/{query_id}/3_binary_iqtree_ancestral/{query_id}.state.gz"),
        tree = RES + "/{query_id}/3_binary_iqtree_ancestral/{query_id}.treefile",
    params:
        prefix = RES + "/{query_id}/3_binary_iqtree_ancestral/{query_id}",
    threads: 1
    log:
        LOGS + "/{query_id}/binary_asr.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/binary_asr.tsv"
    conda:
        "../envs/asr.yml"
    shell:
        """
        iqtree2 -asr -s {input.msa} -te {input.tree} -blfix -m JC2 --safe \
            --prefix {params.prefix} --redo > {log} 2>&1
        gzip -c {params.prefix}.state > {output.state} && rm {params.prefix}.state
        test -s {output.state} && test -s {output.tree}
        """
