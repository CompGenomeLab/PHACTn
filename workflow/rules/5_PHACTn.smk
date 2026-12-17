# Weighted gap frequency (WGF) of every position, then the final score
#     PHACTn = S + (1 - S) * WGF_full,  S = min(1, 1 - ln(x + eps) / ln eps),
#     WGF_full = 1 - (1 - WGF) * n_block / n_total.
rule calculate_wgf:
    input:
        tree = RES + "/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
        msa = RES + "/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
    output:
        RES + "/{query_id}/1_preprocessed/{query_id}_WGF.tsv",
    params:
        query = config["query_species"],
    log:
        LOGS + "/{query_id}/wgf.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/wgf.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        python3 {SCRIPTS}/save_wgf.py --tree {input.tree} --fasta {input.msa} \
            --human_id {params.query} --output {output} > {log} 2>&1
        test -s {output}
        """


rule block_info:
    input:
        pruned_tree = RES + "/{query_id}/1_preprocessed/prunedtree_{query_id}.nwk",   # n_block = its leaves
        tree = config["tree_file"],                                                  # n_total = its leaves
    output:
        RES + "/{query_id}/1_preprocessed/{query_id}_block_info.tsv",
    log:
        LOGS + "/{query_id}/block_info.log"
    conda:
        "../envs/core.yml"
    shell:
        """
        python3 {SCRIPTS}/compute_phactn.py info --pruned_tree {input.pruned_tree} --tree {input.tree} \
            --query_id {wildcards.query_id} --output {output} > {log} 2>&1
        """


rule compute_phactn:
    input:
        scores = RES + "/{query_id}/4_gapAware_scores_{nt_norm}/{query_id}_wl_param_{pattern}.csv",
        wgf = RES + "/{query_id}/1_preprocessed/{query_id}_WGF.tsv",
        info = RES + "/{query_id}/1_preprocessed/{query_id}_block_info.tsv",
    output:
        RES + "/{query_id}/5_PHACTn_{nt_norm}/{query_id}_wl_param_{pattern}.csv",
    params:
        epsilon = config.get("epsilon", 1e-10),
    log:
        LOGS + "/{query_id}/phactn_{nt_norm}_{pattern}.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/phactn_{nt_norm}_{pattern}.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        python3 {SCRIPTS}/compute_phactn.py score --scores {input.scores} --wgf {input.wgf} \
            --block_info {input.info} --epsilon {params.epsilon} --output {output} > {log} 2>&1
        """
