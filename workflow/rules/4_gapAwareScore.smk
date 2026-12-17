# Gap-aware phylogenetic score x (C++). The two scorers differ only in the normalisation (FN / NN).
rule build_scorer:
    input:
        os.path.join(SCRIPTS, "phactn_score_gapaware.cpp"),
    output:
        config.get("bin_dir", "bin") + "/computescores_{nt_norm}_gapaware",
    params:
        norm_fn = lambda wc: 1 if wc.nt_norm == "FN" else 0,
    conda:
        "../envs/core.yml"
    shell:
        """
        mkdir -p $(dirname {output})
        ${{CXX:-g++}} -O3 -std=c++17 -DNORM_FN={params.norm_fn} -o {output} {input} -lz
        """


rule gap_aware_scores:
    input:
        scorer = config.get("bin_dir", "bin") + "/computescores_{nt_norm}_gapaware",
        tree = RES + "/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
        nt_state = RES + "/{query_id}/2_iqtree_ancestral/{query_id}.state.gz",
        gap_state = RES + "/{query_id}/3_binary_iqtree_ancestral/{query_id}.state.gz",
        msa = RES + "/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
    output:
        wl = expand(RES + "/{{query_id}}/4_gapAware_scores_{{nt_norm}}/{{query_id}}_wl_param_{pattern}.csv",
                    pattern=config["pattern"]),
        wol = expand(RES + "/{{query_id}}/4_gapAware_scores_{{nt_norm}}/{{query_id}}_wol_param_{pattern}.csv",
                     pattern=config["pattern"]),
    params:
        prefix = RES + "/{query_id}/4_gapAware_scores_{nt_norm}/{query_id}",
        query = config["query_species"],
        weights = ",".join(config["pattern"]),
    log:
        LOGS + "/{query_id}/gap_aware_scores_{nt_norm}.log"
    benchmark:
        LOGS + "/{query_id}/benchmarks/gap_aware_scores_{nt_norm}.tsv"
    conda:
        "../envs/core.yml"
    shell:
        """
        mkdir -p $(dirname {params.prefix})
        {input.scorer} {input.tree} {input.nt_state} {input.gap_state} {input.msa} \
            {params.prefix} {params.query} {params.weights} > {log} 2>&1
        """
