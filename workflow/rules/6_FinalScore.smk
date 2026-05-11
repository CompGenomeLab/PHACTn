rule calculate_wgf:
    input:
        ancestralTree = "{workdir}/{result_dirname}/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
        msa_fasta = "{workdir}/{result_dirname}/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
    output:
        out = "{workdir}/{result_dirname}/{query_id}/1_preprocessed/{query_id}_WGF.tsv",
    params:
        query = config["query_species"] 
    log:
        "{workdir}/logs/{result_dirname}/rules/{query_id}_WGF.log"
    benchmark:
        "{workdir}/logs/{result_dirname}/benchmarks/{query_id}_WGF.out"
    conda:
        "../envs/core.yml"
    resources:
        cpus=4
    shell:
        """
        (
        echo "`date -R`: {rule} started..." &&

        python3 scripts/save_wgf.py --tree {input.ancestralTree} \
            --fasta {input.msa_fasta} \
            --human_id {params.query} \
            --output {output.out} &&

        echo "`date -R`: {rule} ended successfully!" ||
        {{ echo "`date -R`: {rule} failed..."; exit 1; }} ) >> {log} 2>&1

        if [ ! -s {output.out} ] ; then
            echo "`date -R`: One or more output files are empty. Exiting..." >> {log}
            exit 1
        fi
        """


rule final_wgf_correction:
    input:
        phactn = expand(
            ["{{workdir}}/{{result_dirname}}/{{query_id}}/4_gapAware_scores_{{nt_norm}}/{{query_id}}_wol_param_{pattern}.csv",
             "{{workdir}}/{{result_dirname}}/{{query_id}}/4_gapAware_scores_{{nt_norm}}/{{query_id}}_wl_param_{pattern}.csv"],
            pattern=config["pattern"]
        ),
        wgf = "{workdir}/{result_dirname}/{query_id}/1_preprocessed/{query_id}_WGF.tsv",
    output:
        out_file = "{workdir}/{result_dirname}/{query_id}/" + PHACTN_DIR + "/{query_id}_wl_param_{pattern}.csv",
    params:
        pos_col = config["pos_col"],
        nt_cols = config["nt_cols"],
        thr = config["threshold"],
        slope = config["slope"],
        epsilon = config["epsilon"],
        phactn_dir = "{workdir}/{result_dirname}/{query_id}/4_gapAware_scores_{nt_norm}/",
        out = directory("{workdir}/{result_dirname}/{query_id}/" + PHACTN_DIR + "/"),
    log:
        "{workdir}/logs/{result_dirname}/rules/{query_id}_PHACTn_{nt_norm}_{pattern}.log"
    benchmark:
        "{workdir}/logs/{result_dirname}/benchmarks/{query_id}_PHACTn_{nt_norm}_{pattern}.out"
    conda:
        "../envs/core.yml"
    resources:
        cpus=4
    shell:
        """
        (
        echo "`date -R`: {rule} started..." &&

        python3 scripts/apply_wgf_correction.py \
            --phactn {params.phactn_dir} \
            --wgf {input.wgf} \
            --pos_col "{params.pos_col}" \
            --nt_cols {params.nt_cols} \
            --t {params.thr} \
            --s {params.slope} \
            --epsilon {params.epsilon} \
            --workers {resources.cpus} \
            --output {params.out} &&

        echo "`date -R`: {rule} ended successfully!" ||
        {{ echo "`date -R`: {rule} failed..."; exit 1; }} ) >> {log} 2>&1

        if [ ! -s {output.out_file}  ]; then
            echo "`date -R`: One or more output files are empty. Exiting..." >> {log}
            exit 1
        fi
        """
