rule build_gapAware_gapaware_cpp:
    input:
        src = "scripts/phactn_scripts/cpp/phactn_score_gapaware.cpp",
        makefile = "scripts/phactn_scripts/cpp/Makefile",
    output:
        fn = "scripts/phactn_scripts/cpp/computescores_FN_gapaware",
        nn = "scripts/phactn_scripts/cpp/computescores_NN_gapaware",
    shell:
        """
        make -C scripts/phactn_scripts/cpp computescores_FN_gapaware computescores_NN_gapaware
        """

# Combined replacement for calculate_posterior_probabilities (4_GapAWAREstep.smk)
# + compute_scores_gapAware (5_GapAWAREscore.smk): reads the two raw IQ-TREE
# *.state.gz files directly and does the gap-aware probability combination
# and the scoring in one pass, so the ~4.67M-row merged posterior TSV is
# never written to or read back from disk.
#
# Kept as a separate rule/output directory (4_gapAware_scores_combined_{nt_norm})
# so it does not conflict with the existing R- or cpp-based rules. As with
# 5_GapAWAREscore_cpp.smk, requesting this rule's output directly currently
# hits a Snakemake wildcard ambiguity against compute_scores_gapAware, because
# that rule's {nt_norm} wildcard is unconstrained and can match
# "combined_FN"/"combined_NN" just as well as "FN"/"NN". Resolve by adding
# `wildcard_constraints: nt_norm = "FN|NN"` to compute_scores_gapAware if/when
# you want this rule runnable through the DAG; run the binary directly in the
# meantime, e.g.:
#   scripts/phactn_scripts/cpp/computescores_FN_gapaware \
#       results/.../2_iqtree_ancestral/{query_id}.treefile \
#       results/.../2_iqtree_ancestral/{query_id}.state.gz \
#       results/.../3_binary_iqtree_ancestral/{query_id}.state.gz \
#       results/.../1_preprocessed/block-{query_id}_noGapped.fasta \
#       out_prefix hg38 "0.1,0.5,..."
rule compute_scores_gapAware_combined:
    input:
        ancestral_probabilities_nt = "{workdir}/{result_dirname}/{query_id}/2_iqtree_ancestral/{query_id}.state.gz",
        ancestral_probabilities_binary = "{workdir}/{result_dirname}/{query_id}/3_binary_iqtree_ancestral/{query_id}.state.gz",
        ancestralTree = "{workdir}/{result_dirname}/{query_id}/2_iqtree_ancestral/{query_id}.treefile",
        msa_fasta = "{workdir}/{result_dirname}/{query_id}/1_preprocessed/block-{query_id}_noGapped.fasta",
        binary = "scripts/phactn_scripts/cpp/computescores_{nt_norm}_gapaware",
    output:
        wol = "{workdir}/{result_dirname}/{query_id}/4_gapAware_scores_{nt_norm}/{query_id}_wol_param_{pattern}.csv",
        wl = "{workdir}/{result_dirname}/{query_id}/4_gapAware_scores_{nt_norm}/{query_id}_wl_param_{pattern}.csv",
    params:
        out_prefix = "{workdir}/{result_dirname}/{query_id}/4_gapAware_scores_{nt_norm}/{query_id}",
        query = config["query_species"]
    log:
        "{workdir}/logs/{result_dirname}/rules/{query_id}_gapAware_{nt_norm}_scores_{pattern}.log"
    benchmark:
        "{workdir}/logs/{result_dirname}/benchmarks/{query_id}_gapAware_{nt_norm}_scores_{pattern}.out"
    resources:
        cpus=1
    shell:
        """
        (
        echo "`date -R`: {rule} started..." &&

        {input.binary} \
            {input.ancestralTree} \
            {input.ancestral_probabilities_nt} \
            {input.ancestral_probabilities_binary} \
            {input.msa_fasta} \
            {params.out_prefix} \
            {params.query} \
            {config[weights]} &&

        echo "`date -R`: {rule} ended successfully!" ||
        {{ echo "`date -R`: {rule} failed..."; exit 1; }} ) >> {log} 2>&1

        if [ ! -s {output.wol} ] || [ ! -s {output.wl} ]; then
            echo "`date -R`: One or more output files are empty. Exiting..." >> {log}
            exit 1
        fi
        """
