process FEATURECOUNTS {
    tag "featureCounts"

    input:
    path bams
    path merged_gtf

    output:
    path "Feature_counts.txt",         emit: counts
    path "Feature_counts.txt.summary", emit: summary

    script:
    """
    featureCounts -T ${task.cpus} \
        -p \
        -a ${merged_gtf} \
        -o Feature_counts.txt \
        *.bam
    """
}

process RUN_DESEQ2 {
    tag "DESeq2"

    input:
    path feature_counts_txt
    path samples_csv

    output:
    path "Genes_sig.csv",  emit: genes_sig
    path "Expression.csv", emit: expression
    path "*.png",          emit: plots, optional: true

    script:
    """
    Rscript ${projectDir}/bin/deseq2_analysis.R ${feature_counts_txt} ${samples_csv}
    """
}

process PLOT_EXPRESSION {
    tag "expression_kmeans"

    input:
    path feature_counts_txt
    path samples_csv
    path sig_splicing_csv

    output:
    path "*.png", emit: plots
    path "*.csv", emit: tables, optional: true

    script:
    """
    Rscript ${projectDir}/bin/expression_postprocessing.R ${feature_counts_txt} ${samples_csv} ${sig_splicing_csv}
    """
}

process DEGS_DELS_HYBRID {
    tag "DEGs_DELs_Hybrid"

    input:
    path genes_sig_file
    path expression_file
    path cpc2_file
    path gtf_file
    path samples_csv_path

    output:
    path "Genes_sig_with_coding_potential.csv",          emit: coding_potential
    path "per_gene_pairwise_categories_correlation.csv", emit: correlations, optional: true
    path "*.png",                                        emit: plots,        optional: true

    script:
    """
    Rscript ${projectDir}/bin/degs_dels_hybrid.R \
        "${genes_sig_file}" \
        "${expression_file}" \
        "${cpc2_file}" \
        "${gtf_file}" \
        "${samples_csv_path}"
    """
}
