process CLUSTER_EXS {
    label 'rscript'
    input:
    path cluster_parts

    output:
    path "EXs_${cluster_parts.name}", emit: ex_clusters
    path "unclustered_EXs_${cluster_parts.name}", emit: unclustered_exs
    path "EXs_reclustered_${cluster_parts.name}", optional: true, emit: ex_reclustered

    script:
    // --exon_reclustering: D2-v2 adds a second clustering pass inside exon clusters with low membership scores
    def d2 = params.exon_reclustering ?
        "D2_cluster_EXs-v2.R ${cluster_parts} EXs_${cluster_parts.name} unclustered_EXs_${cluster_parts.name} EXs_reclustered_${cluster_parts.name} ${params.recluster_membership_cutoff}" :
        "D2_cluster_EXs.R ${cluster_parts} EXs_${cluster_parts.name} unclustered_EXs_${cluster_parts.name}"
    """
    ${d2}
    """
}
