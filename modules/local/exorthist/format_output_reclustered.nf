process FORMAT_EX_CLUSTERS_OUTPUT_RECLUSTERED {
    label 'publish'

    input:
    path ex_clusters
    path ex_reclustered
    path unclustered_exs

    output:
    path "EX_clusters.tab", emit: exon_cluster_for_reclustering
    path "EX_reclustered.tab", emit: exon_reclusters
    path "EX_clusters_info.tab.gz"
    path "EX_reclustered_info.tab.gz"
    path "unclustered_EXs.txt"

    script:
    // D3 for --exon_reclustering: also formats the D2-v2 reclustered exon orthogroups
    """
    D3_format_EX_clusters_output-v1.pl
    """
}
