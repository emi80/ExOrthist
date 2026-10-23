process FORMAT_EX_CLUSTERS_INPUT {
    input:
    path score_exon_hits_pairs
    path clusterfile
    val(orthogroupnum)

    output:
    path "PART_*-cluster_input.tab", emit: cluster_parts

    script:
    // --exon_reclustering: D1-v1 drops the GlobalScore column and keeps non-reciprocal hits only at GlobalScore >= 0.8
    def d1 = params.exon_reclustering ? 'D1_format_EX_clusters_input-v1.pl' : 'D1_format_EX_clusters_input.pl'
    """
    if [[ "${clusterfile}" == *.gz ]]; then
        zcat ${clusterfile} > cluster_file
        ${d1} cluster_file ${score_exon_hits_pairs} ${orthogroupnum}
        rm cluster_file
    else
        ${d1} ${clusterfile} ${score_exon_hits_pairs} ${orthogroupnum}
    fi
    """
}
