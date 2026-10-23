process CLUSTER_EXS_CHUNK {
    tag { chunk.baseName }
    label 'rscript_fasteb'

    input:
    path chunk

    output:
    // D2 only creates an output file when it has something to append to it
    path "EXs_${chunk.name}", optional: true, emit: ex_clusters
    path "unclustered_EXs_${chunk.name}", optional: true, emit: unclustered_exs
    path "EXs_reclustered_${chunk.name}", optional: true, emit: ex_reclustered

    script:
    // --exon_reclustering: D2-v2 (second clustering pass), its reclustering also through fast_eb
    def d2 = params.exon_reclustering ? " D2_SCRIPT=D2_cluster_EXs-v2.R" : ""
    def recl = params.exon_reclustering ? " EXs_reclustered_${chunk.name} ${params.recluster_membership_cutoff}" : ""
    """
    export OMP_NUM_THREADS=${task.cpus} FAST_EB_MIN_EDGES=${params.cluster_fast_min_edges}${d2}
    D2_cluster_EXs_fast.R ${chunk} EXs_${chunk.name} unclustered_EXs_${chunk.name}${recl}
    """
}
