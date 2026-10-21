process CLUSTER_EXS_CHUNK {
    tag { chunk.baseName }
    label 'rscript_fasteb'

    input:
    path chunk

    output:
    // D2 only creates an output file when it has something to append to it
    path "EXs_${chunk.name}", optional: true, emit: ex_clusters
    path "unclustered_EXs_${chunk.name}", optional: true, emit: unclustered_exs

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} FAST_EB_MIN_EDGES=${params.cluster_fast_min_edges}
    D2_cluster_EXs_fast.R ${chunk} EXs_${chunk.name} unclustered_EXs_${chunk.name}
    """
}
