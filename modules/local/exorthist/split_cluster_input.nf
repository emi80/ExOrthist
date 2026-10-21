process SPLIT_CLUSTER_INPUT {
    label 'pandas'

    input:
    path cluster_parts

    output:
    path "*__PART_*.tab", emit: chunks

    script:
    // Chunks of whole gene orthogroups, named <big|small>__<part>__<index>.tab: big chunks, run with
    // many threads, hold one orthogroup expensive enough to cluster alone or a graph large enough
    // for the multi-threaded fast_eb.
    """
    D2_split_cluster_input.py ${cluster_parts} --alone ${params.cluster_chunk_seconds} --budget ${params.cluster_chunk_seconds} \
    --fast-min-edges ${params.cluster_fast_min_edges}
    """
}
