process ASSEMBLE_CLUSTER_PARTS {
    input:
    path chunk_outputs

    output:
    path "EXs_PART_*.tab", emit: ex_clusters
    path "unclustered_EXs_PART_*.tab", emit: unclustered_exs
    path "EXs_reclustered_PART_*.tab", optional: true, emit: ex_reclustered

    script:
    // Concatenate the chunk outputs of each part in chunk order: the same files CLUSTER_EXS writes
    // for the whole part, as D2 appends orthogroup by orthogroup. Chunk outputs are named
    // <EXs|unclustered_EXs|EXs_reclustered>_<big|small>__<part>__<index>.tab.
    """
    export LC_ALL=C
    for kind in EXs unclustered_EXs EXs_reclustered; do
        ls | grep "^\${kind}_[a-z]*__PART_" | awk -F'__' '{print \$2"\\t"\$3"\\t"\$0}' | sort -k1,1 -k2,2 |
        while IFS=\$'\\t' read -r part k file; do
            cat "\$file" >> "\${kind}_\${part}.tab"
        done
    done
    """
}
