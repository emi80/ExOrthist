LOCAL_MODULES='../../../modules/local/exorthist'

include { CLUSTER_EXS } from "${LOCAL_MODULES}/cluster_exons.nf"
include { SPLIT_CLUSTER_INPUT } from "${LOCAL_MODULES}/split_cluster_input.nf"
include { CLUSTER_EXS_CHUNK as CLUSTER_EXS_BIG } from "${LOCAL_MODULES}/cluster_exons_chunk.nf"
include { CLUSTER_EXS_CHUNK as CLUSTER_EXS_SMALL } from "${LOCAL_MODULES}/cluster_exons_chunk.nf"
include { ASSEMBLE_CLUSTER_PARTS } from "${LOCAL_MODULES}/assemble_cluster_parts.nf"
include { FORMAT_EX_CLUSTERS_INPUT } from "${LOCAL_MODULES}/format_input.nf"
include { FORMAT_EX_CLUSTERS_OUTPUT } from "${LOCAL_MODULES}/format_output.nf"
include { FORMAT_EX_CLUSTERS_OUTPUT_RECLUSTERED } from "${LOCAL_MODULES}/format_output_reclustered.nf"
include { RECLUSTER_EXS_BY_SPECIES_PAIR } from "${LOCAL_MODULES}/recluster_exs.nf"
include { RECLUSTER_GENES_BY_SPECIES_PAIR } from "${LOCAL_MODULES}/recluster_genes.nf"

workflow CLUSTER {

    take:
    score_exon_hits_pairs
    clusters_split_ch
    clusterfile
    orthopairs
    orthogroupnum
    cluster_fast
    exon_reclustering
    nofile

    main:

    clusterfile_ch = Channel.fromPath(clusterfile, checkIfExists: true).collect()
    if (orthopairs) {
        orthopairs_ch = Channel.fromPath(orthopairs, checkIfExists: true).collect()
    } else {
        orthopairs_ch = Channel.fromPath(nofile).collect()
    }

    FORMAT_EX_CLUSTERS_INPUT(score_exon_hits_pairs, clusterfile_ch, orthogroupnum)

    // Split the file of exon pairs
    // Unclustered are the exons ending up in single-exon clusters
    if (cluster_fast) {
        // Cluster chunks of whole gene orthogroups instead of whole parts: orthogroups expensive
        // enough to run alone get many threads (exact multi-threaded edge betweenness), the rest
        // run in small groups. Reassembled per part, the outputs are the same as CLUSTER_EXS's.
        SPLIT_CLUSTER_INPUT(FORMAT_EX_CLUSTERS_INPUT.out.cluster_parts)
        chunks = SPLIT_CLUSTER_INPUT.out.chunks.flatten().branch {
            big: it.name.startsWith('big__')
            small: true
        }
        CLUSTER_EXS_BIG(chunks.big)
        CLUSTER_EXS_SMALL(chunks.small)
        chunk_outputs = CLUSTER_EXS_BIG.out.ex_clusters.mix(CLUSTER_EXS_BIG.out.unclustered_exs,
            CLUSTER_EXS_BIG.out.ex_reclustered, CLUSTER_EXS_SMALL.out.ex_clusters,
            CLUSTER_EXS_SMALL.out.unclustered_exs, CLUSTER_EXS_SMALL.out.ex_reclustered)
        ASSEMBLE_CLUSTER_PARTS(chunk_outputs.collect())
        ex_clusters = ASSEMBLE_CLUSTER_PARTS.out.ex_clusters
        unclustered_exs = ASSEMBLE_CLUSTER_PARTS.out.unclustered_exs
        ex_reclustered = ASSEMBLE_CLUSTER_PARTS.out.ex_reclustered
    } else {
        cluster_parts = FORMAT_EX_CLUSTERS_INPUT.out.cluster_parts.flatten()
        CLUSTER_EXS(cluster_parts)
        ex_clusters = CLUSTER_EXS.out.ex_clusters
        unclustered_exs = CLUSTER_EXS.out.unclustered_exs
        ex_reclustered = CLUSTER_EXS.out.ex_reclustered
    }
    if (exon_reclustering) {
        // D3-v1 also formats the reclustered exon orthogroups (EX_reclustered.tab)
        FORMAT_EX_CLUSTERS_OUTPUT_RECLUSTERED(ex_clusters.collect(), ex_reclustered.collect().ifEmpty([]), unclustered_exs.collect())
        exon_cluster_for_reclustering = FORMAT_EX_CLUSTERS_OUTPUT_RECLUSTERED.out.exon_cluster_for_reclustering
    } else {
        FORMAT_EX_CLUSTERS_OUTPUT(ex_clusters.collect(), unclustered_exs.collect())
        exon_cluster_for_reclustering = FORMAT_EX_CLUSTERS_OUTPUT.out.exon_cluster_for_reclustering
    }

    // Re-clustering of genes
    RECLUSTER_GENES_BY_SPECIES_PAIR(
        clusters_split_ch,
        clusterfile_ch,
        orthopairs_ch
    )

    // Re-clustering of exons
    RECLUSTER_EXS_BY_SPECIES_PAIR(
        RECLUSTER_GENES_BY_SPECIES_PAIR.out.recl_genes_for_rec_exons,
        exon_cluster_for_reclustering,
        score_exon_hits_pairs,
        orthopairs_ch
    )

    emit:

    exon_cluster_for_reclustering
    recl_exs = RECLUSTER_EXS_BY_SPECIES_PAIR.out.recl_exs
    recl_genes_for_rec_exons = RECLUSTER_GENES_BY_SPECIES_PAIR.out.recl_genes_for_rec_exons

}
