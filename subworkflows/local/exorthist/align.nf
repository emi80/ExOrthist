LOCAL_MODULES='../../../modules/local/exorthist'

include { MERGE_PROT_EX_INT_ALN_INFO } from "${LOCAL_MODULES}/merge_aligns.nf"
include { PARSE_IPA_PROT_ALN } from "${LOCAL_MODULES}/align_pairs.nf"
include { PARSE_IPA_PROT_ALN_BATCH } from "${LOCAL_MODULES}/align_pairs_batch.nf"
include { REALIGN_EX_PAIRS } from "${LOCAL_MODULES}/realign_pairs.nf"
include { REALIGN_EX_PAIRS_BATCH } from "${LOCAL_MODULES}/realign_pairs_batch.nf"
include { SPLIT_EX_PAIRS_TO_REALIGN } from "${LOCAL_MODULES}/split_pairs.nf"

workflow ALIGN {

    take:
    blosumfile
    alignment_input
    clusters_split_ch
    long_dist
    medium_dist
    short_dist
    alignmentnum
    parse_batch_size
    realign_batch_size
    prevaln
    nofile

    main:

    blosumfile_ch = Channel.fromPath(blosumfile, checkIfExists: true).collect()

    if (prevaln) {
        prevaln_ch = Channel.fromPath(prevaln, type: 'dir', checkIfExists: true).collect()
    } else {
        prevaln_ch = Channel.fromPath(nofile).collect()
    }

    // the last argument is the protein similarity alignment.
    // if a prevaln folder is provided, the protein alignments present in each species pair subfolder will not be repeated.
    if (parse_batch_size > 0) {
        // Align protein pairs in batches of cluster parts of the same species pair, with MAFFT in-process.
        // Sorting the part files keeps the batches, and so the cache, stable on -resume.
        alignment_batches = alignment_input.groupTuple().flatMap{ combid, sp1s, sp2s, parts, dists ->
            parts.sort(false){ it.name }.collate(parse_batch_size).withIndex().collect{ batch, i -> [combid, i, sp1s[0], sp2s[0], batch, dists[0]] }
        }
        PARSE_IPA_PROT_ALN_BATCH(blosumfile_ch, alignment_batches, long_dist, medium_dist, short_dist, prevaln_ch)
        // one [comp_id, folder] per part, as PARSE_IPA_PROT_ALN emits them (a one-part batch emits a single path)
        aligned_subclusters_4_splitting = PARSE_IPA_PROT_ALN_BATCH.out.aligned_subclusters_4_splitting.flatMap{ comp_id, folders ->
            (folders instanceof List ? folders : [folders]).collect{ [comp_id, it] }
        }
        EXs_to_split = PARSE_IPA_PROT_ALN_BATCH.out.EXs_to_split.flatten()
    } else {
        PARSE_IPA_PROT_ALN(blosumfile_ch, alignment_input, long_dist, medium_dist, short_dist, prevaln_ch)
        aligned_subclusters_4_splitting = PARSE_IPA_PROT_ALN.out.aligned_subclusters_4_splitting
        EXs_to_split = PARSE_IPA_PROT_ALN.out.EXs_to_split
    }

    // Collapse EXs_to_split in batches of 500 files
    EXs_to_split_batches = EXs_to_split.toSortedList().flatten().buffer(size : 500, remainder: true)
    // Split exons pairs to realign
    SPLIT_EX_PAIRS_TO_REALIGN(EXs_to_split_batches, alignmentnum)
    EXs_to_realign_batches = SPLIT_EX_PAIRS_TO_REALIGN.out.EXs_to_realign_batches
    // Flatten the results from the previous batch run and combine with sp1 and sp2 information, using sp1-sp2 as key.
    EXs_to_realign_by_pair = EXs_to_realign_batches.flatten().map{[it.getName().toString().split("_")[0],it]}.groupTuple().join(clusters_split_ch)
    if (realign_batch_size > 0) {
        // Realign exons pairs (with multiple hits) in batches of part files of the same species pair,
        // with MAFFT in-process. Sorting the part files keeps the batches, and so the cache, stable on -resume.
        EXs_to_realign = EXs_to_realign_by_pair.flatMap{ comp_id, parts, sp1, sp2 ->
            parts.sort(false){ it.name }.collate(realign_batch_size).withIndex().collect{ batch, i -> [comp_id, i, batch, sp1, sp2] }
        }
        REALIGN_EX_PAIRS_BATCH(blosumfile_ch, EXs_to_realign)
        realigned_exons_4_merge = REALIGN_EX_PAIRS_BATCH.out.realigned_exons_4_merge.groupTuple().map{ comp_id, files -> [comp_id, files.flatten()] }
    } else {
        //  Realign exons pairs (with multiple hits), one task per part file
        REALIGN_EX_PAIRS(blosumfile_ch, EXs_to_realign_by_pair.transpose())
        realigned_exons_4_merge = REALIGN_EX_PAIRS.out.realigned_exons_4_merge.groupTuple()
    }
    // Combine all the aln_info with the realigned_exon_info for each species pair
    data_4_merge = aligned_subclusters_4_splitting.groupTuple().join(realigned_exons_4_merge)
    // Merge alignments information
    MERGE_PROT_EX_INT_ALN_INFO(data_4_merge)

    emit:
    folder_jscores = MERGE_PROT_EX_INT_ALN_INFO.out.folder_jscores
    aln_features = MERGE_PROT_EX_INT_ALN_INFO.out.aln_features
    exint_aln = MERGE_PROT_EX_INT_ALN_INFO.out.exint_aln

}
