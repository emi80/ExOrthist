process PARSE_IPA_PROT_ALN_BATCH {
    tag { "${combid}_${batch}" }
    label 'aligners_inproc'

    input:
    path blosumfile
    tuple val(combid), val(batch), path(sp1), path(sp2), path(cls_part_files), val(dist_range)
    val long_dist
    val medium_dist
    val short_dist
    path prevaln

    output:
    tuple val("${sp1.name}-${sp2.name}"), path("${sp1.name}-${sp2.name}-*"), emit: aligned_subclusters_4_splitting
    path "${sp1.name}-${sp2.name}_EXs_to_split_part_*.txt", emit: EXs_to_split

    script:
    // Same outputs as one PARSE_IPA_PROT_ALN task per part file; the trailing 2 is the
    // ${task.cpus} B1 passes to mafft under the 'aligners' label (used only for pairs that
    // fall back to the mafft executable).
    def prev_alignments = prevaln.name != 'NO_FILE' ? "--prevaln ${prevaln}" : ''
    def dist_range_par

    switch(dist_range) {
        case "long":
            dist_range_par = long_dist.split(",")
            break
        case "medium":
            dist_range_par = medium_dist.split(",")
            break
        case "short":
            dist_range_par = short_dist.split(",")
            break
    }

    """
    printf '%s\\n' ${cls_part_files} > parts.txt
    tmp=/dev/shm; [ -d "\$tmp" ] && [ -w "\$tmp" ] || tmp=\$PWD
    B1_parse_IPA_prot_aln_batch.py ${sp1.name} ${sp2.name} ${sp1} ${sp2} ${blosumfile} ${dist_range_par[3]} 2 \
    --parts-file parts.txt --workers ${task.cpus} --tmp \$tmp ${prev_alignments}
    """
}
