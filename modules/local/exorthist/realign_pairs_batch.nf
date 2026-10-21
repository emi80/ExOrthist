process REALIGN_EX_PAIRS_BATCH {
    tag { "${comp_id}_${batch}" }
    label 'aligners_inproc'

    input:
    path blosumfile
    tuple val(comp_id), val(batch), path(EXs_to_realign), path(sp1), path(sp2)

    output:
    tuple val(comp_id), path("realigned_*"), emit: realigned_exons_4_merge

    script:
    // Same realigned_* files as one REALIGN_EX_PAIRS task per part file; --mafft-threads
    // matches the ${task.cpus} B3 passes to mafft under the 'aligners' label.
    """
    printf '%s\\n' ${EXs_to_realign} > parts.txt
    tmp=/dev/shm; [ -d "\$tmp" ] && [ -w "\$tmp" ] || tmp=\$PWD
    B3_realign_EX_pairs_batch.py ${sp1.name} ${sp2.name} \
    ${sp1}/${sp1.name}.exint ${sp2}/${sp2.name}.exint ${blosumfile} . \
    --parts-file parts.txt --workers ${task.cpus} --mafft-threads 2 --tmp \$tmp
    """
}
