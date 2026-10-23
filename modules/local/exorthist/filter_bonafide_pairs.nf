process FILTER_BONAFIDE_PAIRS {
    // only the lists of removed pairs are published, not the (large) filtered copy
    publishDir "${params.output}", mode: params.publish_dir_mode, pattern: "removed_bonafide_*.tab"

    input:
    path bonafide_pairs
    path clusterfile

    output:
    path "bonafide_pairs.same_orthogroup.tab", emit: bonafide_pairs
    path "removed_bonafide_cross_orthogroup.tab"
    path "removed_bonafide_missing_gene.tab"

    script:
    // Exon orthology is only defined within gene orthogroups: exon pairs from protein alignments always
    // satisfy that, but liftover (bona-fide) pairs come from genome coordinates and need not. D1 files a pair
    // under gene 1's orthogroup, or gene 2's when gene 1 is missing from the cluster file, so such pairs pull
    // exons into another gene's orthogroup (or into several). Keep a pair only if both genes are in the
    // cluster file and in the same orthogroup. Line 1 is always kept: C3 reads it but C5 skips it as a header.
    """
    zcat -f ${clusterfile} | awk -F'\\t' -v cross=removed_bonafide_cross_orthogroup.tab -v miss=removed_bonafide_missing_gene.tab '
        NR==FNR { og[\$3]=\$1; next }
        FNR==1 { print; k++; next }
        { a=og[\$1]; b=og[\$3]
          if (a=="" || b=="") { print > miss; m++ }
          else if (a!=b) { print > cross; x++ }
          else { print; k++ } }
        END { printf "bona-fide pairs kept %d, removed %d cross-orthogroup and %d with a gene missing from the cluster file\\n", k, x+0, m+0 > "/dev/stderr" }' \\
        - ${bonafide_pairs} > bonafide_pairs.same_orthogroup.tab
    touch removed_bonafide_cross_orthogroup.tab removed_bonafide_missing_gene.tab
    """
}
