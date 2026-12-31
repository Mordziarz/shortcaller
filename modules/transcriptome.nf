process STRINGTIE_RUN {
    tag "$sample"

    input:
    tuple val(sample), val(group), path(bam), path(gtf), val(strand_flag)

    output:
    tuple val(sample), path("${sample}.gtf"), emit: gtf

    script:
    """
    stringtie ${bam} -p ${task.cpus} --${strand_flag} -G ${gtf} -o ${sample}.gtf -l ${sample}
    """
}

process STRINGTIE_MERGE {
    tag "stringtie_merge"

    input:
    path gtf_files
    path ref_gtf, stageAs: 'ref_annotation.gtf'
    val strand_flag

    output:
    path "stringtie_merged.gtf", emit: merged_gtf

    script:
    """
    ls *.gtf | grep -vx 'ref_annotation.gtf' > mergelist.txt
    stringtie --merge -p ${task.cpus} --${strand_flag} -G ref_annotation.gtf -o stringtie_merged.gtf -l CL mergelist.txt
    """
}

process CDS_UTR_ANNOTATION {
    tag "TransDecoder_genome"

    input:
    path merged_gtf
    path fasta

    output:
    path "genome.transdecoder.gff3", emit: gff3

    script:
    """
    python3 - "${fasta}" "${merged_gtf}" filtered_merged.gtf << 'EOF'
import sys
fasta_path, gtf_path, out_path = sys.argv[1:4]
valid = set()
with open(fasta_path) as f:
    for line in f:
        if line.startswith(">"):
            valid.add(line[1:].strip().split()[0])
with open(gtf_path) as fin, open(out_path, "w") as fout:
    for line in fin:
        if line.startswith("#") or line.split("\\t", 1)[0] in valid:
            fout.write(line)
EOF

    gffread -w transcriptome.fa -g "${fasta}" filtered_merged.gtf

    if [ -f "/opt/conda/opt/transdecoder/util/gtf_to_alignment_gff3.pl" ]; then
        CONV_SCRIPT="/opt/conda/opt/transdecoder/util/gtf_to_alignment_gff3.pl"
        MAP_SCRIPT="/opt/conda/opt/transdecoder/util/cdna_alignment_orf_to_genome_orf.pl"
    else
        CONV_SCRIPT="gtf_to_alignment_gff3.pl"
        MAP_SCRIPT="cdna_alignment_orf_to_genome_orf.pl"
    fi

    if command -v TransDecoder.LongOrfs >/dev/null 2>&1; then
        TD_LONG="TransDecoder.LongOrfs"
        TD_PRED="TransDecoder.Predict"
    elif [ -f "/opt/conda/opt/transdecoder/TransDecoder.LongOrfs" ]; then
        TD_LONG="/opt/conda/opt/transdecoder/TransDecoder.LongOrfs"
        TD_PRED="/opt/conda/opt/transdecoder/TransDecoder.Predict"
    else
        TD_LONG="/opt/conda/opt/transdecoder/util/TransDecoder.LongOrfs"
        TD_PRED="/opt/conda/opt/transdecoder/util/TransDecoder.Predict"
    fi

    \$CONV_SCRIPT filtered_merged.gtf > transcripts.gff3

    \$TD_LONG -t transcriptome.fa
    \$TD_PRED -t transcriptome.fa --single_best_only

    \$MAP_SCRIPT \
        transcriptome.fa.transdecoder.gff3 \
        transcripts.gff3 \
        transcriptome.fa > genome.transdecoder.gff3
    """
}

