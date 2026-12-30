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
    path gtf
    path fasta

    output:
    path "genome.transdecoder.gff3",        emit: gff3
    path "transcriptome.fa.transdecoder.cds", emit: cds
    path "transcriptome.fa.transdecoder.pep", emit: pep

    script:
    """
    gffread -w transcriptome.fa -g ${fasta} ${gtf}

    if [ -f "/opt/conda/opt/transdecoder/util/gtf_to_alignment_gff3.pl" ]; then
        CONV_SCRIPT="/opt/conda/opt/transdecoder/util/gtf_to_alignment_gff3.pl"
        MAP_SCRIPT="/opt/conda/opt/transdecoder/util/cdna_alignment_orf_to_genome_orf.pl"
    else
        CONV_SCRIPT="gtf_to_alignment_gff3.pl"
        MAP_SCRIPT="cdna_alignment_orf_to_genome_orf.pl"
    fi

    \$CONV_SCRIPT ${gtf} > transcripts.gff3

    /opt/conda/opt/transdecoder/util/TransDecoder.LongOrfs -t transcriptome.fa
    /opt/conda/opt/transdecoder/util/TransDecoder.Predict -t transcriptome.fa --single_best_only

    \$MAP_SCRIPT \
        transcriptome.fa.transdecoder.gff3 \
        transcripts.gff3 \
        transcriptome.fa > genome.transdecoder.gff3
    """
}
