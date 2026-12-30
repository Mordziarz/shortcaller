process STAR_INDEX {
    tag "$fasta.baseName"

    input:
    path fasta
    path gtf

    output:
    path "star_index_dir", emit: index

    script:
    """
    mkdir -p star_index_dir
    STAR --runMode genomeGenerate \
        --runThreadN ${task.cpus} \
        --genomeDir star_index_dir \
        --genomeFastaFiles ${fasta} \
        --genomeSAindexNbases ${params.star_sa_index_nbases} \
        --sjdbGTFfile ${gtf}
    """
}

process STAR {
    tag "$sample"

    input:
    tuple val(sample), val(group), path(reads)
    path genome_dir

    output:
    tuple val(sample), val(group), path("${sample}_Aligned.sortedByCoord.out.bam"), emit: bam
    path "${sample}_Log.final.out"                                                 , emit: log_final
    path "${sample}_Log.out"                                                       , emit: log_out
    path "${sample}_Log.progress.out"                                              , emit: log_progress

    script:
    """
    STAR --runThreadN ${task.cpus} \
        --genomeDir ${genome_dir} \
        --readFilesIn ${reads[0]} ${reads[1]} \
        --readFilesCommand gunzip -c \
        --outFileNamePrefix ${sample}_ \
        --outSAMmapqUnique 50 \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMunmapped Within \
        --outSAMstrandField intronMotif \
        --outFilterIntronMotifs RemoveNoncanonical \
        --outFilterType BySJout \
        --outFilterMultimapNmax 20 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverLmax 0.04 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000
    """
}

process BWA_INDEX {
    tag "$fasta.baseName"

    input:
    path fasta

    output:
    path "bwa_idx", emit: index

    script:
    """
    mkdir -p bwa_idx
    cp ${fasta} bwa_idx/
    bwa index bwa_idx/${fasta.name}
    """
}

process BWA_MEM {
    tag "$sample"

    input:
    tuple val(sample), val(group), path(reads)
    path fasta
    path bwa_idx

    output:
    tuple val(sample), val(group), path("${sample}.sam"), emit: sam

    script:
    """
    bwa mem -t ${task.cpus} -T 16 ${bwa_idx}/${fasta.name} ${reads[0]} ${reads[1]} > ${sample}.sam
    """
}
