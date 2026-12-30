nextflow.enable.dsl=2

include { FASTQC as FASTQC_RAW; FASTQC as FASTQC_TRIM; FASTP; MULTIQC                              } from './modules/qc'
include { STAR_INDEX; STAR; BWA_INDEX; BWA_MEM                                                     } from './modules/alignment'
include { STRINGTIE_RUN; STRINGTIE_MERGE; CDS_UTR_ANNOTATION                                       } from './modules/transcriptome'
include { FEATURECOUNTS; RUN_DESEQ2; PLOT_EXPRESSION; DEGS_DELS_HYBRID                             } from './modules/expression'
include { PREPARE_RMATS; RMATS; PLOT_SPLICING; RMATS2SASHIMIPLOT                                   } from './modules/splicing'
include { EXTRACT_IDS; GFFREAD; CPC2; TRANSDECODER; SPLICING_CONSEQUENCE                           } from './modules/annotation'
include { CIRI2                                                                                    } from './modules/circrna'
include { DEDUP_SNV_BAM; FREEBAYES; GENOTYPE_VARIANTS; SNPEFF; VCF_TO_MATRIX; SNV_POSTPROCESSING   } from './modules/variants'
include { APA_PREPARE_3UTR; BAM_TO_BEDGRAPH; DAPARS2; APA_POSTPROCESSING                           } from './modules/apa'

workflow {
    if (!params.sample_table) error "Missing required parameter: --sample_table."
    if (!params.fasta)        error "Missing required parameter: --fasta."
    if (!params.gtf)          error "Missing required parameter: --gtf."

    sample_table_ch = Channel.fromPath(params.sample_table, checkIfExists: true).first()
    fasta_ch        = Channel.fromPath(params.fasta, checkIfExists: true).first()
    gtf_ch          = Channel.fromPath(params.gtf, checkIfExists: true).first()

    input_ch = Channel
        .fromPath(params.sample_table, checkIfExists: true)
        | splitCsv(header: true)
        | map { row ->
            if (!row.sample || !row.fastq_1 || !row.fastq_2 || !row.group) {
                error "Error in CSV file! Required headers: sample, fastq_1, fastq_2, group"
            }
            return [
                row.sample,
                row.group,
                [ file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true) ]
            ]
        }

    // 1. QC & Trimming
    FASTQC_RAW(input_ch)
    FASTP(input_ch)

    fastq_trim_ch = FASTP.out.reads.map { sample, group, r1, r2 ->
        [ sample, group, [ r1, r2 ] ]
    }

    FASTQC_TRIM(fastq_trim_ch)

    // 2. Alignment
    STAR_INDEX(fasta_ch, gtf_ch)
    STAR(fastq_trim_ch, STAR_INDEX.out.index)

    BWA_INDEX(fasta_ch)
    BWA_MEM(fastq_trim_ch, fasta_ch, BWA_INDEX.out.index)

    // 3. Transcriptome Assembly & CDS/UTR Annotation
    stringtie_ready_ch = STAR.out.bam
        .combine(gtf_ch)
        .combine(Channel.value(params.strand))

    STRINGTIE_RUN(stringtie_ready_ch)
    STRINGTIE_MERGE(
        STRINGTIE_RUN.out.gtf.map { sample, gtf -> gtf }.collect(),
        gtf_ch,
        params.strand
    )

    merged_gtf_ch = STRINGTIE_MERGE.out.merged_gtf

    CDS_UTR_ANNOTATION(merged_gtf_ch, fasta_ch)

    // 4. Expression & Differential Expression
    all_bams_ch = STAR.out.bam.map { sample, group, bam -> bam }.collect()

    FEATURECOUNTS(all_bams_ch, merged_gtf_ch)
    RUN_DESEQ2(FEATURECOUNTS.out.counts, sample_table_ch)

    // MultiQC
    multiqc_input_ch = FASTQC_RAW.out.html_zip
        .mix(
            FASTQC_TRIM.out.html_zip,
            FASTP.out.json,
            STAR.out.log_final,
            FEATURECOUNTS.out.summary
        )
        .collect()

    MULTIQC(multiqc_input_ch)

    // 5. Alternative Splicing
    PREPARE_RMATS(sample_table_ch, all_bams_ch)

    RMATS(
        PREPARE_RMATS.out.b1,
        PREPARE_RMATS.out.b2,
        all_bams_ch,
        PREPARE_RMATS.out.csi,
        merged_gtf_ch,
        params.trim_minlen,
        params.rmats_lib_type
    )

    PLOT_SPLICING(RMATS.out.results, sample_table_ch)

    PLOT_EXPRESSION(
        FEATURECOUNTS.out.counts,
        sample_table_ch,
        PLOT_SPLICING.out.sig_splicing
    )

    sashimi_ch = PLOT_SPLICING.out.sashimi_files
        .flatten()
        .map { f ->
            def type = f.name.replaceAll('_sashimi.txt', '')
            return tuple(type, f)
        }

    RMATS2SASHIMIPLOT(
        PREPARE_RMATS.out.b1,
        PREPARE_RMATS.out.b2,
        PREPARE_RMATS.out.g1_name,
        PREPARE_RMATS.out.g2_name,
        all_bams_ch,
        PREPARE_RMATS.out.csi.collect(),
        sashimi_ch
    )

    // 6. Functional Annotation & Splicing Consequences
    EXTRACT_IDS(RUN_DESEQ2.out.genes_sig, PLOT_SPLICING.out.sig_splicing)
    GFFREAD(EXTRACT_IDS.out.target_ids, merged_gtf_ch, fasta_ch)
    CPC2(GFFREAD.out.fasta)
    TRANSDECODER(GFFREAD.out.fasta)

    SPLICING_CONSEQUENCE(
        merged_gtf_ch,
        TRANSDECODER.out.orfs_dir,
        PLOT_SPLICING.out.sig_splicing,
        CPC2.out.results,
        PLOT_SPLICING.out.all_splicing
    )

    DEGS_DELS_HYBRID(
        RUN_DESEQ2.out.genes_sig,
        RUN_DESEQ2.out.expression,
        CPC2.out.results,
        merged_gtf_ch,
        sample_table_ch
    )

    // 7. circRNA
    ciri_ready_ch = BWA_MEM.out.sam.combine(fasta_ch)
    CIRI2(ciri_ready_ch, merged_gtf_ch)

    // 8. Variants (SNV)
    snv_bam_input_ch = STAR.out.bam.map { sample, group, bam ->
        [ [ id: sample, group: group ], bam ]
    }

    if (params.dedup_snv) {
        DEDUP_SNV_BAM(snv_bam_input_ch)
        snv_bams_tuple_ch = DEDUP_SNV_BAM.out.bam
    } else {
        snv_bams_tuple_ch = snv_bam_input_ch
    }

    FREEBAYES(snv_bams_tuple_ch, fasta_ch)

    GENOTYPE_VARIANTS(
        FREEBAYES.out.vcf.map { meta, vcf -> vcf }.collect(),
        snv_bams_tuple_ch.map { meta, bam -> bam }.collect(),
        fasta_ch
    )

    SNPEFF(
        GENOTYPE_VARIANTS.out.vcf,
        CDS_UTR_ANNOTATION.out.gff3,
        fasta_ch
    )

    VCF_TO_MATRIX(SNPEFF.out.vcf, SNPEFF.out.index)

    SNV_POSTPROCESSING(
        VCF_TO_MATRIX.out.matrix,
        sample_table_ch,
        merged_gtf_ch,
        params.snv_min_dp,
        params.snv_max_rpbz,
        params.snv_splice_flank
    )

    // 9. Alternative Polyadenylation (APA)
    if (params.run_apa) {
        APA_PREPARE_3UTR(CDS_UTR_ANNOTATION.out.gff3, merged_gtf_ch)
        BAM_TO_BEDGRAPH(STAR.out.bam)

        DAPARS2(
            APA_PREPARE_3UTR.out.utr_bed,
            APA_PREPARE_3UTR.out.chr_list,
            BAM_TO_BEDGRAPH.out.bedgraph.collect(),
            BAM_TO_BEDGRAPH.out.depth.collect(),
            sample_table_ch,
            params.apa_cov_threshold
        )

        APA_POSTPROCESSING(
            DAPARS2.out.results,
            sample_table_ch,
            params.apa_delta_pdui,
            params.apa_padj
        )
    }
}
