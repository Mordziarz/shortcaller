process DEDUP_SNV_BAM {
    tag "$meta.id"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.dedup.bam"), emit: bam

    script:
    """
    samtools collate -@ ${task.cpus} -O -u ${bam} tmp_collate_${meta.id} | \
        samtools fixmate -@ ${task.cpus} -m -u - - | \
        samtools sort -@ ${task.cpus} -m 512M -T tmp_sort_${meta.id} -u - | \
        samtools markdup -@ ${task.cpus} -r - ${meta.id}.dedup.bam
    """
}

process FREEBAYES {
    tag "$meta.id"

    input:
    tuple val(meta), path(bam)
    path fasta

    output:
    tuple val(meta), path("${meta.id}_variants.vcf"), emit: vcf

    script:
    """
    if [ ! -f "${fasta}.fai" ]; then
        samtools faidx ${fasta}
    fi

    samtools index -c -@ ${task.cpus} ${bam}

    freebayes -f ${fasta} \
        --min-mapping-quality 20 \
        --min-base-quality 20 \
        --min-coverage ${params.snv_min_dp} \
        --min-alternate-count 2 \
        --limit-coverage 1000 \
        ${bam} > ${meta.id}_variants.vcf
    """
}

process GENOTYPE_VARIANTS {
    tag "genotype_variants"

    input:
    path vcfs
    path bams
    path fasta

    output:
    path "genotyped_variants.vcf.gz",     emit: vcf
    path "genotyped_variants.vcf.gz.csi", emit: index

    script:
    """
    if [ ! -f "${fasta}.fai" ]; then
        samtools faidx ${fasta}
    fi

    # Extract unique candidate SNV sites (CHROM, POS) across all per-sample FreeBayes VCFs
    for vcf in *.vcf; do
        awk -F'\\t' '!/^#/ && length(\$4)==1 {
            n = split(\$5, alts, ",");
            for (i=1; i<=n; i++) {
                if (length(alts[i]) == 1) {
                    print \$1 "\\t" \$2;
                    break;
                }
            }
        }' "\$vcf"
    done | sort -k1,1 -k2,2n -u > sites.tsv

    # Index BAMs and build ordered BAM list + clean sample names matching samples.csv
    : > bam_list.txt
    : > sample_names.txt
    for bam in *.bam; do
        if [ ! -f "\${bam}.csi" ] && [ ! -f "\${bam}.bai" ]; then
            samtools index -c -@ ${task.cpus} "\$bam"
        fi
        echo "\$bam" >> bam_list.txt
        s=\$(basename "\$bam")
        s=\${s%_Aligned.sortedByCoord.out.bam}
        s=\${s%.dedup.bam}
        echo "\$s" >> sample_names.txt
    done

    if [ ! -s sites.tsv ]; then
        echo "No candidate SNV sites found across samples. Creating empty VCF."
        {
            echo "##fileformat=VCFv4.2"
            echo -n -e "#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT"
            while read -r s; do
                echo -n -e "\\t\${s}"
            done < sample_names.txt
            echo ""
        } | bgzip -c > genotyped_variants.vcf.gz
        bcftools index -c genotyped_variants.vcf.gz
    else
        # Joint pileup & genotyping across ALL BAMs at candidate sites (fills real DP/AD for 0/0 samples)
        bcftools mpileup \
            --threads ${task.cpus} \
            -f ${fasta} \
            -b bam_list.txt \
            -R sites.tsv \
            -T sites.tsv \
            -q 20 \
            -Q 20 \
            -d 1000 \
            -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
            -O u \
        | bcftools call \
            --threads ${task.cpus} \
            -m -A \
            -O u \
        | bcftools norm \
            --threads ${task.cpus} \
            -m -any \
            -c w \
            -f ${fasta} \
            -O u \
        | bcftools view \
            --threads ${task.cpus} \
            -v snps \
            -O z \
            -o temp_genotyped.vcf.gz

        bcftools reheader -s sample_names.txt -o genotyped_variants.vcf.gz temp_genotyped.vcf.gz
        bcftools index -c genotyped_variants.vcf.gz
        rm -f temp_genotyped.vcf.gz
    fi
    """
}

process SNPEFF {
    tag "SnpEff"

    input:
    path vcf
    path gff
    path fasta

    output:
    path "annotated_variants.vcf.gz",     emit: vcf
    path "annotated_variants.vcf.gz.csi", emit: index
    path "snpEff_summary.html",           emit: html

    script:
    def avail_mem = task.memory ? task.memory.toGiga().toInteger() : 16
    def java_gb   = Math.max(1, Math.min(64, avail_mem >= 18 ? avail_mem - 2 : avail_mem - 1))
    def java_mem  = "-Xmx${java_gb}g"

    """
    mkdir -p data/my_organism

    cp ${fasta} data/my_organism/sequences.fa
    cp ${gff} data/my_organism/genes.gff

    echo "my_organism.genome : my_organism" >> snpEff.config

    snpEff ${java_mem} build -gff3 -v -noCheckCds -noCheckProtein my_organism
    snpEff ${java_mem} -v my_organism ${vcf} > temp_annotated.vcf

    bgzip -c temp_annotated.vcf > annotated_variants.vcf.gz
    bcftools index -c annotated_variants.vcf.gz
    rm -f temp_annotated.vcf
    """
}

process VCF_TO_MATRIX {
    tag "vcf_to_matrix"

    input:
    path annotated_vcf
    path annotated_index

    output:
    path "variants_matrix.tsv", emit: matrix

    script:
    """
    echo -n -e "CHROM\\tPOS\\tREF\\tALT\\tRPBZ\\tANN" > header.txt

    bcftools query -l ${annotated_vcf} | while read -r sample; do
        echo -n -e "\\t\${sample}_GT\\t\${sample}_DP\\t\${sample}_AD\\t\${sample}_SP" >> header.txt
    done
    echo "" >> header.txt

    if [ -z "\$(bcftools view -H ${annotated_vcf} | head -n 1)" ]; then
        cp header.txt variants_matrix.tsv
    else
        if bcftools view -h ${annotated_vcf} | grep -q 'ID=RPBZ'; then
            RPBZ_FIELD="%INFO/RPBZ"
        elif bcftools view -h ${annotated_vcf} | grep -q 'ID=RPB'; then
            RPBZ_FIELD="%INFO/RPB"
        else
            RPBZ_FIELD="."
        fi

        bcftools query \
            -f "%CHROM\\t%POS\\t%REF\\t%ALT\\t\${RPBZ_FIELD}\\t%INFO/ANN[\\t%GT\\t%DP\\t%AD\\t%SP]\\n" \
            ${annotated_vcf} > data.txt

        cat header.txt data.txt > variants_matrix.tsv
    fi
    """
}

process SNV_POSTPROCESSING {
    tag "snv_postprocessing"

    input:
    path variants_matrix
    path samples_csv
    path merged_gtf
    val min_dp
    val max_rpbz
    val splice_flank

    output:
    path "All_snv.csv",                 emit: all_snv
    path "SNV_significant_results.csv", emit: sig_snv_results, optional: true
    path "*.png",                       emit: plots,           optional: true

    script:
    """
    Rscript ${projectDir}/bin/snv_postprocessing.R \
        "${variants_matrix}" \
        "${samples_csv}" \
        "${merged_gtf}" \
        "${min_dp}" \
        "${max_rpbz}" \
        "${splice_flank}"
    """
}
