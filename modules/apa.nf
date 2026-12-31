process APA_PREPARE_3UTR {
    tag "DaPars2_3UTR_annotation"

    input:
    path transdecoder_gff3
    path merged_gtf

    output:
    path "extracted_3UTR.bed", emit: utr_bed
    path "chr_list.txt",       emit: chr_list
    path "gene_model.bed",     emit: gene_model_bed

    script:
    """
    python3 ${projectDir}/bin/prepare_dapars_annotation.py \
        "${transdecoder_gff3}" \
        "${merged_gtf}" \
        gene_model.bed \
        gene_symbol_map.tsv

    if [ -s gene_model.bed ]; then
        python3 /opt/DaPars2/src/DaPars_Extract_Anno.py \
            -b gene_model.bed \
            -s gene_symbol_map.tsv \
            -o extracted_3UTR.bed
    else
        touch extracted_3UTR.bed
    fi

    if [ -s extracted_3UTR.bed ]; then
        cut -f1 extracted_3UTR.bed | sort -u > chr_list.txt
    else
        touch chr_list.txt
    fi
    """
}

process BAM_TO_BEDGRAPH {
    tag "$sample"

    input:
    tuple val(sample), val(group), path(bam)

    output:
    path "${sample}.bedgraph",  emit: bedgraph
    path "${sample}.depth.txt", emit: depth

    script:
    """
    samtools view -@ ${task.cpus} -b -q 20 -F 2308 "${bam}" \\
        | bedtools genomecov -bg -split -ibam stdin > "${sample}.bedgraph"

    MAPPED=\$(samtools view -@ ${task.cpus} -c -q 20 -F 2308 "${bam}")
    printf "%s\\t%s\\n" "${sample}.bedgraph" "\$MAPPED" > "${sample}.depth.txt"
    """
}


process DAPARS2 {
    tag "DaPars2"

    input:
    path utr_bed
    path chr_list
    path bedgraphs
    path depths
    path samples_csv
    val cov_threshold

    output:
    path "dapars2_all_chr.tsv", emit: results

    script:
    """
    if [ ! -s "${utr_bed}" ] || [ ! -s "${chr_list}" ]; then
        echo "No 3' UTR annotations extracted. Producing empty DaPars2 output."
        touch dapars2_all_chr.tsv
        exit 0
    fi

    python3 - << 'EOF'
import csv
import os

samples = []
with open("${samples_csv}", "r") as fh:
    for row in csv.DictReader(fh):
        s = row["sample"].strip()
        if s and s not in samples:
            samples.append(s)

depth_map = {}
for s in samples:
    depth_file = f"{s}.depth.txt"
    if os.path.exists(depth_file):
        with open(depth_file) as df:
            for line in df:
                parts = line.strip().split("\\t")
                if len(parts) >= 2:
                    depth_map[parts[0]] = parts[1]

wig_files = []
with open("mapping_wig_location_with_depth.txt", "w") as out_d:
    for s in samples:
        bg = f"{s}.bedgraph"
        if os.path.exists(bg) and bg in depth_map:
            wig_files.append(bg)
            out_d.write(f"{bg}\\t{depth_map[bg]}\\n")

if not wig_files:
    raise RuntimeError("No valid bedGraph + depth pairs found for DaPars2!")

with open("dapars2_config.txt", "w") as cfg:
    cfg.write("Annotated_3UTR=${utr_bed}\\n")
    cfg.write("Aligned_Wig_files=" + ",".join(wig_files) + "\\n")
    cfg.write("Output_directory=dapars2_out\\n")
    cfg.write("Output_result_file=dapars2_res\\n")
    cfg.write("Coverage_threshold=${cov_threshold}\\n")
    cfg.write("Num_Threads=${task.cpus}\\n")
    cfg.write("sequencing_depth_file=mapping_wig_location_with_depth.txt\\n")
EOF

    python3 /opt/DaPars2/src/DaPars2_Multi_Sample_Multi_Chr.py dapars2_config.txt "${chr_list}"

    python3 - << 'EOF'
import glob

res_files = sorted(glob.glob("dapars2_out*/dapars2_res_result_temp.*.txt"))
if not res_files:
    res_files = sorted(glob.glob("dapars2_out*/**/*result_temp*.txt", recursive=True))

header_written = False
with open("dapars2_all_chr.tsv", "w") as out_fh:
    for rf in res_files:
        with open(rf, "r") as in_fh:
            lines = [ln for ln in in_fh if ln.strip()]
            if len(lines) < 2:
                continue
            if not header_written:
                out_fh.write(lines[0])
                header_written = True
            for ln in lines[1:]:
                out_fh.write(ln)
EOF
    """
}

process APA_POSTPROCESSING {
    tag "apa_postprocessing"

    input:
    path dapars_results
    path samples_csv
    val delta_pdui
    val padj_cutoff

    output:
    path "All_apa.csv",                 emit: all_apa
    path "APA_significant_results.csv", emit: sig_apa
    path "*.png",                       emit: plots, optional: true

    script:
    """
    Rscript ${projectDir}/bin/apa_postprocessing.R \
        "${dapars_results}" \
        "${samples_csv}" \
        "${delta_pdui}" \
        "${padj_cutoff}"
    """
}
