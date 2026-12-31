process EXTRACT_IDS {
    tag "extract_ids"

    input:
    path genes_sig_file
    path splicing_csv

    output:
    path "target_ids.txt", emit: target_ids

    script:
    """
    if [ -f "${genes_sig_file}" ]; then
        awk -F';' 'NR>1 {print \$1}' "${genes_sig_file}" | tr -d '"' > degs_ids.txt
    else
        touch degs_ids.txt
    fi

    if [ -f "${splicing_csv}" ]; then
        awk -F';' 'NR>1 {print \$1}' "${splicing_csv}" | tr -d '"' > splic_ids.txt
    else
        touch splic_ids.txt
    fi

    cat degs_ids.txt splic_ids.txt | grep -v '^\\s*\$' | grep -v 'GeneID' | sort -u > target_ids.txt

    echo "Extracted unique IDs:"
    wc -l target_ids.txt
    """
}

process GFFREAD {
    tag "gffread"

    input:
    path target_ids
    path gtf
    path fasta

    output:
    path "target_transcripts.fa", emit: fasta

    script:
    """
    awk '{print "gene_id \\"" \$1 "\\""}' "${target_ids}" > patterns.txt

    grep -F -f patterns.txt "${gtf}" > filtered_annotation.gtf || true

    if [ ! -s filtered_annotation.gtf ]; then
        echo "Warning: No matching entries in GTF. Using the full file."
        cp "${gtf}" filtered_annotation.gtf
    fi

    python3 - "${fasta}" filtered_annotation.gtf filtered_annotation.valid.gtf << 'EOF'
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
    mv filtered_annotation.valid.gtf filtered_annotation.gtf

    gffread -w target_transcripts.fa -g "${fasta}" filtered_annotation.gtf

    echo "Number of extracted transcript sequences:"
    grep -c ">" target_transcripts.fa || echo "0"
    """
}

process CPC2 {
    tag "CPC2"

    input:
    path transcripts_fa

    output:
    path "cpc2_results.txt", emit: results

    script:
    """
    if [ -f "/opt/cpc2/bin/CPC2.py" ]; then
        CPC2_BIN="/opt/cpc2/bin/CPC2.py"
    else
        CPC2_BIN="CPC2.py"
    fi

    \$CPC2_BIN -i "${transcripts_fa}" -o cpc2_results
    """
}

process TRANSDECODER {
    tag "TransDecoder_ORFs"

    input:
    path transcripts_fa

    output:
    path "target_transcripts.fa.transdecoder_dir", emit: orfs_dir

    script:
    """
    if command -v TransDecoder.LongOrfs >/dev/null 2>&1; then
        TD_LONG="TransDecoder.LongOrfs"
    elif [ -f "/opt/conda/opt/transdecoder/TransDecoder.LongOrfs" ]; then
        TD_LONG="/opt/conda/opt/transdecoder/TransDecoder.LongOrfs"
    else
        TD_LONG="perl /opt/conda/opt/transdecoder/util/TransDecoder.LongOrfs"
    fi

    \$TD_LONG -t "${transcripts_fa}"
    """
}

process SPLICING_CONSEQUENCE {
    tag "splicing_consequences"

    input:
    path gtf_file
    path longest_orfs_dir
    path sig_splicing
    path cpc2_file
    path all_splicing

    output:
    path "consequence_matrix.csv",     emit: matrix
    path "splicing_consequence_*.png", emit: plots, optional: true

    script:
    """
    mkdir -p output_consequences

    Rscript ${projectDir}/bin/splicing_consequences.R \\
        "${gtf_file}" \\
        "${longest_orfs_dir}/longest_orfs.gff3" \\
        "${sig_splicing}" \\
        "${cpc2_file}" \\
        "${all_splicing}" \\
        "output_consequences"

    if [ -d "output_consequences" ]; then
        cp -r output_consequences/* .
    fi
    """
}
