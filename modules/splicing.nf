process PREPARE_RMATS {
    tag "prepare_rMATS"

    input:
    path samples_csv
    path bams

    output:
    path "b1.txt",      emit: b1
    path "b2.txt",      emit: b2
    path "g1_name.txt", emit: g1_name
    path "g2_name.txt", emit: g2_name
    path "*.csi",       emit: csi

    script:
    """
    for bam in *Aligned.sortedByCoord.out.bam; do
        samtools index -c "\$bam"
    done

    python3 - << 'EOF'
import csv
import os

groups_dict = {}
with open("${samples_csv}", mode='r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        sample = row['sample'].strip()
        group = row['group'].strip()
        groups_dict.setdefault(group, []).append(sample)

unique_groups = list(groups_dict.keys())
if len(unique_groups) < 2:
    raise ValueError("The samples.csv file must contain at least two different groups for comparison in rMATS!")

g1_name, g2_name = unique_groups[0], unique_groups[1]

with open("g1_name.txt", "w") as f_g1:
    f_g1.write(g1_name)
with open("g2_name.txt", "w") as f_g2:
    f_g2.write(g2_name)

def resolve_bams(samples):
    paths = []
    for s in samples:
        expected = f"{s}_Aligned.sortedByCoord.out.bam"
        if not os.path.exists(expected):
            raise FileNotFoundError(f"Expected BAM file not found for sample '{s}': {expected}")
        paths.append(expected)
    return paths

b1_paths = resolve_bams(groups_dict[g1_name])
b2_paths = resolve_bams(groups_dict[g2_name])

with open("b1.txt", "w") as f1:
    f1.write(",".join(b1_paths))
with open("b2.txt", "w") as f2:
    f2.write(",".join(b2_paths))

print(f"Group 1 (b1): {g1_name} -> {b1_paths}")
print(f"Group 2 (b2): {g2_name} -> {b2_paths}")
EOF
    """
}

process RMATS {
    tag "rMATS"

    input:
    path b1_txt
    path b2_txt
    path bams
    path csi
    path gtf
    val read_length
    val lib_type

    output:
    path "rmats_output/*", emit: results

    script:
    """
    mkdir -p tmp_rmats rmats_output

    sed -E "s|[^,]+|\${PWD}/&|g" ${b1_txt} > b1_abs.txt
    sed -E "s|[^,]+|\${PWD}/&|g" ${b2_txt} > b2_abs.txt

    rmats.py \
        --b1 b1_abs.txt \
        --b2 b2_abs.txt \
        --gtf ${gtf} \
        --od rmats_output \
        -t paired \
        --readLength ${read_length} \
        --cstat 0.05 \
        --libType ${lib_type} \
        --tmp tmp_rmats \
        --nthread ${task.cpus}
    """
}

process PLOT_SPLICING {
    tag "splicing_postprocessing"

    input:
    path rmats_files
    path samples_csv

    output:
    path "Splicing_significant_results.csv", emit: sig_splicing,  optional: true
    path "All_splicing_events.csv",          emit: all_splicing,  optional: true
    path "*.png",                            emit: plots,         optional: true
    path "*_sashimi.txt",                    emit: sashimi_files, optional: true

    script:
    """
    Rscript ${projectDir}/bin/splicing_postprocessing.R . ${samples_csv}
    """
}

process RMATS2SASHIMIPLOT {
    tag "Sashimi_${event_type}"

    input:
    path b1_txt
    path b2_txt
    path g1_file
    path g2_file
    path bams
    path csi
    tuple val(event_type), path(events_txt)

    output:
    path "sashimi_${event_type}_output", emit: plots, optional: true

    script:
    """
    L1=\$(tr -d '[:space:]' < ${g1_file})
    L2=\$(tr -d '[:space:]' < ${g2_file})

    sed -E "s|[^,]+|\${PWD}/&|g" ${b1_txt} > b1_abs.txt
    sed -E "s|[^,]+|\${PWD}/&|g" ${b2_txt} > b2_abs.txt

    if [ "\$(wc -l < ${events_txt})" -gt 1 ]; then
        B1_COUNT=\$(tr ',' '\\n' < b1_abs.txt | grep -v '^\$' | wc -l)
        B2_COUNT=\$(tr ',' '\\n' < b2_abs.txt | grep -v '^\$' | wc -l)

        B1_IDX=\$(seq -s, 1 \$B1_COUNT)
        B2_START=\$(( B1_COUNT + 1 ))
        B2_END=\$(( B1_COUNT + B2_COUNT ))
        B2_IDX=\$(seq -s, \$B2_START \$B2_END)

        echo "\${L1}: \${B1_IDX}" > groups.txt
        echo "\${L2}: \${B2_IDX}" >> groups.txt

        rmats2sashimiplot \
            --b1 b1_abs.txt \
            --b2 b2_abs.txt \
            -e ${events_txt} \
            --event-type ${event_type} \
            --l1 "\${L1}" \
            --l2 "\${L2}" \
            --group-info groups.txt \
            --exon_s 1 \
            --intron_s 5 \
            --font-size 10 \
            --color "#FFA726,#1976D2" \
            -o sashimi_${event_type}_output
    else
        echo "No significant events for ${event_type}, skipping plot generation."
        mkdir -p sashimi_${event_type}_output
    fi
    """
}
