#!/usr/bin/env python3
"""Convert TransDecoder genome GFF3 + StringTie merged GTF to BED12 and gene_symbol_map for DaPars2."""

import re
import sys
from collections import defaultdict


def parse_gtf_tx_to_gene(gtf_path):
    tx_to_gene = {}
    re_gene = re.compile(r'gene_id\s+"([^"]+)"')
    re_tx = re.compile(r'transcript_id\s+"([^"]+)"')

    with open(gtf_path, "r") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attrs = parts[8]
            m_tx = re_tx.search(attrs)
            m_gene = re_gene.search(attrs)
            if m_tx and m_gene:
                tx_to_gene[m_tx.group(1)] = m_gene.group(1)
    return tx_to_gene


def parse_gff3_attrs(attr_str):
    attrs = {}
    for item in attr_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs


def main():
    if len(sys.argv) < 5:
        sys.exit(
            "Usage: prepare_dapars_annotation.py <genome.transdecoder.gff3> "
            "<stringtie_merged.gtf> <out_gene_model.bed> <out_gene_symbol_map.tsv>"
        )

    gff3_path, gtf_path, out_bed, out_map = sys.argv[1:5]
    tx_to_gene = parse_gtf_tx_to_gene(gtf_path)

    mrna_meta = {}
    exons_by_mrna = defaultdict(list)
    cds_by_mrna = defaultdict(list)

    with open(gff3_path, "r") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            chrom, _, ftype, start_s, end_s, _, strand, _, attr_str = parts
            if strand not in ("+", "-"):
                continue

            start = int(start_s) - 1  # GFF3 1-based -> BED 0-based
            end = int(end_s)
            if end <= start:
                continue

            attrs = parse_gff3_attrs(attr_str)

            if ftype == "mRNA":
                mrna_id = attrs.get("ID")
                parent_id = attrs.get("Parent", "")
                if mrna_id:
                    mrna_meta[mrna_id] = (chrom, strand, parent_id)
            elif ftype == "exon":
                for parent in attrs.get("Parent", "").split(","):
                    if parent:
                        exons_by_mrna[parent].append((start, end))
            elif ftype == "CDS":
                for parent in attrs.get("Parent", "").split(","):
                    if parent:
                        cds_by_mrna[parent].append((start, end))

    bed_records = []
    symbol_rows = []

    for mrna_id, (chrom, strand, parent_id) in mrna_meta.items():
        exons = sorted(set(exons_by_mrna.get(mrna_id, [])))
        cds_list = cds_by_mrna.get(mrna_id, [])
        if not exons or not cds_list:
            continue

        tx_start = exons[0][0]
        tx_end = exons[-1][1]
        cds_start = min(s for s, _ in cds_list)
        cds_end = max(e for _, e in cds_list)

        if not (tx_start <= cds_start < cds_end <= tx_end):
            continue

        # Merge any accidentally overlapping exons
        merged_exons = [exons[0]]
        for s, e in exons[1:]:
            prev_s, prev_e = merged_exons[-1]
            if s <= prev_e:
                merged_exons[-1] = (prev_s, max(prev_e, e))
            else:
                merged_exons.append((s, e))

        block_count = len(merged_exons)
        block_sizes = ",".join(str(e - s) for s, e in merged_exons)
        block_starts = ",".join(str(s - tx_start) for s, _ in merged_exons)

        base_tx = re.sub(r"\.p\d+$", "", mrna_id)
        gene_id = tx_to_gene.get(base_tx)
        if not gene_id:
            gene_id = parent_id.split("~~")[0] if "~~" in parent_id else base_tx

        # DaPars2 uses '|' internally as field delimiter
        clean_mrna_id = mrna_id.replace("|", "_")
        clean_gene_id = gene_id.replace("|", "_")

        bed_records.append(
            (
                chrom,
                tx_start,
                tx_end,
                clean_mrna_id,
                0,
                strand,
                cds_start,
                cds_end,
                0,
                block_count,
                block_sizes,
                block_starts,
            )
        )
        symbol_rows.append((clean_mrna_id, clean_gene_id))

    bed_records.sort(key=lambda r: (r[0], r[1], r[2]))

    with open(out_bed, "w") as f_bed:
        for rec in bed_records:
            f_bed.write("\t".join(map(str, rec)) + "\n")

    with open(out_map, "w") as f_map:
        for tx_id, g_id in symbol_rows:
            f_map.write(f"{tx_id}\t{g_id}\n")

    print(f"Prepared {len(bed_records)} coding transcript models for DaPars2.")


if __name__ == "__main__":
    main()
