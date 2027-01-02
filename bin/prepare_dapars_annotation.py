#!/usr/bin/env python3
"""Convert TransDecoder genome GFF3 + StringTie merged GTF to BED12 and gene_symbol_map for DaPars2.

Keeps one representative coding transcript per gene (primary ORF, uninterrupted
single-exon 3' UTR >= 150 bp, longest 3' UTR) to avoid redundant isoform testing
and intronic 3' UTR artifacts.
"""

import re
import sys
from collections import defaultdict


MIN_3UTR_LEN = 150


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

    best_by_gene = {}
    n_secondary = 0
    n_intronic_utr = 0
    n_short_utr = 0

    for mrna_id, (chrom, strand, parent_id) in mrna_meta.items():
        # Skip secondary TransDecoder ORFs (.p2, .p3, ...)
        m_orf = re.search(r"\.p(\d+)$", mrna_id)
        if m_orf and int(m_orf.group(1)) > 1:
            n_secondary += 1
            continue

        exons = sorted(set(exons_by_mrna.get(mrna_id, [])))
        cds_list = cds_by_mrna.get(mrna_id, [])
        if not exons or not cds_list:
            continue

        # Merge any accidentally overlapping exons
        merged_exons = [exons[0]]
        for s, e in exons[1:]:
            prev_s, prev_e = merged_exons[-1]
            if s <= prev_e:
                merged_exons[-1] = (prev_s, max(prev_e, e))
            else:
                merged_exons.append((s, e))

        tx_start = merged_exons[0][0]
        tx_end = merged_exons[-1][1]
        cds_start = min(s for s, _ in cds_list)
        cds_end = max(e for _, e in cds_list)

        if not (tx_start <= cds_start < cds_end <= tx_end):
            continue

        # Require uninterrupted single-exon 3' UTR (stop codon inside terminal exon)
        first_exon_start, first_exon_end = merged_exons[0]
        last_exon_start, last_exon_end = merged_exons[-1]

        if strand == "+":
            if cds_end < last_exon_start:
                n_intronic_utr += 1
                continue
            utr3_len = last_exon_end - cds_end
        else:
            if cds_start > first_exon_end:
                n_intronic_utr += 1
                continue
            utr3_len = cds_start - first_exon_start

        if utr3_len < MIN_3UTR_LEN:
            n_short_utr += 1
            continue

        cds_len = sum(e - s for s, e in cds_list)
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

        rec = (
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

        # Keep one representative transcript per gene: longest single-exon 3' UTR, then longest CDS
        score = (utr3_len, cds_len, clean_mrna_id)
        prev = best_by_gene.get(clean_gene_id)
        if prev is None or score > prev[0]:
            best_by_gene[clean_gene_id] = (score, rec, (clean_mrna_id, clean_gene_id))

    bed_records = [v[1] for v in best_by_gene.values()]
    symbol_rows = [v[2] for v in best_by_gene.values()]
    bed_records.sort(key=lambda r: (r[0], r[1], r[2]))

    with open(out_bed, "w") as f_bed:
        for rec in bed_records:
            f_bed.write("\t".join(map(str, rec)) + "\n")

    with open(out_map, "w") as f_map:
        for tx_id, g_id in symbol_rows:
            f_map.write(f"{tx_id}\t{g_id}\n")

    print(
        f"Prepared {len(bed_records)} representative 1-per-gene coding models for DaPars2 "
        f"(filtered: {n_secondary} secondary ORFs, {n_intronic_utr} intronic 3' UTRs, "
        f"{n_short_utr} short 3' UTRs < {MIN_3UTR_LEN} bp)."
    )


if __name__ == "__main__":
    main()
