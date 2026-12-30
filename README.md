[![Nextflow](https://img.shields.io/badge/Nextflow-%3D24.04.4-brightgreen.svg)](https://www.nextflow.io/)
[![Docker](https://img.shields.io/badge/Docker-containerized-blue.svg)](https://www.docker.com/)

# shortcaller

A containerized Nextflow (DSL2) pipeline for paired-end short-read RNA-seq analysis, supporting two-group differential gene expression, coding/non-coding stratification, alternative splicing with NMD consequence analysis, differential RNA-SNV calling, circular RNA detection, and organism-agnostic *de novo* alternative polyadenylation (APA).

## Features & Tools

* **Quality Control & Trimming:** [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/), [MultiQC](https://doi.org/10.1093/bioinformatics/btw354), and [fastp](https://doi.org/10.1093/bioinformatics/bty560).
* **Alignment:** [STAR](https://doi.org/10.1093/bioinformatics/bts635) (spliced alignment for expression, splicing, SNVs, and APA) and [BWA-MEM](https://doi.org/10.1093/bioinformatics/btp324) (for circRNA).
* **Transcript Assembly & Quantification:** [StringTie](https://doi.org/10.1038/nbt.3122) and [featureCounts](https://doi.org/10.1093/bioinformatics/btt656).
* **Differential Expression & Stratification:** [DESeq2](https://doi.org/10.1186/s13059-014-0550-8), `apeglm` LFC shrinkage, k-means TPM clustering, and coding/non-coding (DEG/DEL/Hybrid) integration.
* **Alternative Splicing:** [rMATS](https://doi.org/10.1073/pnas.1419161111) and [rmats2sashimiplot](https://github.com/Xinglab/rmats2sashimiplot).
* **Functional Annotation & NMD Prediction:** [gffread](https://doi.org/10.12688/f1000research.23297.2), [CPC2](https://doi.org/10.1093/nar/gkx428), [TransDecoder](https://github.com/TransDecoder/TransDecoder), and [rtracklayer](https://doi.org/10.1093/bioinformatics/btp328).
* **Circular RNA:** [CIRI2](https://doi.org/10.1093/bib/bbx014).
* **Differential RNA-SNV Analysis:** [SAMtools](https://doi.org/10.1093/gigascience/giab008) (`markdup`), [FreeBayes](https://doi.org/10.48550/arXiv.1207.3907), [BCFtools](https://doi.org/10.1093/gigascience/giab008) (joint genotyping), [SnpEff](https://doi.org/10.4161/fly.19695), splice-junction/read-position artifact filtering, and quasi-binomial GLM testing.
* **Alternative Polyadenylation (APA):** Organism-agnostic 3' UTR extraction from TransDecoder models, [BEDTools](https://doi.org/10.1093/bioinformatics/btq033), [DaPars2](https://github.com/3UTR/DaPars2), and [limma](https://doi.org/10.1093/nar/gkv007) empirical Bayes testing on logit-transformed PDUI values.
* **Visualization:** [ComplexHeatmap](https://doi.org/10.1002/imt2.43), [circlize](https://doi.org/10.1093/bioinformatics/btu393), and [ggplot2](https://doi.org/10.1007/978-3-319-24277-4_9).

## Test Data

The pipeline was validated on paired-end RNA-seq datasets deposited in ENA ([PRJEB72692](https://www.ebi.ac.uk/ena/browser/view/PRJEB72692), [PRJEB74103](https://www.ebi.ac.uk/ena/browser/view/PRJEB74103)).

## Prerequisites & Environment

All bioinformatics tools and R/Python dependencies are bundled in a single Docker container:
**[mordziarz/pipeline_rnaseq](https://hub.docker.com/r/mordziarz/pipeline_rnaseq)**

1. Install **Nextflow `24.04.4`** (e.g., via Conda/Mamba).
2. Ensure **Docker** is installed and running (your user must have permissions to run Docker).

### Important Notes Before Running

* **Design constraints:** `shortcaller` requires **paired-end** reads and **exactly two experimental groups** in `--sample_table`. The first group appearing in the table is treated as the reference group (`Group 1`), and the second as the test group (`Group 2`); all fold changes and deltas are computed as `Group 2 - Group 1`. Providing more than two groups will cause `SNV_POSTPROCESSING` to fail and other modules to ignore additional groups.
* **CSV output format (`write.csv2`):** All R-generated `.csv` result tables use European CSV formatting (`;` as column delimiter and `,` as decimal separator). Load them in R with `read.csv2()` or in Python with `pandas.read_csv(path, sep=";", decimal=",")`.
* **Disk space (`work/`):** `BWA_MEM` produces uncompressed `.sam` files required by `CIRI2`. Even with `--save_intermediates false`, these temporary files remain inside Nextflow's `work/` directory until cleaned up (`nextflow clean -f` or removing `work/` after completion) and can occupy tens of GB per sample.
* **Automatic resource scaling:** CPU threads, RAM limits, and local executor concurrency (`queueSize <= 4`) are detected dynamically in `nextflow.config` based on available host/cgroup resources (~50% ceiling with headroom reserved for the OS).

## Input Data Format

Prepare a comma-separated CSV file (`samples.csv`) without quotation marks:

```csv
sample,fastq_1,fastq_2,group
A_1,A1_1.test.fq.gz,A1_2.test.fq.gz,A
A_2,A2_1.test.fq.gz,A2_2.test.fq.gz,A
A_3,A3_1.test.fq.gz,A3_2.test.fq.gz,A
A_4,A4_1.test.fq.gz,A4_2.test.fq.gz,A
B_5,B1_1.test.fq.gz,B1_2.test.fq.gz,B
B_6,B2_1.test.fq.gz,B2_2.test.fq.gz,B
B_7,B3_1.test.fq.gz,B3_2.test.fq.gz,B
B_8,B4_1.test.fq.gz,B4_2.test.fq.gz,B
```

## Basic Usage

```bash
export NXF_VER=24.04.4

nextflow run Mordziarz/shortcaller -r main \
    --sample_table samples.csv \
    --fasta genome.fasta \
    --gtf annotation.gtf
```

To resume an interrupted run from cached tasks:

```bash
nextflow run Mordziarz/shortcaller -r main -resume \
    --sample_table samples.csv \
    --fasta genome.fasta \
    --gtf annotation.gtf
```

## Parameters

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `sample_table` | `null` | Path to the samples CSV metadata table (**Required**). |
| `fasta` | `null` | Path to the reference genome FASTA file (**Required**). |
| `gtf` | `null` | Path to the reference annotation GTF file (**Required**). |
| `outdir` | `"$launchDir/results"` | Output directory for published pipeline results. |
| `strand` | `"rf"` | Library strand-specificity for StringTie/featureCounts (`rf` = reverse-stranded, `fr` = forward-stranded). Must match `rmats_lib_type`. |
| `rmats_lib_type` | `"fr-firststrand"` | Library type for rMATS (`fr-firststrand` for `--strand rf`, `fr-secondstrand` for `--strand fr`, `fr-unstranded` for unstranded libraries). |
| `trim_minlen` | `140` | Minimum read length kept by `fastp` (also passed to rMATS `--readLength`). |
| `trim_avgqual` | `15` | Minimum average Phred quality score required by `fastp`. |
| `star_sa_index_nbases` | `12` | `--genomeSAindexNbases` for STAR indexing (for small genomes, set to $\min(14, \lfloor\log_2(\text{GenomeLength})/2 - 1\rfloor)$). |
| `save_intermediates` | `false` | If `true`, publishes large intermediate files (trimmed FASTQs, STAR/BWA indices, BWA SAMs, deduplicated SNV BAMs, bedGraphs). |
| `dedup_snv` | `true` | Remove PCR duplicates (`samtools markdup -r`) exclusively on the SNV branch without modifying BAMs used for expression, splicing, or APA. |
| `snv_min_dp` | `10` | Minimum effective allelic depth (`RO + AO`) per sample required for SNV calling and statistical filtering. |
| `snv_max_rpbz` | `3.0` | Maximum allowed absolute Read Position Bias Z-score (`|RPBZ|`) to remove read-end mapping artifacts. |
| `snv_splice_flank` | `6` | Distance (bp) from internal exon–intron splice junctions within which candidate SNVs are excluded (`0` disables the filter). |
| `run_apa` | `true` | Enable (`true`) or skip (`false`) the Alternative Polyadenylation (`09_apa`) module. |
| `apa_cov_threshold` | `10` | Minimum 3' UTR coverage threshold passed to DaPars2. |
| `apa_delta_pdui` | `0.15` | Minimum absolute `Delta_PDUI` (`Group 2 - Group 1`) required for significant APA events. |
| `apa_padj` | `0.05` | Maximum Benjamini–Hochberg adjusted p-value (`limma`) required for significant APA events. |

## Output Structure

```text
results/
├── 01_qc/                    # FastQC (raw & trimmed), fastp reports, MultiQC report
├── 02_alignment/             # STAR sorted BAMs and alignment logs (+ indices/BWA SAMs if save_intermediates=true)
├── 03_transcriptome/         # Per-sample & merged StringTie GTFs, TransDecoder CDS/UTR genome GFF3
├── 04_expression/            # featureCounts, DESeq2, k-means stratification, DEGs/DELs/Hybrid
├── 05_splicing/              # rMATS tables, splicing summary plots/tables, Sashimi plots
├── 06_functional_annotation/ # Transcript FASTA, CPC2 coding potential, TransDecoder ORFs, NMD/splicing consequences
├── 07_circrna/               # Per-sample CIRI2 circular RNA tables
├── 08_variants/              # FreeBayes candidates, joint-genotyped VCF, SnpEff, SNV matrix, GLM plots/tables
├── 09_apa/                   # Extracted 3' UTR BED, DaPars2 PDUI table, limma APA plots/tables
└── pipeline_info/            # Nextflow execution report, timeline, trace, and DAG
```

---

## Differentially Expressed Genes Analysis

The `results/04_expression/deseq2` directory contains standard differential expression tables and plots (without distinguishing coding from non-coding transcripts):

1. `Expression.csv` – All genes tested by DESeq2 (significant and non-significant) with DESeq2-normalized counts.

| GeneID | baseMean | log2FoldChange | lfcSE | pvalue | padj | LAND_2 | LAND_3 | LAND_4 | WATER_1 | WATER_2 | WATER_3 | WATER_4 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.1 | 5,31 | 0,0392 | 0,4354 | NA | NA | 0 | 0 | 0 | 37,17 | 0 | 0 | 0 |
| CL.10 | 263,40 | 0,0421 | 0,4237 | 0,6865 | 0,9019 | 368,18 | 217,44 | 0 | 407,35 | 43,10 | 640,96 | 166,77 |
| CL.10005 | 1752,88 | 0,4610 | 0,2630 | 0,0335 | 0,1737 | 1168,98 | 1841,86 | 1096,83 | 2567,53 | 2131,72 | 1976,07 | 1487,17 |
| CL.10006 | 830,27 | -0,1978 | 0,2414 | 0,3257 | 0,6799 | 972,62 | 913,62 | 873,56 | 703,21 | 732,68 | 968,44 | 647,79 |

2. `Genes_sig.csv` – Statistically significant genes filtered by `|log2FoldChange| > 1` and `padj < 0.05`.

| GeneID | baseMean | log2FoldChange | lfcSE | pvalue | padj | LAND_2 | LAND_3 | LAND_4 | WATER_1 | WATER_2 | WATER_3 | WATER_4 | Expression | Transcripts |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.10056 | 400,59 | -3,34 | 0,40 | 4,98e-18 | 8,57e-16 | 1129,10 | 670,60 | 695,81 | 72,85 | 72,94 | 103,56 | 59,27 | Downregulated | DEGs |
| CL.1007 | 1756,87 | -1,21 | 0,24 | 4,37e-08 | 1,93e-06 | 3012,97 | 2994,86 | 1933,54 | 1010,95 | 1132,17 | 1097,20 | 1116,41 | Downregulated | DEGs |
| CL.10171 | 277,20 | 1,19 | 0,59 | 0,0027 | 0,0295 | 171,82 | 174,50 | 47,69 | 270,58 | 445,90 | 464,63 | 365,24 | Upregulated | DEGs |
| CL.10202 | 2265,56 | -2,09 | 0,28 | 1,04e-14 | 1,23e-12 | 4718,89 | 3551,25 | 3939,70 | 1306,81 | 643,16 | 1069,21 | 629,88 | Downregulated | DEGs |
| CL.10348 | 22,63 | 7,46 | 3,24 | 5,99e-05 | 0,0013 | 0 | 0 | 0 | 37,17 | 45,58 | 34,99 | 40,66 | Upregulated | DEGs |
| CL.10553 | 2085,90 | 1,43 | 0,25 | 1,37e-09 | 7,85e-08 | 935,80 | 1134,72 | 984,11 | 2047,18 | 3016,90 | 2625,44 | 3857,12 | Upregulated | DEGs |

### Visualizations

* **PCA plot** (`PCA_plot.png`):
  ![PCA plot](plots/PCA_plot.png)

* **Volcano plot** (`Volcano_DEGs.png`):
  ![Volcano plot of DEGs](plots/Volcano_DEGs.png)

* **MA plot** (`MA_plot_DEGs.png`):
  ![MA plot of DEGs](plots/MA_plot_DEGs.png)

* **Heatmap** of all DEGs (`Heatmap_DEGs.png`):
  ![Heatmap of all DEGs](plots/Heatmap_DEGs1.png)

* **Heatmap** of the top 10 most significant DEGs (`Heatmap_Top10_DEGs.png`):
  ![Heatmap of top 10 DEGs](plots/Heatmap_Top10_DEGs.png)

* **Circos plot** incorporating all DEGs (`circos_all_degs.png`) — outer track shows centered log2 normalized expression, inner dot track shows `log2FoldChange`:
  ![Circos plot of all DEGs](plots/circoss_all_degs.png)

* **Circos plot** restricted to the top 50 most significant DEGs (`circos_top50_degs.png`):
  ![Circos plot of top 50 DEGs](plots/circoss_top50_degs.png)

---

## Differential Alternative Splicing Analysis

Results are stored across `results/05_splicing/plots_and_tables`, `results/05_splicing/sashimi_plots`, and `results/06_functional_annotation/splicing_consequences`.

### Splicing Plots and Tables (`results/05_splicing/plots_and_tables`)

1. `All_splicing_events.csv` – All alternative splicing events reported by rMATS (JC counts, significant and non-significant).

| GeneID | IncLevel1 | IncLevel2 | FDR | IncLevelDifference | ID | index | Type | OriginalType | Inclusion level | Significance |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.47838 | 0.818,1.0,1.0 | 1.0,1.0,0.994,0.938 | 1 | 0,044 | 4 | CL.47838_7752_7777_7605_7638_8057_8194 | Not significant | SE | Not significant | Not Significant |
| CL.47796 | NA,NA,1.0 | NA,1.0,0.725,1.0 | 1 | -0,092 | 9 | CL.47796_40326_40424_38899_39034_41171_41337 | Not significant | SE | Not significant | Not Significant |
| CL.47765 | 0.95,1.0,1.0 | 1.0,1.0,0.922,1.0 | 1 | -0,003 | 10 | CL.47765_57220_57773_56603_56927_57895_58034 | Not significant | SE | Not significant | Not Significant |
| CL.47451 | 1.0,0.338,1.0 | 1.0,0.937,1.0,0.733 | 1 | 0,138 | 11 | CL.47451_52139242_52139413_52138709_52138716_52139682_52139879 | Not significant | SE | Not significant | Not Significant |

2. `Splicing_significant_results.csv` – Statistically significant events filtered by `|IncLevelDifference| > 0.1` and `FDR < 0.05`.

| GeneID | IncLevel1 | IncLevel2 | FDR | IncLevelDifference | ID | index | Type | OriginalType | Inclusion level | Significance | LAND_1 | LAND_2 | LAND_3 | WATER_1 | WATER_2 | WATER_3 | WATER_4 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.47260 | 0.94,0.761,0.763 | 0.254,0.457,0.256,0.524 | 5,64e-08 | -0,449 | 24 | CL.47260_50331332_50331424_50330435_50331185_50331550_50331923 | SE | SE | Lower | Significant | 0.94 | 0.761 | 0.763 | 0.254 | 0.457 | 0.256 | 0.524 |
| CL.46180 | 0.755,0.754,0.873 | 1.0,1.0,1.0,1.0 | 3,87e-08 | 0,206 | 73 | CL.46180_39507146_39507207_39506870_39506939_39507455_39507595 | SE | SE | Higher | Significant | 0.755 | 0.754 | 0.873 | 1.0 | 1.0 | 1.0 | 1.0 |
| CL.45381 | 0.542,0.258,0.691 | 0.929,1.0,1.0,0.341 | 0,0176 | 0,321 | 127 | CL.45381_32257917_32258365_32257104_32257298_32258519_32258632 | SE | SE | Higher | Significant | 0.542 | 0.258 | 0.691 | 0.929 | 1.0 | 1.0 | 0.341 |
| CL.44377 | 1.0,1.0,1.0 | 0.55,0.922,1.0,0.712 | 0,0170 | -0,204 | 175 | CL.44377_22753504_22753681_22753272_22753380_22753801_22754019 | SE | SE | Lower | Significant | 1.0 | 1.0 | 1.0 | 0.55 | 0.922 | 1.0 | 0.712 |

3. Per-event tables formatted for Sashimi plotting (`SE_sashimi.txt`, `RI_sashimi.txt`, `A5SS_sashimi.txt`, `A3SS_sashimi.txt`, `MXE_sashimi.txt`):

| ID | GeneID | geneSymbol | chr | strand | exonStart_0base | exonEnd | upstreamES | upstreamEE | downstreamES | downstreamEE | ID.1 | IJC_SAMPLE_1 | SJC_SAMPLE_1 | IJC_SAMPLE_2 | SJC_SAMPLE_2 | IncFormLen | SkipFormLen | PValue | FDR | IncLevel1 | IncLevel2 | IncLevelDifference |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 24 | CL.47260 | NA | chr8 | - | 50331332 | 50331424 | 50330435 | 50331185 | 50331550 | 50331923 | 24 | 155,106,219 | 6,20,41 | 152,84,20,119 | 269,60,35,65 | 231 | 139 | 8,98e-11 | 5,64e-08 | 0.94,0.761,0.763 | 0.254,0.457,0.256,0.524 | -0,449 |
| 73 | CL.46180 | NA | chr8 | + | 39507146 | 39507207 | 39506870 | 39506939 | 39507455 | 39507595 | 73 | 80,88,217 | 18,20,22 | 262,305,198,254 | 0,0,0,0 | 200 | 139 | 2,68e-11 | 3,87e-08 | 0.755,0.754,0.873 | 1.0,1.0,1.0,1.0 | 0,206 |
| 127 | CL.45381 | NA | chr8 | + | 32257917 | 32258365 | 32257104 | 32257298 | 32258519 | 32258632 | 127 | 135,91,170 | 27,62,18 | 659,201,166,70 | 12,0,0,32 | 587 | 139 | 0,000281 | 0,0176 | 0.542,0.258,0.691 | 0.929,1.0,1.0,0.341 | 0,321 |

### Visualizations

* **Barplot** of significant vs. non-significant splicing events (`splicing_events_barplot.png`):
  ![Significant vs non-significant splicing events](plots/splicing_events_barplot.png)

* **Barplot** of total detected splicing events (`splicing_events_total_barplot.png`):
  ![Total detected splicing events](plots/splicing_events_total_barplot.png)

* **Volcano plot** of splicing events (`volcano_splicing.png`):
  ![Splicing volcano plot](plots/volcano_splicing.png)

* **Circos plot** (`circlize_splicing_significant.png`) combining five event-type heatmaps, an inner `IncLevelDifference` dot track, and internal links connecting co-occurring splicing events within the same gene:
  ![Splicing Circos plot](plots/circlize_splicing_significant.png)

### Sashimi Plots (`results/05_splicing/sashimi_plots`)

Per-event Sashimi PDFs are saved under event-specific subdirectories (e.g., `sashimi_RI_output/Sashimi_plot/`):

![Example Sashimi plot](plots/splicing-1.png)

### Consequence Analysis (`results/06_functional_annotation/splicing_consequences`)

* `consequence_matrix.csv` – Counts of protein-coding isoforms, non-coding isoforms, NMD-candidate isoforms (PTC > 50 nt upstream of the last exon–exon junction), and significant vs. non-significant splicing events per affected gene:

| gene_id | Total_Isoforms | Protein_Coding | Non_Coding | NMD_Isoforms | Sig_RI | Sig_SE | Sig_A5SS | Sig_A3SS | Sig_MXE | All_A3SS | All_A5SS | All_RI | All_SE | All_MXE | total_splicing_events | NoSig_RI | NoSig_SE | NoSig_A5SS | NoSig_A3SS | NoSig_MXE |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.10018 | 12 | 3 | 9 | 10 | 1 | 1 | 0 | 0 | 0 | 0 | 2 | 7 | 1 | 0 | 10 | 6 | 0 | 2 | 0 | 0 |
| CL.10067 | 11 | 2 | 9 | 10 | 0 | 0 | 1 | 0 | 0 | 2 | 6 | 0 | 4 | 3 | 15 | 0 | 4 | 5 | 2 | 3 |
| CL.10096 | 3 | 3 | 0 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | 1 | 2 | 0 | 0 | 3 | 1 | 0 | 1 | 0 | 0 |
| CL.10104 | 5 | 5 | 0 | 5 | 1 | 1 | 1 | 0 | 0 | 0 | 3 | 4 | 1 | 0 | 8 | 3 | 0 | 2 | 0 | 0 |

* **Combined consequence plot** per gene with significant splicing (heatmap + NMD/coding isoform barplots):
  ![Splicing consequence plot](plots/splicing_consequence_CL.68.png)

---

## Differentially Expressed Genes Analysis (DEGs, DELs, Hybrid)

The `results/04_expression/degs_dels_hybrid` directory integrates DESeq2 results with CPC2 coding-potential predictions:

1. `Genes_sig_with_coding_potential.csv` – Classifies each significant gene as `DEGs` (all isoforms coding), `DELs` (all isoforms non-coding), or `Hybrid` (mix of coding and non-coding isoforms).

| GeneID | baseMean | log2FoldChange | lfcSE | pvalue | padj | LAND_2 | LAND_3 | LAND_4 | WATER_1 | WATER_2 | WATER_3 | WATER_4 | Expression | Total_Isoforms | Protein_Coding_Isoforms | Non_Coding_Isoforms | Transcripts |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.10056 | 400,59 | -3,34 | 0,40 | 4,98e-18 | 8,57e-16 | 1129,10 | 670,60 | 695,81 | 72,85 | 72,94 | 103,56 | 59,27 | Downregulated | 4 | 3 | 1 | Hybrid |
| CL.1007 | 1756,87 | -1,21 | 0,24 | 4,37e-08 | 1,93e-06 | 3012,97 | 2994,86 | 1933,54 | 1010,95 | 1132,17 | 1097,20 | 1116,41 | Downregulated | 6 | 5 | 1 | Hybrid |
| CL.10348 | 22,63 | 7,46 | 3,24 | 5,99e-05 | 0,0013 | 0 | 0 | 0 | 37,17 | 45,58 | 34,99 | 40,66 | Upregulated | 1 | 0 | 1 | DELs |
| CL.10553 | 2085,90 | 1,43 | 0,25 | 1,37e-09 | 7,85e-08 | 935,80 | 1134,72 | 984,11 | 2047,18 | 3016,90 | 2625,44 | 3857,12 | Upregulated | 2 | 2 | 0 | DEGs |

2. `per_gene_pairwise_categories_correlation.csv` – Pairwise Pearson correlations across categories (`DEGs` vs `DELs`, `DEGs` vs `Hybrid`, `DELs` vs `Hybrid`) with raw p-values and BH FDR.

| GeneID1 | GeneID2 | Correlation | P_Value | Category1 | Category2 | FDR |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| CL.10553 | CL.10348 | 0,9038 | 0,0052 | DEGs | DELs | 0,0286 |
| CL.10553 | CL.10802 | -0,9140 | 0,0040 | DEGs | DELs | 0,0257 |
| CL.10553 | CL.11337 | 0,8577 | 0,0136 | DEGs | DELs | 0,0430 |
| CL.10553 | CL.12460 | 0,9900 | 1,91e-05 | DEGs | DELs | 0,0063 |

### Visualizations

* **Volcano plot** (`Volcano_DEGs_DELs_Hybrid.png`):
  ![Volcano plot of DEGs, DELs, and Hybrid genes](plots/Volcano_DEGs_DELs_Hybrid.png)

* **MA plot** (`MA_plot_DEGs_DELs_Hybrid.png`):
  ![MA plot of DEGs, DELs, and Hybrid genes](plots/MA_plot_DEGs_DELs_Hybrid.png)

* **Category heatmaps** (`Heatmap_DEGs.png`, `Heatmap_DELs.png`, `Heatmap_Hybrid.png` and `Heatmap_Top10_*.png`):
  ![Heatmap of DEGs](plots/Heatmap_DEGs.png)
  ![Heatmap of top 10 DELs](plots/Heatmap_Top10_DELs.png)

* **Circos plot** (`circos_DEGs_DELs_Hybrid.png`) combining the three expression heatmap tracks, a `log2FoldChange` dot track, and internal links connecting highly correlated cross-category genes (`FDR < 0.05` and `|r| > 0.99`):
  ![Circos plot of DEGs, DELs, and Hybrid genes](plots/circos_DEGs_DELs_Hybrid.png)

---

## K-means Gene Expression Analysis

The `results/04_expression/kmeans_plots` directory stratifies expressed genes into `Low`, `Medium`, and `High` tiers via k-means clustering on mean TPM (separately per group, plus `No Expression` for zero TPM) and cross-tabulates those tiers against significant alternative splicing events.

1. `expression_classification.csv`:

| Geneid | Length | Mean_TPM_G1 | Mean_TPM_G2 | Class_G1 | Class_G2 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| CL.1 | 205 | 0 | 0,94986 | No Expression | Low |
| CL.3 | 193 | 0,07133 | 0,18681 | Low | Low |
| CL.9 | 612 | 4,41022 | 8,68292 | Medium | Medium |
| CL.11 | 6267 | 39,54369 | 43,91635 | High | High |

### Visualizations

* **Group 1 clustering** (`expression_cluster_g1.png`):
  ![K-means expression clustering Group 1](plots/expression_cluster_g1.png)

* **Group 2 clustering** (`expression_cluster_g2.png`):
  ![K-means expression clustering Group 2](plots/expression_cluster_g2.png)

* **Combined Group 1 vs. Group 2 clustering** (`expression_cluster.png`):
  ![Combined k-means expression clustering](plots/expression_cluster.png)

* **Expression tiers vs. significant splicing events** (`expression_cluster_type.png`):
  ![Expression tiers vs alternative splicing events](plots/expression_cluster_type.png)

---

## Single Nucleotide Variants (Differential RNA-SNV)

The `results/08_variants/plots_and_tables` directory contains transcriptome-level SNV tables and summary visualizations.

### Methodology & Scope

1. **SNV-only PCR Deduplication:** When `--dedup_snv true` (default), PCR duplicates are removed exclusively on the SNV branch via `samtools collate | fixmate -m | sort | markdup -r`, leaving original STAR BAMs unchanged for expression, splicing, and APA.
2. **Candidate Discovery & Joint Genotyping:** Biallelic SNV candidate positions are discovered per sample with `FreeBayes` (`--min-mapping-quality 20 --min-base-quality 20 --min-coverage ${snv_min_dp} --min-alternate-count 2 --limit-coverage 1000`). Unique candidate coordinates are then jointly genotyped across **all** sample BAMs simultaneously using `bcftools mpileup -R/-T -q 20 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD,FORMAT/SP | bcftools call -m -A | bcftools norm -m -any -c w | bcftools view -v snps`. This backfills true `DP` and allelic depth (`RO`, `AO`) in homozygous reference (`0/0`) samples, distinguishing reference-homozygous sites from unexpressed loci (`DP = 0`).
3. **RNA-seq Artifact & Coverage Filtering:**
   * **Read-position bias:** excludes variants with `|RPBZ| > --snv_max_rpbz` (default `3.0`).
   * **Splice-junction proximity:** excludes variants within `--snv_splice_flank` bp (default `6` bp) of internal exon–intron boundaries from multi-exon transcripts in `stringtie_merged.gtf` (excluding transcript 5' starts and 3' ends).
   * **Replicate coverage & recurrence:** retains variants with effective depth `RO + AO >= --snv_min_dp` (default `10`) in at least $\lceil n / 2 \rceil$ replicates in **both** groups and `AF > 0` in at least 50% of covered replicates in at least one group.
4. **Statistical Testing:** Differential alternative allele frequency is tested per site with a **quasi-binomial GLM** (`glm(cbind(AO, RO) ~ Group, family = quasibinomial())`) using a deviance F-test with a dispersion floor of $\phi \ge 1$ to account for biological overdispersion across replicates (falling back to Fisher's exact test only when there are no replicates). P-values are adjusted using Benjamini–Hochberg FDR (`p_adj`).
5. **Biological Interpretation:** Because calling is performed directly from RNA-seq without matched DNA-seq, significant shifts (`p_adj < 0.05` and `|delta_AF| > 0.1`) represent differential transcriptome-level allelic ratios—such as allele-specific expression (ASE), RNA editing (e.g., `A>G`/`T>C` or `C>T`/`G>A` in `Substitution`), or expressed sequence divergence between non-isogenic groups.

### Output Tables & Column Descriptions

1. `All_snv.csv` – All QC-filtered, GLM-tested biallelic SNVs sorted by `p_adj`.
2. `SNV_significant_results.csv` – Subset with `p_adj < 0.05` and `|delta_AF| > 0.1` (includes three additional classification columns used for plotting).

| Column Name | Present In | Description |
| :--- | :--- | :--- |
| `CHROM`, `POS`, `REF`, `ALT` | Both | Chromosome/contig, 1-based genomic position, reference allele, and alternative allele. |
| `p_value`, `p_adj` | Both | Raw p-value from the quasi-binomial GLM deviance F-test and BH FDR-adjusted p-value. |
| `Substitution` | Both | Nucleotide substitution string (e.g., `A>G`, `C>T`) for RNA-editing screening. |
| `RPBZ` | Both | Read Position Bias Z-score from `bcftools mpileup`. |
| `Ann_Allele`, `Effect`, `Impact`, `Feature_Type` | Both | First SnpEff annotation entry (allele, consequence term, predicted impact, feature type). |
| `Gene_Name`, `Gene_ID`, `transcript_id`, `BioType`, `Rank` | Both | Cleaned gene/transcript identifiers, biotype, and exon/intron rank. |
| `HGVS_c`, `HGVS_p` | Both | Coding-level (`c.`) and protein-level (`p.`) HGVS notation. |
| `delta_AF`, `delta_RF` | Both | Difference in mean allele frequencies (`Group 2 - Group 1`) computed strictly across the covered samples tested by the GLM. |
| `GT_[sample]` | Both | Joint-called genotype (`0/0`, `0/1`, `1/1`, `./.`). |
| `DP_[sample]`, `RO_[sample]`, `AO_[sample]` | Both | Total read depth and reference/alternative allele read counts parsed from `FORMAT/AD`. |
| `RF_[sample]`, `AF_[sample]` | Both | Reference and alternative allele frequencies ($RO/(RO+AO)$ and $AO/(RO+AO)$; `NA` when `RO + AO = 0`). |
| `SP_[sample]` | Both | Phred-scaled strand bias p-value (`FORMAT/SP`). |
| `Simple_Effect` | Both | Simplified functional category (`Missense`, `5' UTR`, `3' UTR`, `Synonymous`, `Other`). |
| `AltAlleleFracDifference` | `SNV_significant_results.csv` | Direction of significant shift (`Higher` when `delta_AF > 0.1`, `Lower` when `delta_AF < -0.1`). |
| `Plot_Effect`, `Significance` | `SNV_significant_results.csv` | Classification fields used for volcano and barplot rendering. |

### Visualizations

* **Total detected SNVs by functional category** (`single_nucleotide_variant_total_barplot.png`):
  ![Total detected SNVs barplot](plots/single_nucleotide_variant_total_barplot.png)

* **Significant vs. non-significant SNVs** (`single_nucleotide_variant_barplot.png`):
  ![Significant vs non-significant SNVs barplot](plots/single_nucleotide_variant_barplot.png)

* **Volcano plot** (`volcano_single_nucleotide_variant.png`):
  ![SNV volcano plot](plots/volcano_single_nucleotide_variant.png)

* **Circos plot** (`circlize_snv_significant.png`; generated when all five `Simple_Effect` categories contain at least 2 significant variants) combining per-category AF heatmaps, a `delta_AF` dot track, and internal links connecting variants within the same `Gene_ID`:
  ![SNV Circos plot](plots/circlize_snv_significant.png)

---

## Alternative Polyadenylation (APA) Analysis

The `results/09_apa` directory contains organism-agnostic *de novo* 3' UTR APA results (`utr_annotation/`, `dapars2/`, and `plots_and_tables/`).

### Methodology

1. **Organism-Agnostic 3' UTR Annotation:** Because StringTie GTFs contain only `transcript` and `exon` records, coding boundaries (`CDS` and 3' UTRs) are derived automatically from the `TransDecoder` genome GFF3 (`genome.transdecoder.gff3`) paired with `stringtie_merged.gtf` (`bin/prepare_dapars_annotation.py`), converted to `BED12`, and passed to `DaPars_Extract_Anno.py`. No species-specific poly(A) database is required.
2. **De Novo Proximal Poly(A) Site Detection:** Per-sample split coverage tracks (`bedtools genomecov -bg -split`) and mapped read counts (`samtools view -c -F 260`) are passed to **DaPars2** (`DaPars2_Multi_Sample_Multi_Chr.py`) across all contigs present in `extracted_3UTR.bed`, estimating the proximal poly(A) coordinate and **PDUI** (*Percentage of Distal poly(A) site Usage Index*, `0.00`–`1.00`) for each sample.
3. **Replicate Filtering & `limma` Testing on logit-PDUI:**
   * Retains 3' UTRs with valid (non-`NA`) PDUI values in at least $\max(\min(2, n_g), \lceil n_g / 2 \rceil)$ replicates in each group and at least 3 valid measurements total across both groups.
   * Because PDUI is bounded in $[0, 1]$ and reported to 2 decimal places (`0.01`), values are clamped to $[0.005, 0.995]$ and transformed to M-values:
     $$M = \log_2\left(\frac{\text{PDUI}}{1 - \text{PDUI}}\right)$$
   * Differential usage (`Group 2` vs. `Group 1`) is tested via `limma::lmFit` and empirical Bayes moderation (`eBayes(trend = TRUE, robust = TRUE)` with automatic fallback on very small event sets) followed by Benjamini–Hochberg FDR adjustment.
   * Significant APA shifts require `padj < --apa_padj` (default `0.05`), `|Delta_PDUI| >= --apa_delta_pdui` (default `0.15`), and directional concordance between `Delta_PDUI` and `logFC_M` (`Lengthening` when both are positive; `Shortening` when both are negative).

### Output Tables & Column Descriptions (`results/09_apa/plots_and_tables`)

1. `All_apa.csv` – All replicate-filtered 3' UTRs tested by DaPars2 + `limma`, sorted by `padj` and `|Delta_PDUI|`.
2. `APA_significant_results.csv` – Subset classified as `Lengthening` or `Shortening`.

| Column Name | Category | Description |
| :--- | :--- | :--- |
| `Event_ID` | Event Info | Full DaPars2 identifier (`transcript_id\|gene_id\|chrom\|strand`). |
| `Transcript_ID`, `GeneID` | Event Info | Transcript and gene identifiers parsed from `Event_ID`. |
| `Chrom`, `Strand`, `Loci` | Coordinates | Contig/chromosome, strand, and analyzed 3' UTR genomic interval. |
| `Predicted_Proximal_APA` | APA Site | *De novo* predicted genomic coordinate of the proximal poly(A) site. |
| `fit_value` | Model QC | DaPars2 regression fit residual value. |
| `Mean_PDUI_G1`, `Mean_PDUI_G2` | Usage | Mean PDUI across replicates in Group 1 (reference) and Group 2 (test). |
| `Delta_PDUI` | Effect Size | Mean PDUI difference (`Mean_PDUI_G2 - Mean_PDUI_G1`; positive = 3' UTR lengthening, negative = shortening). |
| `logFC_M`, `t_stat` | Statistics | Log2 odds-ratio shift on M-values and empirical Bayes moderated t-statistic from `limma`. |
| `P_Value`, `padj` | Statistics | Raw p-value and Benjamini–Hochberg FDR-adjusted p-value from `limma`. |
| `APA_Status` | Classification | `Lengthening`, `Shortening`, or `Not significant`. |
| `[sample]` | Raw Metrics | Per-sample PDUI values (`0.00`–`1.00`) for all analyzed samples. |

### Generated Visualizations (`results/09_apa/plots_and_tables`)

* `pdui_density_plot.png` – Per-sample PDUI density distributions colored by sample and styled by group (QC).
* `volcano_apa.png` – Volcano plot (`Delta_PDUI` vs. `-log10(padj)`) highlighting significant lengthening and shortening events (top 15 labeled).
* `apa_events_barplot.png` – Summary barplot comparing counts of significant 3' UTR lengthening vs. shortening events.
* `Heatmap_APA.png` – Clustered heatmap of per-sample PDUI values across significant APA events (generated when at least 2 significant events and 2 samples are present).

---

## CircRNA Analysis

The `results/07_circrna` directory contains per-sample CIRI2 circular RNA prediction tables. Because circRNA filtering and interpretation depend heavily on library preparation (e.g., ribo-depleted vs. poly(A)-selected RNA), outputs are provided per sample with the standard CIRI2 columns:

| circRNA_ID | chr | circRNA_start | circRNA_end | #junction_reads | SM_MS_SMS | #non_junction_reads | junction_reads_ratio | circRNA_type | gene_id | strand | junction_reads_ID |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| chr1:27131522\|27132831 | chr1 | 27131522 | 27132831 | 31 | 1_2_0 | 108 | 0.365 | exon | CL.2899, | - | A00553:235:H2C5GDSX7:1:2468:... |
| chr1:75034213\|75034420 | chr1 | 75034213 | 75034420 | 12 | 0_2_1 | 151 | 0.137 | exon | CL.7863, | - | A00553:235:H2C5GDSX7:1:2676:... |
| chr3:34781099\|34782742 | chr3 | 34781099 | 34782742 | 35 | 3_4_1 | 227 | 0.236 | exon | CL.18467, | + | A00553:235:H2C5GDSX7:1:2375:... |
| chr3:54772757\|54957565 | chr3 | 54772757 | 54957565 | 21 | 5_5_0 | 93 | 0.311 | exon | CL.20643, | + | A00553:235:H2C5GDSX7:1:2430:... |
| chr4:5639203\|5695678 | chr4 | 5639203 | 5695678 | 15 | 5_1_1 | 9102 | 0.003 | intergenic_region | n/a | - | A00553:235:H2C5GDSX7:1:1156:... |

---

## Citation

If you use `shortcaller` in your research, please cite:

*Manuscript in preparation.*
