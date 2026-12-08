# Student examples

These notebooks were handed in by students in previous years of the course. They show what a finished project can look like: students picked a published dataset themselves and analysed it from the raw data to a biological interpretation.

They are shown as they were submitted and are **not maintained** or corrected. They may contain mistakes, outdated paths and old software versions, so read them for inspiration rather than as reference solutions. For worked examples made by the teachers, see the [teacher examples](../old_examples/index.md).

## Bulk ATAC-seq

- [ATAC-seq: APOE isoforms](ATAC_s1.ipynb) (bash): APOE2 vs APOE4 samples, from SRA download to quality control, fastp filtering, alignment and BAM filtering, with a look at the *APOE* and *CD33* loci.
- [Bulk ATAC-seq of activated CD4⁺ T cells](ATAC_s2.ipynb) (bash): naive vs stimulated T cells, from reads to differential accessibility, de novo motif discovery (RSAT, i-cisTarget) and functional analysis (GREAT, STRING).

## ChIP-seq and motif analysis: FOXA2 and ASCL1 in neuroendocrine prostate cancer

One project in two parts, using the NCI-H660 cell line.

1. [ChIP-seq](ChIP_seq.ipynb) (bash): from GEO/SRA to read quality control, alignment, input controls, coverage tracks and IGV.
2. [Motif analysis](Motif_analysis.ipynb) (bash): de novo motifs with RSAT, i-cisTarget (directly bound regions) and linking peaks to genes with GREAT.

## Single-cell RNA-seq

- [scRNA-seq of PBMCs](scRNA_s3.ipynb) (Python): quality control, doublets, clustering, cell-type annotation, functional analysis (gProfiler, GSEA) and iRegulon.
- [scRNA-seq part I](scRNA_s1.ipynb) (Python): from quality control to annotation, and whether the main axis of biological variation can be recovered.
- [Neutrophils in Alzheimer's disease](scRNA_s2.ipynb) (Python): control vs AD neutrophils from peripheral blood, subclustering, batch effects and differential expression per cluster.

## Single-cell ATAC-seq

- [scATAC-seq of PBMCs](scATAC_s2.ipynb) (Python): scRNA-seq annotation, then topic modelling with pycisTopic, label transfer to the scATAC clusters, differentially accessible regions and coverage tracks.

One project in two parts:

1. [Task 1: scRNA-seq](scATAC_s1.ipynb) (Python): quality control, harmony integration, annotation, differential expression and functional analysis.
2. [Task 2: scATAC-seq and CREsted](CREsted.ipynb) (Python): pycisTopic topic modelling, a microglia subset, DARs and a sequence-to-function model with CREsted.

## Spatial transcriptomics

- [Stereo-seq of the human prefrontal cortex in Alzheimer's disease](Spatial.ipynb) (Python): quality control, spatially variable genes, spatial domains, neighbourhood enrichment, deconvolution with Tangram and an image-based spatial dataset.
