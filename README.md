# Differential DNA Methylation Analysis in Post-mortem Hippocampus of Patients with Bipolar Disorder and Controls

**Undergraduate Course 2019 Fall, Personal project at RISE (Research Intensive Self-motivated Education)**

> *Conducted as an Undergraduate Research Assistant at **BCGLab**, **Division of Life Sciences**, Incheon National University.*

![R](https://img.shields.io/badge/R-276DC3?style=flat-square&logo=r&logoColor=white)
![ChAMP](https://img.shields.io/badge/Bioconductor-ChAMP-3EC6E0?style=flat-square)
![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)
[![GEO](https://img.shields.io/badge/GEO-GSE129428-6C63FF?style=flat-square)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129428)

Genome-wide DNA methylation analysis of bipolar disorder using a public post-mortem hippocampus tissue dataset.

## Background

- Bipolar disorder (BD) can be influenced not only by mutations in the DNA sequence, but also by environmental factors that alter gene regulation without changing the DNA sequence, such as DNA methylation. Because BD is also linked to premature aging and neuroanatomical changes compared with controls, comparing DNA methylation between control and bipolar groups can help uncover disease-associated epigenetic differences.
- **Goal**: To identify differentially methylated positions and associated genes between the control and bipolar groups using the ChAMP R package, and to investigate their biological meaning.

## Workflow

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="./assets/workflow_dark.svg">
  <img src="./assets/workflow_light.svg" width="900" alt="DNA methylation workflow: preprocessing of EPIC array data, followed by DMP and GSEA, and CNA estimation and gene mapping, interpreted together">
</picture>

</div>

## Data

| Item | Description |
|---|---|
| Dataset | [GSE129428](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129428) (downloaded from GEO), reported in [Fries et al., 2020](#references) |
| Platform | Infinium MethylationEPIC BeadChip (850K) |
| Tissue | Post-mortem hippocampus |
| Samples | 64 samples: 32 control and 32 bipolar disorder (BD-I); controls matched by age, sex and race. One bipolar sample was removed after QC (failed CpG fraction of 0.87, above the threshold of 0.1) |
| Format | IDAT |

## Results

| Analysis | Content |
|---|---|
| **DMP** | Differentially methylated CpG sites (FDR < 0.05 and \|Δβ\| ≥ 0.01): 6,680 CpG sites (3,973 hypomethylated and 2,707 hypermethylated), top genes, and the distribution over genomic features and CpG islands |
| **GSEA** | GO (BP, MF, CC) and KEGG enrichment of the genes with significant CpG sites (Fisher's exact test, enrichment ratio as OR); top terms include nervous system development, calcium channel activity, axon guidance and calcium signaling pathway |
| **CNA** | High-confidence gain/loss segments (\|log2 ratio\| ≥ 0.3 and `Num_probes` ≥ 10) of the 31 bipolar samples, annotated with the genes they overlap |

**Example genes** *(BP-associated genes labeled in the DMP volcano plot)*

| Analysis | Gene | Direction | Biological Process (BP) summary |
|---|---|---|---|
| DMP | *CACNA1B* | Hypo-DMP | Calcium ion transmembrane transport and neurotransmitter release |
| DMP | *GAD1* | Hypo-DMP | GABA biosynthetic process and inhibitory neurotransmission |
| DMP | *NRG1* | Hyper-DMP | Nervous system development, myelination, and synaptic plasticity |
| DMP | *SHANK2* | Hyper-DMP | Synapse organization and postsynaptic signal transduction |
| DMP | *NR3C1* | Hyper-DMP | Glucocorticoid-mediated stress response and transcriptional regulation |

### Key figures

<div align="center">

<img src="./assets/dmp_volcano.png" width="720" alt="Volcano plot of differentially methylated CpG sites with selected genes labeled">

<sub><b>DMP</b>: volcano plot (FDR < 0.05 and |Δβ| ≥ 0.01; 3,973 hypo and 2,707 hyper CpG sites)</sub>

<img src="./assets/dmp_feature_pie.png" width="860" alt="Distribution of the significant CpG sites over genomic features and CpG island regions">

<sub><b>DMP</b>: significant CpG sites (n = 6,680) by genomic feature and CpG island region</sub>

<img src="./assets/dmp_top10_cpg_count.png" width="640" alt="Top 10 genes with the most significant CpG sites, split into hypo- and hypermethylated CpG sites">

<sub><b>DMP</b>: top 10 genes mostly enriched by significant CpG sites</sub>

<img src="./assets/gsea_panels.png" width="860" alt="Functional enrichment of the genes with significant CpG sites: GO biological process, molecular function, cellular component and KEGG pathway">

<sub><b>GSEA</b>: GO and KEGG enrichment of the significant CpG sites</sub>

</div>

## Gene mapping in CNV regions

CNV segments of the 31 bipolar samples with an absolute log2 ratio of at least 0.3 and at least 10 supporting probes (`Num_probes` ≥ 10) were defined as gains (≥ 0.3) or losses (≤ −0.3) and annotated with the genes they overlap.

- 1,822 of the 11,382 segments passed the threshold (935 gains and 887 losses).
- All of them are focal: the median segment size is 1,782.5 bp (median 13 probes; max 236,916 bp), and none is larger than 1 Mb.

Genes reported in the 10 reference studies below were checked against the annotated genes (`|log2 ratio| ≥ 0.3` and `Num_probes ≥ 10`).

| Disease / Category (reference) | Overlapping gain/loss segments | Gene Function |
|---|---|---|
| Bipolar disorder — GWAS loci ([Stahl et al., 2019](#references)) | *PTK2B* (8 samples: 8 gains), *CACNB2* (5 samples: 5 losses), *SYNE1* (2 samples: 2 gains), *TCF4* (2 samples: 2 losses), *FURIN* (1 sample: 1 gain), *NRXN1* (1 sample: 1 gain) | Calcium/kinase signaling (*PTK2B*, *CACNB2*), synaptic adhesion & cytoskeleton (*NRXN1*, *SYNE1*), neurodevelopment/transcription (*TCF4*, *FURIN*) |
| Schizophrenia ([Trifu et al., 2020](#references)) | *COMT* (1 sample: 1 loss) | Catecholamine/dopamine metabolism |
| Alzheimer's disease ([Webers et al., 2020](#references)) | *HLA-DRB1* (3 samples: 2 gains, 1 loss) | MHC class II antigen presentation & neuroinflammation |

## Conclusion

- 6,680 CpG sites were differentially methylated between the bipolar and control hippocampus (3,973 hypomethylated and 2,707 hypermethylated; FDR < 0.05 and |Δβ| ≥ 0.01), and the genes with significant CpG sites were enriched in nervous system development, calcium channel activity, axon guidance and the calcium signaling pathway.
- Under the filtered CNV criteria (`|log2 ratio| ≥ 0.3` and `Num_probes` ≥ 10), overlapping CNV segments within the 10 reference studies mapped to BD GWAS loci (*PTK2B*, *CACNB2*, *SYNE1*, *TCF4*, *FURIN*, *NRXN1*), *COMT* (1 loss), and *HLA-DRB1* (3 segments: 2 gains, 1 loss). Because all filtered segments are focal (< 1 Mb), the CNV results remain exploratory and require validation.

## Repository Files

| Path | Description |
|---|---|
| `01-Dataset/GSE129428_metadata.csv` | Metadata (phenotype, age, smoking status, BMI, etc.) |
| `02-Data_Analysis/ChAMP_analysis.R` | DNA methylation analysis code using the ChAMP R package |
| `02-Data_Analysis/01-Methylation/DMP/` | DMP result table (`DMP_Bipolar_vs_Control.csv`) and figures (volcano plot, top genes, genomic feature distribution, top 20 gene heatmap) |
| `02-Data_Analysis/01-Methylation/GSEA/` | GSEA results (GO BP, CC, MF and KEGG) and the summary figure |
| `02-Data_Analysis/02-Copy_number/Annotation.py` | Python script for gene annotation based on the estimated CNV information |
| `02-Data_Analysis/02-Copy_number/Bipolar_CNV_Result.tsv` | CNV segments of the bipolar samples (chromosome, start, end, number of probes, log2 ratio) |
| `02-Data_Analysis/02-Copy_number/Bipolar_CNV_gene_Log2ratio_threshold_0.3_probes_10.tsv` | Genes annotated to the gain/loss segments (`|log2 ratio| ≥ 0.3` and `Num_probes` ≥ 10) |
| `assets/` | Workflow and result figures used in this README |

The folders follow the [workflow](#workflow): `01-Dataset` → `02-Data_Analysis` (`01-Methylation` for DMP and GSEA, `02-Copy_number`). Run the scripts from the repository root.

## Software

| Tool | Version |
|---|---|
| **R** | `4.6.2` |
| **ChAMP** | [`2.42.0`](https://www.bioconductor.org/packages/release/bioc/html/ChAMP.html) |
| **Python** | `2.7.14` |

<sub>Last updated and re-run on <b>2026-12-12</b> (refactored from prior script).</sub>

<details>
<summary>Original run environment (2020-09-21)</summary>

| Tool | Version |
|---|---|
| **R** | `4.0.2` |
| **ChAMP** | `2.18.1` |
| **Python** | `2.7` |

</details>

## References

1. Patrick O. McGowan et al. (2009). Epigenetic regulation of the glucocorticoid receptor in human brain associates with childhood abuse. *Nature Neuroscience*, 12(3), 342–348. [https://doi.org/10.1038/nn.2270](https://doi.org/10.1038/nn.2270)
2. Michael J. McCarthy & David K. Welsh (2012). Cellular circadian clocks in mood disorders. *Journal of Biological Rhythms*, 27(5), 339–352. [https://doi.org/10.1177/0748730412456367](https://doi.org/10.1177/0748730412456367)
3. Yuan Tian et al. (2017). ChAMP: updated methylation analysis pipeline for Illumina BeadChips. *Bioinformatics*, 33(24), 3982–3984. [https://doi.org/10.1093/bioinformatics/btx513](https://doi.org/10.1093/bioinformatics/btx513)
4. Eli A. Stahl et al. (2019). Genome-wide association study identifies 30 loci associated with bipolar disorder. *Nature Genetics*, 51(5), 793–803. [https://doi.org/10.1038/s41588-019-0397-8](https://doi.org/10.1038/s41588-019-0397-8)
5. Signe Penner-Goeke & Elisabeth B. Binder (2019). Epigenetics and depression. *Dialogues in Clinical Neuroscience*, 21(4), 397–405. [https://doi.org/10.31887/DCNS.2019.21.4/ebinder](https://doi.org/10.31887/DCNS.2019.21.4/ebinder)
6. Gabriel R. Fries et al. (2020). Accelerated hippocampal biological aging in bipolar disorder. *Bipolar Disorders*, 22(5), 498–507. [https://doi.org/10.1111/bdi.12876](https://doi.org/10.1111/bdi.12876)
7. André Hallen & Arthur J. L. Cooper (2020). A Novel Cosegregating DCTN1 Splice Site Variant in a Family with Bipolar Disorder May Hold the Key to Understanding the Etiology. *Genes*, 11(4), 446. [https://doi.org/10.3390/genes11040446](https://doi.org/10.3390/genes11040446)
8. Kyu-Man Han, Mi-Ryung Han et al. (2020). A study combining whole-exome sequencing and structural neuroimaging analysis for major depressive disorder. *Journal of Affective Disorders*, 262, 31–39. [https://doi.org/10.1016/j.jad.2019.10.039](https://doi.org/10.1016/j.jad.2019.10.039)
9. Simona Corina Trifu et al. (2020). Genetics of schizophrenia (Review). *Experimental and Therapeutic Medicine*, 20(4), 3462–3468. [https://doi.org/10.3892/etm.2020.8973](https://doi.org/10.3892/etm.2020.8973)
10. Alessandra Webers, Michael T. Heneka, & Paul A. Gleeson (2020). The role of innate immune responses and neuroinflammation in amyloid accumulation and progression of Alzheimer's disease. *Immunology & Cell Biology*, 98(1), 28–41. [https://doi.org/10.1111/imcb.12301](https://doi.org/10.1111/imcb.12301)
