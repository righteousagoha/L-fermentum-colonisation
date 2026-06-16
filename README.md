# Rapid human gut colonisation by a multi-strain *Limosilactobacillus fermentum* complex

[![DOI](https://img.shields.io/badge/DOI-pending-blue)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

## Graphical abstract

<p align="center">
  <img src="figures/graphical_abstract.png" alt="Graphical Abstract" width="100%"/>
</p>

## Overview

This repository contains the complete bioinformatics pipeline for the analysis of 16S rRNA gene amplicon sequencing data from a 14-day feeding trial investigating the effects of a *Limosilactobacillus fermentum*-dominant Brukina (a traditional Ghanaian fermented milk-millet beverage) on the gut microbiome of Sprague Dawley rats and human participants.

We report that the same multi-strain *L. fermentum* complex produced **opposite colonisation outcomes** in the two hosts: *Lactobacillus* expanded from 0.01% to 26.4% in the human gut but collapsed from 21.9% to 0.08% in the rat gut over the same 14-day period. This host-divergent response was accompanied by widespread functional reprogramming in the human gut (2,890 differentially abundant KEGG orthologs) and no functional changes in the murine gut.

**Target journal:** *Gut Microbiome* (Cambridge University Press)

## Study Design

| Parameter | Human | Animal (Sprague Dawley Rats) |
|-----------|-------|------|
| Subjects | 6 healthy adults | 4 rats (longitudinal) |
| Timepoints | Day 0, 3, 7, 14 | Day 0, 3, 7, 14 |
| Total samples | 24 | 16 |
| Intervention | 300 ml Brukina daily | Brukina daily (oral gavage) |
| Brukina samples | 6 | — |
| Sequencing | Full-length 16S rRNA (~1,500 bp) | Full-length 16S rRNA (~1,500 bp) |
| Platform | Oxford Nanopore Technologies | Oxford Nanopore Technologies |

## Key Findings

| Finding | Human | Animal |
|---------|-------|--------|
| Alpha diversity (Day 14 vs Day 0) | **Significantly reduced** (all 4 metrics) | No change |
| Beta diversity (PERMANOVA) | **R² = 0.309, p = 0.001** | R² = 0.263, p = 0.070 (NS) |
| *Lactobacillus* trajectory | 0.01% → **26.4%** | 21.9% → **0.08%** |
| DA genera (ANCOM-BC2, Day 14) | **23** (10 enriched, 13 depleted) | **3** (all depleted) |
| *Lactobacillus* LFC | **+8.26** (q = 0.005) | **−5.68** (q = 0.020) |
| Significant KOs (PICRUSt2, Day 14) | **2,890** (2,888 down, 2 up) | **0** |
| *Massiliprevotella* trajectory | 37.0% → 0.23% | Stable |

## *L. fermentum* Isolates

Four genetically distinct strains were isolated from the Brukina and confirmed by 16S rRNA gene Sanger sequencing:

| Isolate | GenBank Accession |
|---------|-------------------|
| A8II | [OR398675.1](https://www.ncbi.nlm.nih.gov/nuccore/OR398675.1) |
| A8III | [OR399147.1](https://www.ncbi.nlm.nih.gov/nuccore/OR399147.1) |
| A14II | [OR400161.1](https://www.ncbi.nlm.nih.gov/nuccore/OR400161.1) |
| A16I | [OR400166.1](https://www.ncbi.nlm.nih.gov/nuccore/OR400166.1) |

## Pipeline Overview

```
Raw Nanopore reads
    │
    ▼
QIIME2 (q-score quality filtering → 99% OTU clustering → RDP classifier)
    │
    ▼
MicrobiotaProcess (alpha/beta diversity, taxonomy, visualization)
    │
    ├──► ANCOM-BC2 (differential abundance, longitudinal design)
    │
    └──► PICRUSt2 → limma (predicted functional profiling)
             │
             └──► KEGG BRITE mapping (metabolic subcategory analysis)
```

### 1. QIIME2 Processing
- Quality filtering: q-score method (Oxford Nanopore long reads)
- OTU clustering: 99% similarity
- Taxonomy: RDP classifier (selected over Greengenes and SILVA for superior genus-level confidence and fewer unassigned OTUs)
- Output: OTU table, taxonomy table, phylogenetic tree

### 2. MicrobiotaProcess (R)
- Alpha diversity: Observed richness, Chao1, Shannon, Simpson
- Beta diversity: Bray-Curtis dissimilarity (Hellinger-transformed), PCoA
- PERMANOVA (adonis2, 999 permutations)
- Taxonomy composition: top 10 phyla and genera

### 3. ANCOM-BC2 (R)
- Differential abundance testing with bias correction
- Reference: Day 0 baseline
- Random effect: subject identity (longitudinal design)
- Significance: FDR-adjusted q < 0.05
- Separate models for human and animal arms

### 4. PICRUSt2 + limma (R)
- Functional prediction: PICRUSt2 (KEGG orthologs)
- Differential KO analysis: limma with repeated-measures correction
- Log₂-transformed abundances, Day 0 as reference
- KEGG BRITE hierarchy mapping for metabolic subcategory profiling
- Percentage change from baseline per subcategory per host

## Repository Structure

```
├── README.md
├── LICENSE
├── scripts/
│   ├── 01_qiime2_processing.sh          # QIIME2 pipeline (Nanopore reads)
│   ├── 02_microbiotaprocess_analysis.R   # Diversity, taxonomy, visualization
│   ├── 03_ancombc2_analysis.R            # Differential abundance (human + animal)
│   ├── 04_functional_analysis.R          # PICRUSt2 KO analysis + BRITE mapping
│   └── 05_supplementary_analyses.R       # Lactobacillus trajectory, genera tracking
├── data/
│   ├── human_mpse.rds                    # Human MicrobiotaProcess object
│   ├── mpse_animal.rds                   # Animal MicrobiotaProcess object
│   ├── Righteous_mpse.rds               # Combined (Food + Animal + Human)
│   ├── metadata.txt                      # Sample metadata
│   ├── cc_otu_table.txt                  # OTU count table
│   ├── cc_taxonomy_table.txt             # Taxonomy assignments
│   └── functional/
│       ├── KO_pred_metagenome_unstrat.tabular  # PICRUSt2 KO predictions
│       └── metadata.txt                        # Functional analysis metadata
├── results/
│   ├── ANCOMBC2_significant_genera.csv          # Human DA genera (23)
│   ├── ANCOMBC2_significant_genera_animal.csv   # Animal DA genera (3)
│   └── KO_significant_Day14_human.csv           # Significant KOs (2,890)
└── figures/
    ├── Figure_1.pdf    # Brukina vs Animal vs Human
    ├── Figure_2.pdf    # Animal gut diversity (Day 0–14)
    ├── Figure_3.pdf    # Human gut diversity (Day 0–14)
    ├── Figure_4.pdf    # ANCOM-BC2 + host divergence
    ├── Figure_5.pdf    # Functional analysis (KO volcano + BRITE heatmap)
    └── supplementary/
        ├── Figure_Lactobacillus_Trajectory.png
        ├── Figure_Top10_Genera_Trajectory_Human.png
        ├── Figure_Top10_Genera_Trajectory_Animal.png
        └── Figure_Network_Human_ggraph.png
```

## Software and Packages

| Software/Package | Version | Purpose |
|-----------------|---------|---------|
| QIIME2 | 2024.x | Sequence processing, OTU clustering |
| R | 4.5.x | Statistical computing |
| MicrobiotaProcess | 1.22.x | Microbiome data analysis and visualization |
| ANCOMBC | 2.12.x | Differential abundance (ANCOM-BC2) |
| phyloseq | 1.48.x | Microbiome data structures |
| limma | 3.60.x | Differential expression (functional) |
| PICRUSt2 | 2.5.x | Functional prediction from 16S |
| KEGGREST | 1.44.x | KEGG API access |
| ggplot2 | 3.5.x | Data visualization |
| ggpubr | 0.6.x | Statistical annotations |
| patchwork | 1.2.x | Multi-panel figure assembly |
| vegan | 2.6.x | PERMANOVA, ecological statistics |
| tidyverse | 2.0.x | Data manipulation |
| Inkscape | 1.3 | Figure assembly |

## Reproducibility

### QIIME2 Pipeline
```bash
# See scripts/01_qiime2_processing.sh for the full pipeline
# Key parameters:
# - Quality filtering: q-score method
# - OTU clustering: 99% similarity
# - Taxonomy: RDP classifier
```

### R Analysis
```r
# Install required packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("MicrobiotaProcess", "ANCOMBC", "phyloseq", "KEGGREST"))
install.packages(c("tidyverse", "ggpubr", "patchwork", "limma", "vegan"))

# Run the pipeline
source("scripts/02_microbiotaprocess_analysis.R")
source("scripts/03_ancombc2_analysis.R")
source("scripts/04_functional_analysis.R")
source("scripts/05_supplementary_analyses.R")
```

## Data Availability

- **Raw sequencing reads:** NCBI Sequence Read Archive, BioProject [accession pending]
- **16S rRNA gene sequences:** GenBank (OR398675.1, OR399147.1, OR400161.1, OR400166.1)
- **Processed data:** Available in this repository under `data/`
- **Analysis code:** Available in this repository under `scripts/`

## Citation

If you use this pipeline or data, please cite:

> Kagoha R, et al. Rapid human gut colonisation by a multi-strain *Limosilactobacillus fermentum* complex. *Gut Microbiome* (2025). [DOI pending]

## References

- **MicrobiotaProcess:** Xu S, et al. (2023). MicrobiotaProcess: A comprehensive R package for deep mining microbiome. *The Innovation*, 4(2):100388.
- **ANCOM-BC2:** Lin H & Peddada SD (2024). Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods*, 21:83–91.
- **PICRUSt2:** Douglas GM, et al. (2020). PICRUSt2 for prediction of metagenome functions. *Nature Biotechnology*, 38:685–688.
- **RDP Classifier:** Wang Q, et al. (2007). Naive Bayesian classifier for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Applied and Environmental Microbiology*, 73(16):5261–7.
- **Zhang et al. (2020):** Zhang Q, et al. A comprehensive analysis of the microbiota composition and gene expression in colorectal cancer. *BMC Microbiology*, 20:308.

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

## Contact

**Righteous Kagoha**
- Department of Molecular Biosciences, University of Kansas
- Department of Biochemistry, Cell and Molecular Biology, University of Ghana
- rkagoha@ku.edu | righteouskagoha@gmail.com
- ORCID: [0009-0003-1879-3854](https://orcid.org/0009-0003-1879-3854)
