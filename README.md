# Regulators of light-limited photosynthesis across the energy sorghum canopy

R code for the analyses in:

> De Silva K, Pelech E, Singh A, Maodzeka A, Lawson T, Long SP, Brooks MD, Leonelli LB. *Leveraging Canopy Position to Reveal Regulators of Photosynthesis in Energy Sorghum*. *Journal of Experimental Botany* (in review). [DOI to be added]

We combined field light-response measurements, RNA-seq and gene regulatory network (GRN) inference to identify transcription factors (TFs) that regulate light-limited photosynthesis in five field-grown energy sorghum (*Sorghum bicolor*) accessions. Upper and lower canopy leaves were sampled from shaded inner rows and sunlit border rows, giving three contrasts: light (L; inner- vs border-bottom), development (D; border-bottom vs border-top) and light × development (L×D; inner-bottom vs inner-top). Candidate TFs were validated with DAP-seq and EMS mutant phenotyping.

## Repository contents

Scripts are numbered in the order they are run. Each R Markdown file reads the outputs of the previous steps.

| Script | What it does | Main outputs |
|---|---|---|
| `01_Traitderivation.Rmd` | Derives photosynthetic traits from the field light-response curves (ΦCO₂,max, ΦJ, ΦG, ΦPSII, ETR, A/g<sub>sw</sub>, A/ΦPSII, ΦPSII/ΦCO₂) and joins canopy light data | Processed trait table (Table S2) |
| `02_Traitplots.Rmd` | Two-way ANOVA (genotype × leaf category; BH-adjusted across traits) and Tukey's HSD for the L, D and L×D contrasts; canopy light interception (repeated-measures mixed model); trait figures | Fig. 1, ANOVA and contrast tables |
| `03_DESeq-DEGanalysis.Rmd` | Differential expression with DESeq2 (~ Block + Genotype + Category) for the L, D and L×D contrasts; DEG overlaps; GO (topGO, elim, Fisher's exact test) and KEGG enrichment | Combined DEG table, GO/KEGG results, Fig. 2 |
| `04_GeneTraitCorrleation.Rmd` | Pearson correlations between gene expression and photosynthetic traits (psych::corr.test, BH-adjusted) to define trait-associated genes | Gene–trait correlation tables |
| `05_Networkconstruction.Rmd` | Infers GRNs from DEG expression with GENIE3, CLR and ARACNE (BioNERO); prepares input files for GRNBoost2 | Network edge lists |
| `06_BuildingConsensus_DEG-GRNs.Rmd` | Scales and compares the four networks (edge overlap, Jaccard similarity), keeps the top 20% edges, builds a consensus network supported by both method families, and filters edges by accessible chromatin (ATAC-seq) | Consensus GRN |
| `07_NetworkConnectivity_rankingTFs.Rmd` | Builds trait subnetworks from gene–trait correlations; ranks TFs by outdegree, betweenness and eigenvector centrality (igraph), Bayesian-average trait correlation and target enrichment (hypergeometric test); combines trait scores into an overall score | TF ranking tables, Fig. 3 |
| `08_DAPseq_processing.Rmd` | Filters DAP-seq peaks to promoter regions and accessible chromatin, and to genes in the GRN | Filtered DAP-seq target lists |
| `09_DAPseq_validatingGRNtfs.Rmd` | Tests overlap between DAP-seq targets and GRN-predicted targets (hypergeometric test, BH-adjusted), within trait subnetworks; GO enrichment of supported targets; target-expression plots | Fig. 4, overlap tables |
| `10_Mutant-trait_stattests.Rmd` | EMS mutant physiology: light-response curves analysed with linear mixed models (line × PPFD, plant as random effect; Dunnett's contrasts against the same-screen BTx623), and Welch's t-tests for single-light and derived traits | Fig. 5, Fig. S8, mutant statistics tables |
| `topGOenrichment_Sbicolor.R` | Helper: GO annotation and topGO enrichment function (`topGoBPAnalysis`), sourced by scripts 03 and 09 | |
| `cluserProfiler_KEGG_Sbicolor.R` | Helper: KEGG pathway enrichment function (`keggPathwayAnalysis`), sourced by scripts 03 and 09 | |

## Data availability

| Data | Where |
|---|---|
| RNA-seq reads | Phytozyme: https://data.jgi.doe.gov/search?q=JGI_ID%3A%60510342%60&t=advanced  |
| DAP-seq reads and peaks | GEO: GSE358264 |
| Processed physiology and trait data | Supplementary Tables S2 and S9 of the paper |
| Consensus GRN and TF rankings | Supplementary Tables S4 and S5 of the paper |
| ATAC-seq data used for chromatin filtering | Lu Z, Marand AP, Ricci WA, Ethridge CL, Zhang X, Schmitz RJ. 2019. The prevalence, evolution and chromatin signatures of plant regulatory elements. Nature Plants 5, 1250–1259.  |

Sequencing was carried out by the U.S. Department of Energy Joint Genome Institute (proposal 510342; DOI: 10.46936/10.25585/60012309).

## Requirements

Analyses were run in R (v4.5.2). Main packages:

- **Physiology:** lme4, lmerTest, emmeans, broom, multcompView
- **Expression:** DESeq2, topGO, GO.db, GeneOverlap, psych, biomaRt, clusterProfiler, KEGGREST
- **Networks:** BioNERO, GENIE3, igraph, RobustRankAggreg, WGCNA, dynamicTreeCut
- **DAP-seq:** GenomicRanges, IRanges, rtracklayer
- **Data handling and plotting:** tidyverse (dplyr, tidyr, purrr, stringr, readr, tibble), data.table, ggplot2, ggpubr, ggtext, ggrepel, ggnewscale, ggbreak, ggwordcloud, patchwork, ComplexHeatmap, RColorBrewer, scales, fmsb, plotly, visNetwork

Install with:

```r
install.packages(c("tidyverse", "data.table", "ggpubr", "ggtext", "ggrepel", "ggnewscale",
                   "ggbreak", "ggwordcloud", "patchwork", "RColorBrewer", "scales", "fmsb",
                   "plotly", "visNetwork", "lme4", "lmerTest", "emmeans", "broom",
                   "multcompView", "psych", "igraph", "RobustRankAggreg",
                   "WGCNA", "dynamicTreeCut", "here"))
BiocManager::install(c("DESeq2", "topGO", "GO.db", "GeneOverlap", "GENIE3", "BioNERO",
                       "biomaRt", "clusterProfiler", "KEGGREST",
                       "GenomicRanges", "IRanges", "rtracklayer", "ComplexHeatmap"))
```

Exact package versions are listed in `sessionInfo.txt`.

**External tools:** GRNBoost2 was run outside R with [Arboreto/Inferelator], using the files written by `04_Networkconstruction.Rmd`. DAP-seq libraries were processed and peaks called before `07_DAPseq_processing.Rmd`.

## Running the scripts

1. Clone the repository and download the data listed above.
2. Arrange the project folder as below. All paths in the scripts are relative to the project root:

   ```
   project_root/
   ├── scripts/            # this repository (scripts and helpers)
   ├── data/               # raw and processed data
   │   └── geneAnnotations/   # Sbicolor_454_v3.1.1.annotation_info.txt, Sbicolor.TFs.csv,
   │                          # grassius_tffamily.csv, annotation.csv
   └── results/            # network and analysis outputs
   ```

3. Each script sets its working directory to the project root with `here::here()`. If the project root is not detected automatically (no `.Rproj`, `.git` or `.here` file), run once:
   ```r
   here::set_here("path/to/project_root")
   ```
4. Run the scripts in numerical order (`01_` to `10_`). Figures are saved with `cairo_pdf` so that Greek letters render correctly.

## Reference genome and annotations

*Sorghum bicolor* BTx623 v3.1.1 (Phytozome). TF annotations from [PlantTFDB/GRASSIUS].

## Citation

If you use this code, please cite the paper above. [Add a Zenodo DOI for this repository at release.]

## Contact

Kithmee De Silva, Department of Plant Biology, University of Illinois Urbana-Champaign. For questions, please open an issue in this repository.

## License

[MIT / CC BY 4.0 — choose before release]
