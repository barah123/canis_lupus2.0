![App logo](https://github.com/barah123/canis_lupus2.0/blob/main/www/Screenshot%202025-09-04%20223841.png)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21287079.svg)](https://doi.org/10.5281/zenodo.21287079)
[![R tests](https://github.com/barah123/canis_lupus2.0/actions/workflows/r-tests.yml/badge.svg)](https://github.com/barah123/canis_lupus2.0/actions/workflows/r-tests.yml)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

---

## Table of Contents (NEEDS TO BE EDITED) 
- [Project Overview](#project-overview)
- [Features](#features)
- [How to Use](#how-to-use)
- [Key Analyses](#key-analyses)
- [Testing](#testing)
- [Recognition](#recognition)
- [How to Cite](#how-to-cite)
- [Contributing](#contributing)
- [License](#license)
- [Contact](#contact)

---
## Introduction
Bacterial communities inhabiting the skin, gastrointestinal tract, and our surrounding environment play important roles in human health, disease development, and the ecosystem. These microbial communities, collectively referred to as the microbiome, contribute to processes such as nutrient metabolism, immune system regulation, pathogen resistance, and maintenance of physiological homeostasis. Studying these communities allows researchers to characterize microbial diversity, investigate changes in community composition, and understand interactions between microorganisms and their hosts (Knight et al., 2018). Technological advancements in genomics and high-throughput sequencing technologies have substantially expanded our ability to characterize microbial communities without requiring the isolation and cultivation of individual microorganisms. In particular, sequencing of the bacterial 16S ribosomal RNA (rRNA) gene has become a widely used approach for profiling bacterial community composition and diversity across different environments and biological samples (Gotschlich et al., 2019).

Microbiome research also has particular importance in public health because microorganisms living in and around the human body play essential roles in maintaining health, regulating biological processes, and influencing disease susceptibility (Hou et al., 2022). Studying microbial communities in the gut, skin, and other body sites helps researchers understand how changes in microbial diversity and composition are associated with health conditions. For example, alterations in the gut microbiome have been associated with inflammatory bowel disease, obesity, type 2 diabetes, and other gastrointestinal and metabolic disorders (Hou et al., 2022; Shan et al., 2022). The microbiome also contributes to immune system development and regulation, helping protect against pathogens and maintain immune balance (Hou et al., 2022). Additionally, microorganisms can carry antimicrobial resistance (AMR) genes, making microbiome research relevant to understanding how resistance genes circulate and potentially contribute to the spread of resistant infections (Crits-Christoph et al., 2022). Beyond the gut, skin microbiome research provides insight into skin barrier function, inflammation, and conditions such as atopic dermatitis (Luger et al., 2021). Environmental microbiome research is also important because microbial communities contribute to nutrient cycling, soil health, and ecosystem stability (Sokol et al., 2022; Banerjee & van der Heijden, 2023). Collectively, understanding these microbial communities can help identify potential biomarkers of disease, improve our understanding of disease mechanisms, and inform the development of future prevention and treatment strategies. Importantly, many reported relationships between microbiome composition and disease are associative, and further research is needed to establish causality (Shan et al., 2022).
  
### How is microbiome data analyzed? 
Microbiome analysis involves experimental and computational steps, beginning with sample collection and ending with statistical interpretation of microbial community profiles. The selection of an appropriate sequencing approach depends on the research question, sample type, and level of microbial characterization required (Knight et al., 2018).

**Sample collection and DNA extraction** \
The first step involves collecting biological or environmental samples, such as stool, skin swabs, soil, or water. Microbial DNA is subsequently extracted from the samples to obtain genetic material for sequencing. Proper sample collection, storage, and DNA extraction are important because differences in sample handling and microbial cell disruption can introduce technical variation and influence the resulting microbial profiles (Liu et al., 2022).

**Sequencing** \
Several sequencing approaches are used to characterize microbial communities. 16S rRNA gene sequencing is commonly used to profile bacterial and archaeal community composition, while ITS sequencing is used to characterize fungal communities. Shotgun metagenomic sequencing analyzes total microbial DNA to identify microorganisms and assess their functional potential. In contrast, metatranscriptomic sequencing analyzes microbial RNA to investigate gene expression and understand which microbial functions are actively being performed within a community (Knight et al., 2018; Quince et al., 2017).

**Bioinformatics processing and taxonomic classification** \
Following sequencing, the raw reads undergo quality control to remove low-quality sequences and potential contaminants. Sequences are then processed using bioinformatics tools to identify unique microbial sequence variants. These may be represented as amplicon sequence variants (ASVs) or operational taxonomic units (OTUs), depending on the analytical approach. The resulting sequences are compared against reference databases, such as SILVA, to assign taxonomic classifications ranging from phylum to genus and, where resolution permits, species (Quast et al.2013, Callahan et al., 2016; Liu et al., 2022).

**Statistical analysis and interpretation** \
Once microbial sequences have been processed and classified, statistical analyses are performed to characterize microbial communities and investigate differences between sample groups. Researchers commonly examine alpha diversity, which describes microbial diversity within an individual sample, and beta diversity, which measures differences in microbial community composition between samples. Additional analyses may investigate the relative abundance of specific microbial taxa, identify differentially abundant microorganisms, and assess associations between microbial composition and clinical or environmental variables (Knight et al., 2018; Nearing et al., 2022).

## Objective

Here, we introduce CanisLupus2.0, a locally running Shiny application designed to facilitate the analysis, exploration, and visualization of microbiome data. The application was developed in response to limitations encountered with existing microbiome analysis platforms, including inconsistent performance, accessibility issues, and challenges with reproducibility when using web-based tools. By running locally on a user's device, CanisLupus2.0 provides a more accessible and controlled environment for microbiome data analysis, reducing reliance on external servers and internet connectivity. The application aims to streamline common microbiome analysis workflows by bringing data processing, statistical analysis, and visualization into a single interface, making these capabilities more approachable for researchers with varying levels of computational experience. Canis Lupus was developed to provide a practical and user-friendly alternative for exploring microbiome datasets.

---
## Main Features <a name="features"></a>
Need to rephrase all of this! 
- **Two data types**: Amplicon (ASV/OTU table + taxonomy) or shotgun taxonomic profiles can be uploaded to be analyzed. 
- **Preprocessing & QC**: Singleton removal and minimum-read-depth filtering (automatically skipped for relative-abundance profiles), with a sequencing-depth plot and downloadable dataset summary
- **Visual Exploration**: The tool provides interactive bar plots, pie charts, rarefaction curves, phylogenetic trees, and metacoder heat trees
- **Community Analysis**: Alpha/beta diversity, PERMANOVA, differential abundance, core microbiome, abundance heatmaps, and co-occurrence networks
- **Repeated-measures aware**: Automatically switches to a Friedman test instead of Kruskal-Wallis when a complete blocked/repeated-measures design is detected
- **User-Friendly UI**: Intuitive interface with themed styling
- **Runs Locally**: No server upload required, so unpublished data stays on your machine
- **Tested**: Automated `testthat` suite covering core helpers, run on every push via GitHub Actions

Revised version: 

- Supports two data types, allowing users to upload and analyze either amplicon data (ASV/OTU tables with taxonomy) or shotgun taxonomic profiles.
- Performs preprocessing and quality control through singleton removal and minimum-read-depth filtering (automatically skipped for relative-abundance profiles), while providing a sequencing-depth plot and a downloadable dataset summary.
- Enables interactive visual exploration through bar plots, pie charts, rarefaction curves, phylogenetic trees, and metacoder heat trees.
- Provides comprehensive microbial community analysis, including alpha and beta diversity, PERMANOVA, differential abundance analysis, core microbiome analysis, abundance heatmaps, and co-occurrence networks.
- Accounts for repeated-measures designs by automatically switching from the Kruskal–Wallis test to the Friedman test when a complete blocked or repeated-measures design is detected.
- Offers a user-friendly interface with intuitive navigation and themed styling.
- Runs entirely locally, eliminating the need for server uploads and ensuring unpublished data remains on the user's machine.
- Includes automated testing through a `testthat` suite that covers core helper functions and runs on every push via GitHub Actions.
 
 --- 
## Recognition & Adoption (usage) <a name="recognition"></a> 
One sentence giving context? 
Awards: 
- **1st Place, 2025 George Washington University Open Source Software Competition Awards**(link OSPO: https://ospo.gwu.edu/2025-student-open-source-awards-winners-0)
  
Conferences: 
- **Conference presentation** at **ISMB 2026** (Intelligent Systems
for Molecular Biology), Microbiome COSI track, hosted by the International Society for Computational Biology (ISCB) — Washington, .DC. (https://www.iscb.org/ismb2026/scientific-programme/posters)search for the title: B-192: CanisLupus2.0: An Open-Source Interactive Dashboard for Microbiome Data Analysis and Visualization

- **Conference Presentation:Regular at Talk at 2026 George Washington University Open Source Conference**(letter and website for talk: https://ospo.gwu.edu/open-source-conference-2026)
  
- **Poster presentation at George Washington University,Milken school of Public Health Research Day,date and linK here:** Wednesday, April 15, 2026, page 40 (https://emma assets.s3.amazonaws.com/ufigb/95ecdd1aa0d7395d3e0a703b38f061d8/GWSPH_Research_Day_2026_Abstract_Booklet_Updated04102026.pdf)

Revised Version: 

CanisLupus2.0 has received recognition for its contributions to open-source scientific software and has been showcased at university, interdisciplinary, and international scientific conferences, reflecting its relevance at the intersection of bioinformatics, microbiome research, and open science. 

Awards: 
- First Place – 2025 George Washington University Student Open Source Awards, Graduate Track: CanisLupus2.0 earned the highest distinction in the graduate category of the George Washington University Open Source Project Awards, a university-wide competition organized by the Open Source Program Office (OSPO) and supported by the Alfred P. Sloan Foundation. This achievement recognizes excellence in open-source software development and highlights the project's contribution to making sophisticated microbiome data analysis more accessible, reproducible, and user-friendly for the broader scientific community.(link OSPO: https://ospo.gwu.edu/2025-student-open-source-awards-winners-0)

Conferences: 
- International Poster Presentation – 34th Annual Conference on Intelligent Systems for Molecular Biology (ISMB 2026): CanisLupus2.0 was presented at the world's largest bioinformatics and computational biology conference, the flagship scientific meeting of the International Society for Computational Biology (ISCB), held July 12–16, 2026, in Washington, D.C. The conference brought together over 2,000 participants from around the world, including leading researchers, scientists, and developers. Featured within the specialized Microbiome Community of Special Interest (COSI) track, the presentation, titled “CanisLupus2.0: An Open-Source Interactive Dashboard for Microbiome Data Analysis and Visualization” (Poster B-192), showcased the platform on a premier international scientific stage, highlighting its contribution to advancing accessible, interactive, and reproducible microbiome research.(https://www.iscb.org/ismb2026/scientific-programme/posters)search for the title: B-192: CanisLupus2.0: An Open-Source Interactive Dashboard for Microbiome Data Analysis and Visualization

- Oral Presentation – George Washington University Open Source Conference (OSCON 2026): CanisLupus2.0 was featured in a 15-minute regular-session oral presentation titled “CanisLupus2.0: Microbiome Analysis Dashboard” on March 23, 2026, at GW's second annual Open Source Conference in Washington, D.C. The presentation showcased the platform's application of open-source software to microbiome research and data analysis. (https://ospo.gwu.edu/open-source-conference-2026)

- Research Poster Presentation – George Washington University Milken Institute School of Public Health Research Day 2026: CanisLupus2.0 was presented at the annual Research Day on Wednesday, April 15, 2026, highlighting its relevance to microbiome research, computational biology, and public health. The project demonstrated how open-source analytical tools can facilitate accessible and reproducible microbiome data analysis. (https://emma assets.s3.amazonaws.com/ufigb/95ecdd1aa0d7395d3e0a703b38f061d8/GWSPH_Research_Day_2026_Abstract_Booklet_Updated04102026.pdf)

---
## How to Use <a name="how-to-use"></a>
You can run the app via GitHub Actions ((see [`.github/workflows/r-tests.yml`](.github/workflows/r-tests.yml)): 
```r 
testthat::test_dir("tests/testthat")
```

You can run the app locally through R: 
1. Install R and the required libraries and packages 
Packages Required:
Install Bioconductor packages if not installed:
install.packages("BiocManager")
CRAN packages: 
cran_packages <- c(
  "shiny",
  "microbiome",
  "plotly",
  "DT",
  "vegan",
  "ape",
  "ggplot2",
  "tidyverse",
  "metacoder",
  "networkD3",
  "heatmaply",
  "patchwork",
  "RColorBrewer",
  "viridis",
  "igraph",
  "cowplot",
  "ggdendro",
  "dendextend",
  "reshape2",
  "scales"
)


2. Open and run `app.R` — the Shiny app opens in your browser
    
3. Sample datasets can be downloaded from the Repository (UPLOAD Colorectal cancer DATA) 
   
| Dataset | Folder | Data type | Notes |
|---|---|---|---|
| Human skin microbiome | `skin_data/` | Amplicon (ASV table) | Body-site comparison, used for validation |
| Inflammatory bowel disease (IBD) | `IBD_data/` | Amplicon (ASV table) | Includes a phylogenetic tree |
| Colorectal cancer vs. control / HMP body sites | `sample_data_shotgun/` | Shotgun (MetaPhlAn profiles) |  

4. Upload data on the Data Upload & QC tab:
   - Upload data on its specific format option (ASV table, taxonomy table, metadata table, phylogenetic tree)
     
5. Click **Load & process data** and review the sequencing-depth plot and dataset summary

6. Explore the **Diversity**, **Taxonomy**, **Phylogenetics**, **Networks**, and **Statistics** menus with different taxonomic levels, grouping variables, and statistical parameters
   
These are the plots that will be created:
<div align="center">
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/Screenshot%202025-11-04%20134710.png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/newplot2.png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/newplot3.png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/newplot4.png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/newplot (13).png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/newplot (11).png" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/Screenshot 2026-03-12 210309.jpg" width="45%" />
  <img src="https://github.com/barah123/canis_lupus2.0/blob/main/www/Screenshot 2026-03-12 210529.png" width="45%" />
</div>
   
---

## Key Analyses <a name="key-analyses"></a>
- **Taxonomic profiling**: interactive stacked bar plots, pie charts, and metacoder heat trees at user-selected taxonomic levels
- **Alpha diversity**: Observed richness, Chao1, ACE, Shannon, Simpson, InvSimpson, and Fisher indices, with per-sample, by-group, and group-comparison (Kruskal-Wallis or Friedman) views
- **Beta diversity**: PCoA, NMDS, RDA, and CCA ordination over Bray-Curtis, Jaccard, (weighted) UniFrac, or Euclidean distance, with PERMANOVA group testing
- **Phylogenetics**: interactive phylogenetic tree viewer (rectangular, circular, fan, or radial layout)
- **Core microbiome**: detection of taxa consistently present across samples at user-defined abundance and prevalence thresholds
- **Networks & clustering**: CLR-normalised abundance heatmaps, hierarchical clustering/dendrograms, and taxon co-occurrence networks
- **Differential abundance**: Kruskal-Wallis (or Friedman for repeated measures) per taxon with Benjamini-Hochberg correction, shown as volcano plots and results tables
- **Data transformations**: CLR and compositional transformation views (ordination and distribution)

Revised Section: 

CanisLupus2.0 integrates a comprehensive suite of ecological, taxonomic, phylogenetic, and statistical methods within a single analytical framework, allowing researchers to investigate microbial community composition, diversity, structure, and associations across different experimental conditions.

- Taxonomic Composition and Profiling: Explore microbial community composition through interactive stacked bar plots, pie charts, and metacoder heat trees, with customizable taxonomic resolution and metadata-based grouping.
- Alpha Diversity Analysis: Characterize within-sample microbial richness, evenness, and diversity using seven ecological indices: Observed richness, Chao1, ACE, Shannon, Simpson, Inverse Simpson, and Fisher's alpha. Visualize diversity at the individual sample and group levels, assess sampling depth through rarefaction curves, and evaluate statistical differences using Kruskal–Wallis or Friedman tests, depending on the experimental design.
- Beta Diversity and Multivariate Analysis: Investigate between-sample variation in microbial community composition using Principal Coordinates Analysis (PCoA), Non-metric Multidimensional Scaling (NMDS), Redundancy Analysis (RDA), and Canonical Correspondence Analysis (CCA). Supported dissimilarity and distance metrics include Bray–Curtis, Jaccard, weighted and unweighted UniFrac, and Euclidean distance, with Permutational Multivariate Analysis of Variance (PERMANOVA) available for evaluating group-level differences in community composition.
- Phylogenetic Analysis: Explore evolutionary relationships among microbial taxa through interactive phylogenetic tree visualizations, with support for rectangular, circular, fan, and radial layouts.
- Core Microbiome Identification: Identify microbial taxa consistently present across samples using customizable abundance and prevalence thresholds, facilitating the characterization of shared microbial community members.
- Microbial Co-occurrence Networks and Hierarchical Clustering: Investigate microbial association patterns and community structure through taxon co-occurrence networks, centered log-ratio (CLR) transformed abundance heatmaps, hierarchical clustering, and dendrograms.
- Differential Abundance Analysis: Identify microbial taxa exhibiting statistically significant abundance differences across experimental groups using taxon-level Kruskal–Wallis or Friedman tests, with Benjamini–Hochberg multiple-testing correction to control the false discovery rate (FDR). Results are presented through volcano plots and detailed statistical results tables.
- Compositional Data Analysis and Transformation: Explore the compositional properties of microbiome datasets through centered log-ratio (CLR) and compositional transformations, supported by ordination and distribution visualizations.
- Experimental Design-Aware Statistical Testing: Automatically distinguish between independent-group and complete blocked or repeated-measures designs, selecting the appropriate nonparametric statistical test (Kruskal–Wallis or Friedman) for applicable alpha diversity and differential abundance analyses.
---

## How to Cite <a name="how-to-cite"></a>
If you use CanisLupus2.0 in your work, please cite the software release:

> Appiah, P., Fadaq, A., Banda-Arnold, E., De Torres, C., Perez-Losada, M., Ortega-Santos, C., & Crandall, K. (2026). *CanisLupus 2.0: An Interactive R Shiny Application for Microbiome Data Analysis* (Version v2.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21287079

---
## Reference List

Gotschlich, E. C., Colbert, R. A., & Gill, T. (2019). Methods in microbiome research: Past, present, and future. Best Practice & Research Clinical Rheumatology, 33(6), Article 101498. https://doi.org/10.1016/j.berh.2020.101498

Banerjee, S., & van der Heijden, M. G. A. (2023). Soil microbiomes and one health. Nature Reviews Microbiology, 21, 6–20. https://doi.org/10.1038/s41579-022-00779-w

Callahan, B. J., McMurdie, P. J., Rosen, M. J., Han, A. W., Johnson, A. J. A., & Holmes, S. P. (2016). DADA2: High-resolution sample inference from Illumina amplicon data. Nature Methods, 13(7), 581–583. https://doi.org/10.1038/nmeth.3869

Crits-Christoph, A., Hallowell, H. A., Koutouvalis, K., & Suez, J. (2022). Good microbes, bad genes? The dissemination of antimicrobial resistance in the human microbiome. Gut Microbes, 14(1), 2055944. https://doi.org/10.1080/19490976.2022.2055944

Hou, K., Wu, Z.-X., Chen, X.-Y., Wang, J.-Q., Zhang, D., Xiao, C., Zhu, D., Koya, J. B., Wei, L., Li, J., & Chen, Z.-S. (2022). Microbiota in health and diseases. Signal Transduction and Targeted Therapy, 7, Article 135. https://doi.org/10.1038/s41392-022-00974-4

Knight, R., Vrbanac, A., Taylor, B. C., Aksenov, A., Callewaert, C., Debelius, J., Gonzalez, A., Kosciolek, T., McCall, L.-I., McDonald, D., Melnik, A. V., Morton, J. T., Navas, J., Quinn, R. A., Sanders, J. G., Swafford, A. D., Thompson, L. R., Tripathi, A., Xu, Z. Z., ... Dorrestein, P. C. (2018). Best practices for analysing microbiomes. Nature Reviews Microbiology, 16, 410–422. https://doi.org/10.1038/s41579-018-0029-9

Luger, T., Amagai, M., Dreno, B., Dagnelie, M.-A., Liao, W., Kabashima, K., Schikowski, T., Proksch, E., Elias, P. M., Simon, M., Simpson, E., Grinich, E., & Schmuth, M. (2021). Atopic dermatitis: Role of the skin barrier, environment, microbiome, and therapeutic agents. Journal of Dermatological Science, 102(3), 142–157. https://doi.org/10.1016/j.jdermsci.2021.04.007

Nearing, J. T., Douglas, G. M., Hayes, M. G., MacDonald, J., Desai, D. K., Allward, N., Jones, C. M. A., Wright, R. J., Dhanani, A. S., Comeau, A. M., & Langille, M. G. I. (2022). Microbiome differential abundance methods produce different results across 38 datasets. Nature Communications, 13, Article 342. https://doi.org/10.1038/s41467-022-28034-z

Quince, C., Walker, A. W., Simpson, J. T., Loman, N. J., & Segata, N. (2017). Shotgun metagenomics, from sampling to analysis. Nature Biotechnology, 35, 833–844. https://doi.org/10.1038/nbt.3935

Shan, Y., Lee, M., & Chang, E. B. (2022). The gut microbiome and inflammatory bowel diseases. Annual Review of Medicine, 73, 455–468. https://doi.org/10.1146/annurev-med-042320-021020

Sokol, N. W., et al. (2022). Life and death in the soil microbiome: How ecological processes influence biogeochemistry. Nature Reviews Microbiology, 20, 415–430. https://doi.org/10.1038/s41579-022-00695-z

Quast, C., Pruesse, E., Yilmaz, P., Gerken, J., Schweer, T., Yarza, P., Peplies, J., & Glöckner, F. O. (2013). The SILVA ribosomal RNA gene database project: Improved data processing and web-based tools. Nucleic Acids Research, 41(D1), D590–D596. https://doi.org/10.1093/nar/gks1219

## License <a name="license"></a>

This project is licensed under the terms of the [MIT license](LICENSE).
You are free to use, modify, and distribute this work, subject to the
conditions specified in the LICENSE file.

---

### Contact <a name="Contact"></a>
For questions or collaboration, please contact: [pyappiah561@gmail.com](mailto:pyappiah561@gmail.com)

