---
title: 'CanisLupus 2.0: An Interactive R Shiny Application for Microbiome Data Analysis'
tags:
  - R
  - Shiny
  - microbiome
  - bioinformatics
  - amplicon sequencing
  - diversity analysis
authors:
  - name: Philip Y. Appiah
    orcid: 0009-0002-0706-2506
    affiliation: 1
  - name: Alaa Fadaq
    orcid: 0009-0008-2635-8912
    affiliation: 1
  - name: Clara De Torres Ensenat
    orcid: 0009-0003-6851-0146
    affiliation: 2
  - name: Elizabeth Banda-Arnold
    orcid: 0009-0002-5004-4944
    affiliation: 1
  - name: Marcos Pérez-Losada
    orcid: 0000-0002-2585-4657
    affiliation: 1
  - name: Carmen P. Ortega-Santos
    orcid: 0000-0002-0071-1190
    affiliation: 2
  - name: Keith A. Crandall
    orcid: 0000-0002-0836-3389
    affiliation: 1
affiliations:
  - name: Department of Biostatistics and Bioinformatics, Computational Biology Institute, Milken Institute School of Public Health, The George Washington University, Washington, DC, 20052
    index: 1
  - name: Department of Exercise and Nutrition Sciences, Milken Institute School of Public Health, The George Washington University, Washington, DC, 20052
    index: 2
date: 05 July 2026
bibliography: paper.bib
---

# Summary

Microbiome research increasingly relies on amplicon sequencing (e.g., 16S rRNA, ITS)
and shotgun metagenomic sequencing to characterize microbial community composition
and structure across sample groups. While these data types are common, downstream
analysis typically requires combining multiple specialized R packages with
substantial custom scripting, creating a barrier for researchers without a
programming background. `CanisLupus 2.0` is an R Shiny application that runs
on the user's local machine, providing an integrated, no-code interface for
a standard microbiome exploratory
analysis workflow: users upload amplicon sequence variant/OTU tables or shotgun
taxonomic profiles, along with taxonomy tables, sample metadata, and phylogenetic
trees, and the application handles preprocessing and interactive visualization
through a single dashboard.

# Statement of need

Many microbiome analysis pipelines exist as command-line R or Python packages that
assume fluency in scripting, package-specific data structures (e.g., `phyloseq`
objects), and statistical methodology. This creates a steep barrier for wet-lab
researchers, clinicians, and students who generate or need to interpret microbiome
data but lack a computational background. Existing web-based microbiome tools
often support only a subset of the standard exploratory workflow (e.g., taxonomic
summaries alone) or require submitting data to a third-party server, raising data
privacy concerns for unpublished or sensitive datasets.

`CanisLupus 2.0` addresses this gap by (1) supporting a broad set of standard
exploratory and statistical analyses in a single interface, including
preprocessing, taxonomic profiling, alpha and beta diversity with
PERMANOVA, differential abundance testing with false-discovery-rate
correction, compositional data analysis, phylogenetic visualization,
rarefaction, core microbiome identification, and co-occurrence network
analysis, with automatic selection between independent-groups and
repeated-measures statistical tests depending on the experimental design;
(2) running entirely on the user's own device, with no
server upload, so data never needs to leave the user's institution; and
(3) requiring no R programming knowledge to operate, while remaining fully
open source so computationally inclined users can extend or audit the
underlying methods.

# State of the field

Several existing tools address parts of the microbiome analysis workflow.
Command-line R packages such as `phyloseq` [@mcmurdie2013phyloseq] and `vegan`
[@oksanen2013package] provide the underlying statistical and ecological methods
that most downstream tools, including `CanisLupus 2.0`, build on, but require
scripting proficiency to use directly. Packages such as `metacoder`
[@foster2017metacoder] extend this further with hierarchical taxonomic
visualization ("heat trees"), and `ggtree` [@yu2017ggtree] provides
publication-quality phylogenetic tree annotation, both of which require
familiarity with R's plotting and data-manipulation idioms. Web-based platforms
(e.g., hosted microbiome analysis portals) lower this barrier but typically
require uploading data to a third-party server and often expose only a
constrained subset of possible analyses. `CanisLupus 2.0` differentiates itself
by combining a broad set of standard exploratory and statistical analyses in
a single locally-run dashboard that requires no scripting and no data
upload, while remaining fully open source.

# Functionality

`CanisLupus 2.0` is built in R using the `shiny` framework [@chang2015shiny]
and the `phyloseq` package [@mcmurdie2013phyloseq] as its core data structure,
with phylogenetic handling via `ape` [@paradis2019ape] and `ggtree`
[@yu2017ggtree], taxonomic visualization via `metacoder` [@foster2017metacoder],
diversity statistics via `vegan` [@oksanen2013package], and general data
manipulation via the `tidyverse` [@wickham2019tidyverse]. The application
accepts either amplicon data (ASV/OTU tables with taxonomy) or shotgun
taxonomic profiles, and adapts preprocessing automatically to the data type
provided. Key features include:

- **Data input and preprocessing**: upload of amplicon (ASV/OTU) or shotgun
  taxonomic tables, taxonomy tables, sample metadata, and phylogenetic tree
  files, with singleton removal and minimum-read-depth filtering (skipped
  automatically for relative-abundance profiles), a sequencing-depth plot,
  and a downloadable dataset summary.
- **Taxonomic profiling**: interactive stacked bar plots, pie charts, and
  `metacoder` heat trees of community composition at user-selected
  taxonomic levels.
- **Alpha diversity**: seven ecological indices (observed richness, Chao1,
  ACE, Shannon, Simpson, inverse Simpson, Fisher's alpha), rarefaction
  curves, and group-level comparisons using the Kruskal-Wallis or Friedman
  test, selected automatically depending on whether the experimental design
  is independent-groups or complete blocked/repeated-measures.
- **Beta diversity and multivariate analysis**: PCoA, NMDS, RDA, and CCA
  ordination using Bray-Curtis, Jaccard, weighted/unweighted UniFrac, or
  Euclidean distance, with PERMANOVA for group-level comparisons.
- **Differential abundance analysis**: taxon-level Kruskal-Wallis or
  Friedman tests with Benjamini-Hochberg false-discovery-rate correction,
  reported as volcano plots and results tables.
- **Phylogenetic visualization**: rectangular, circular, fan, and radial
  tree layouts via `ggtree`.
- **Core microbiome identification**: detection of taxa consistently
  present across samples at user-defined abundance and prevalence
  thresholds.
- **Compositional data analysis**: centered log-ratio (CLR) transformation
  with associated ordination and distribution visualizations.
- **Co-occurrence networks and clustering**: taxon co-occurrence networks,
  CLR-transformed abundance heatmaps, and hierarchical clustering with
  dendrograms.

The application runs entirely locally and ships with two example amplicon
datasets so new users can explore its functionality before uploading their
own data: a human skin microbiome dataset generated through a published
project-based-learning genomics activity involving two of the co-authors
[@perezlosada2020grandma], and an inflammatory bowel disease dataset.

# Research impact statement

`CanisLupus 2.0` has been used to analyze gut microbiome data for the Fit Gut
Lab at George Washington University and formed the basis of the first
author's (P.Y.A.) thesis research, including exploratory analysis of the
microbiome dataset underlying a submitted preprint on diet soda consumption
and gut microbiome function [@appiah2026dietsoda]. The software received
first place at the George Washington
University Open Source Software Awards, was presented at the GW Open Source
Program Office (OSPO) Conference in 2026, and was accepted as a poster
presentation at the Intelligent Systems for Molecular Biology (ISMB) 2026
conference, Microbiome COSI track, hosted by the International Society for
Computational Biology, in Washington, D.C.

# AI usage disclosure

The application code for `CanisLupus 2.0` was written entirely by the first
two authors (P.Y.A. and A.F.) without the use of AI coding assistants.
Claude Sonnet 5 (Anthropic) was used to help draft and revise supporting
project documentation for this submission, including this paper,
`CITATION.cff`, `CONTRIBUTING.md`, `README.md`, and scaffolding for the
automated test suite, through copy-editing, drafting, and test scaffolding.
All AI-assisted output was reviewed, edited, and validated by the authors, who
made all core design and content decisions, before inclusion.

# Acknowledgements

The authors thank the George Washington University Department of Biostatistics
and Bioinformatics, and the Fit Gut Lab, for support during the development and
research application of this software.

# References
