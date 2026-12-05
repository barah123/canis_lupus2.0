#!/usr/bin/env Rscript
# Validation analysis for the CanisLupus 2.0 bioRxiv manuscript: replicates
# the application's default analysis pipeline against its own bundled
# skin_data/, under two quality-control configurations, and compares the
# differential abundance results against the biomarker taxa reported in
# Perez-Losada et al. (2020), the source study for skin_data/.
#
# Run from the repository root:
#   Rscript manuscript/validation_analysis.R
#
# Sources the application's own helper functions (everything in app.R
# before the Shiny UI definition) rather than reimplementing preprocessing
# or statistics independently, so the numbers reported are what the
# application itself would produce.

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ape)
  library(ggplot2)
  library(ggtree)
})

repo <- "."
out_dir <- file.path(repo, "manuscript", "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

app_lines <- readLines(file.path(repo, "app.R"))
ui_start <- grep("^ui <- ", app_lines)[1]
helper_env <- new.env()
eval(parse(text = app_lines[1:(ui_start - 1)]), envir = helper_env)
attach(helper_env, warn.conflicts = FALSE)

# ---- Load exactly as app.R's demo path does --------------------------------
asv     <- read.csv(file.path(repo, "skin_data/ASV.csv"), row.names = 1, check.names = FALSE)
tax_mat <- as.matrix(read.csv(file.path(repo, "skin_data/taxonomy.csv"), row.names = 1))
meta    <- read.csv(file.path(repo, "skin_data/metadata.csv"), row.names = 1)

shared <- intersect(colnames(asv), rownames(meta))
asv  <- asv[, shared, drop = FALSE]
meta <- meta[shared, , drop = FALSE]

ps_raw <- phyloseq(otu_table(as.matrix(asv), taxa_are_rows = TRUE),
                    tax_table(tax_mat), sample_data(meta))
tree <- read.tree(file.path(repo, "skin_data/tree.txt"))
ps_raw <- merge_phyloseq(ps_raw, tree)

cat("Loaded:", ntaxa(ps_raw), "ASVs x", nsamples(ps_raw), "samples (",
    length(unique(meta$student)), "subjects x", length(unique(meta$region)),
    "body sites)\n\n")

apply_filters <- function(ps, min_reads) {
  ps <- prune_samples(sample_sums(ps) >= min_reads, ps)
  ps <- remove_singletons(ps)
  prune_taxa(taxa_sums(ps) > 0, ps)
}

# ---- Part 1: alpha/beta diversity under two QC configurations -------------
run_regime <- function(ps, label, min_reads) {
  cat("=====", label, "(min_reads =", min_reads, ") =====\n")
  meta_df <- as(sample_data(ps), "data.frame")
  meta_df$region  <- as.factor(meta_df$region)
  meta_df$student <- as.factor(meta_df$student)
  cat("n =", nrow(meta_df), "samples;", ntaxa(ps), "ASVs after filtering\n")
  cat("Samples per region:\n"); print(table(meta_df$region))

  complete <- is_complete_block_design(meta_df$region, meta_df$student)
  cat("Complete block design? ", complete, "\n")
  test_choice <- choose_alpha_test(group = meta_df$region, block = meta_df$student,
                                    block_var = "student", group_var = "region")
  cat("Test CanisLupus 2.0 would select:", test_choice, "\n\n")

  alpha <- compute_alpha(ps, measures = c("Observed", "Shannon", "Simpson"), is_relative = FALSE)
  alpha <- alpha[rownames(meta_df), ]
  alpha$region  <- meta_df$region
  alpha$student <- meta_df$student

  cat("Alpha diversity by region (mean):\n")
  print(aggregate(cbind(Observed, Shannon, Simpson) ~ region, data = alpha, FUN = mean))

  if (identical(test_choice, "friedman")) {
    cat("\nFriedman test (Shannon ~ region, blocked by student):\n")
    print(friedman.test(alpha$Shannon, groups = alpha$region, blocks = alpha$student))
    cat("\nFriedman test (Observed ~ region, blocked by student):\n")
    print(friedman.test(alpha$Observed, groups = alpha$region, blocks = alpha$student))
  } else {
    cat("\nKruskal-Wallis test (Shannon ~ region):\n")
    print(kruskal.test(alpha$Shannon ~ alpha$region))
    cat("\nKruskal-Wallis test (Observed ~ region):\n")
    print(kruskal.test(alpha$Observed ~ alpha$region))
  }

  ps_rel <- normalise_for_beta(ps, "relative")
  dist_bray <- phyloseq::distance(ps_rel, method = "bray")
  ord <- ordinate(ps_rel, method = "PCoA", distance = dist_bray)

  set.seed(42)
  if (complete) {
    form <- stats::as.formula("dist_bray ~ student + region")
    perm <- vegan::adonis2(form, data = meta_df, permutations = 999,
                            strata = meta_df$student, by = "terms")
    cat("\nPERMANOVA, Bray-Curtis on relative abundance, blocked by student:\n")
  } else {
    form <- stats::as.formula("dist_bray ~ region")
    perm <- vegan::adonis2(form, data = meta_df, permutations = 999)
    cat("\nPERMANOVA, Bray-Curtis on relative abundance, unblocked:\n")
  }
  print(perm)

  bd <- vegan::betadisper(dist_bray, meta_df$region)
  cat("\nHomogeneity of dispersion (betadisper):\n")
  print(anova(bd))

  list(meta_df = meta_df, alpha = alpha, ord = ord, perm = perm, bd = bd,
       complete = complete, test_choice = test_choice)
}

ps_default <- apply_filters(ps_raw, min_reads = 1000)
res_default <- run_regime(ps_default, "DEFAULT SETTINGS", min_reads = 1000)

cat("\n\n")
ps <- apply_filters(ps_raw, min_reads = 0)   # complete-design configuration, used below
res_complete <- run_regime(ps, "MIN READS RELAXED TO 0", min_reads = 0)
meta_df <- res_complete$meta_df

saveRDS(list(default = res_default, complete = res_complete),
        file.path(out_dir, "diversity_results.rds"))

p_alpha <- ggplot(res_complete$alpha, aes(x = region, y = Shannon, fill = region)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1.3, alpha = 0.6) +
  theme_bw(base_size = 13) +
  labs(x = "Body site", y = "Shannon diversity", fill = "Body site") +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "fig1_alpha.png"), p_alpha, width = 5.5, height = 4.2, dpi = 300)

ord <- res_complete$ord
ord_df <- data.frame(ord$vectors[, 1:2])
colnames(ord_df) <- c("Axis1", "Axis2")
ord_df$region <- meta_df$region
eig <- ord$values$Relative_eig
pct1 <- round(100 * eig[1], 1); pct2 <- round(100 * eig[2], 1)

p_beta <- ggplot(ord_df, aes(x = Axis1, y = Axis2, color = region)) +
  geom_point(size = 2.4, alpha = 0.85) +
  stat_ellipse(type = "norm", linewidth = 0.4) +
  theme_bw(base_size = 13) +
  labs(x = paste0("PCoA1 (", pct1, "%)"), y = paste0("PCoA2 (", pct2, "%)"), color = "Body site")
ggsave(file.path(out_dir, "fig2_beta.png"), p_beta, width = 5.8, height = 4.2, dpi = 300)

# ---- Part 2: differential abundance, compared against Perez-Losada et al. (2020) ----
run_da <- function(ps, rank, grp_var = "region", block_var = "student", fdr_q = 0.05) {
  ps_glom <- safe_tax_glom(ps, rank)
  ps_rel  <- transform_sample_counts(ps_glom, function(x) if (sum(x) > 0) x / sum(x) else x)
  ab <- as(otu_table(ps_rel), "matrix")
  if (!taxa_are_rows(ps_rel)) ab <- t(ab)
  meta_local <- as(sample_data(ps_rel), "data.frame")
  grp  <- factor(meta_local[[grp_var]])

  min_prev <- max(3, ceiling(0.10 * ncol(ab)))
  ab <- ab[rowSums(ab > 0) >= min_prev, , drop = FALSE]

  blk <- factor(meta_local[[block_var]])
  use_block <- identical(choose_alpha_test(grp, blk, block_var, grp_var), "friedman")

  pvals <- apply(ab, 1, function(v) {
    tryCatch({
      if (use_block) friedman.test(v, groups = grp, blocks = blk)$p.value
      else kruskal.test(v, grp)$p.value
    }, error = function(e) NA_real_)
  })
  group_means <- t(apply(ab, 1, function(v) tapply(v, grp, mean)))
  colnames(group_means) <- paste0("mean_", levels(grp))
  fdr <- p.adjust(pvals, method = "BH")

  data.frame(
    Taxon = as.character(tax_table(ps_glom)[rownames(ab), rank]),
    group_means, p_value = pvals, FDR = fdr,
    Significant = !is.na(fdr) & fdr < fdr_q,
    row.names = NULL, check.names = FALSE
  )
}

cat("\n\n=== Differential abundance: Phylum ===\n")
da_phylum <- run_da(ps, "Phylum")
print(da_phylum[order(da_phylum$FDR), c("Taxon", "p_value", "FDR", "Significant")], row.names = FALSE)

cat("\n=== Differential abundance: Genus, compared against Perez-Losada et al. (2020) biomarkers ===\n")
da_genus <- run_da(ps, "Genus")
jmbe_genera <- c("Escherichia/Shigella", "Lactobacillus", "Bacillus", "Streptococcus",
                  "Micrococcus", "Pseudomonas", "Lawsonella", "Acinetobacter",
                  "Enhydrobacter", "Staphylococcus")
hits <- da_genus[da_genus$Taxon %in% jmbe_genera, ]
print(hits[order(hits$FDR), ], row.names = FALSE)
cat("\nSignificant among the source study's 10 biomarker genera:",
    sum(hits$Significant, na.rm = TRUE), "of", nrow(hits), "\n")

saveRDS(list(da_phylum = da_phylum, da_genus = da_genus, hits = hits),
        file.path(out_dir, "da_results.rds"))

# ---- Figure 3: taxonomic profiling by phylum -------------------------------
ps_phylum_rel <- transform_sample_counts(safe_tax_glom(ps, "Phylum"),
                                          function(x) if (sum(x) > 0) x / sum(x) else x)
mat <- as(otu_table(ps_phylum_rel), "matrix")
rownames(mat) <- as.character(tax_table(ps_phylum_rel)[, "Phylum"])
mean_by_region <- sapply(levels(meta_df$region), function(r) {
  samps <- rownames(meta_df)[meta_df$region == r]
  rowMeans(mat[, samps, drop = FALSE])
})
top_phyla <- names(sort(rowMeans(mean_by_region), decreasing = TRUE))[1:6]
plot_mat <- mean_by_region[top_phyla, ]
plot_mat <- rbind(plot_mat, Other = colSums(mean_by_region) - colSums(plot_mat))

df <- as.data.frame(as.table(plot_mat))
colnames(df) <- c("Phylum", "Region", "RelAbund")
df$Phylum <- factor(df$Phylum, levels = c(top_phyla, "Other"))

p_tax <- ggplot(df, aes(x = Region, y = RelAbund, fill = Phylum)) +
  geom_col() + theme_bw(base_size = 13) +
  labs(x = "Body site", y = "Mean relative abundance", fill = "Phylum") +
  scale_fill_brewer(palette = "Set2")
ggsave(file.path(out_dir, "fig3_taxprofile.png"), p_tax, width = 6.2, height = 4.2, dpi = 300)

# ---- Core microbiome (default settings: 0.1% detection, 50% prevalence) ---
ps_genus_rel <- transform_sample_counts(safe_tax_glom(ps, "Genus"),
                                         function(x) if (sum(x) > 0) x / sum(x) else x)
rel <- as(otu_table(ps_genus_rel), "matrix")
if (!taxa_are_rows(ps_genus_rel)) rel <- t(rel)
prev <- rowMeans(rel > 0.001)
core_ids <- names(which(prev >= 0.50))
cat("\n=== Core microbiome (Genus, 0.1% detection, 50% prevalence) ===\n")
cat("Core genera found:", length(core_ids), "of", ntaxa(ps_genus_rel), "examined\n")
if (length(core_ids)) {
  nm <- as.character(tax_table(ps_genus_rel)[core_ids, "Genus"])
  for (i in order(prev[core_ids], decreasing = TRUE))
    cat(sprintf("  %-30s %3d%%\n", nm[i], round(100 * prev[core_ids][i])))
}

# ---- Figure 4: phylogenetic tree of the top 20 genera ----------------------
ps_genus <- safe_tax_glom(ps, "Genus")
top20 <- names(sort(taxa_sums(ps_genus), decreasing = TRUE))[1:20]
ps_top <- prune_taxa(top20, ps_genus)
tip_labels <- as.character(tax_table(ps_top)[, "Genus"])
tip_labels[is.na(tip_labels) | tip_labels == ""] <- taxa_names(ps_top)[is.na(tip_labels) | tip_labels == ""]
label_df <- data.frame(label = taxa_names(ps_top), Genus = tip_labels)

p_tree <- ggtree(phy_tree(ps_top), layout = "rectangular") %<+% label_df +
  geom_tiplab(aes(label = Genus), size = 3, offset = 0.01) +
  theme_tree2()
p_tree <- p_tree + xlim(0, max(p_tree$data$x, na.rm = TRUE) * 1.6)
ggsave(file.path(out_dir, "fig4_tree.png"), p_tree, width = 5.5, height = 6, dpi = 300)

cat("\nDone. Figures and .rds result objects written to:", out_dir, "\n")
