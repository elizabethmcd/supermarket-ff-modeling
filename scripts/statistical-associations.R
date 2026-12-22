library(vegan)
library(tidyverse)
library(patchwork)
library(ggiraph)
library(htmlwidgets)

###############################
# Test associations of microbes/metabolites with metadata and IFN bioactivity
###############################

# general function for plotting PCoA
plot_pcoa <- function(d, meta, title) {
  p   <- wcmdscale(d, k = 2, eig = TRUE)
  eig <- p$eig[p$eig > 0]
  pct <- round(100 * eig / sum(eig), 1)
  df  <- as.data.frame(p$points) %>%
    setNames(c("PCoA1", "PCoA2")) %>%
    rownames_to_column("sample_code") %>%
    left_join(meta, by = "sample_code")
  plt <- ggplot(df, aes(PCoA1, PCoA2,
                        colour = super_category,
                        shape  = super_category)) +
    geom_point(size = 3, alpha = 0.9) +
    stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.4,
                 alpha = 0.6, show.legend = FALSE) +
    scale_colour_manual(values = pal_named) +
    scale_shape_manual(values = shapes_named) +
    labs(x = paste0("PCoA1 (", pct[1], "%)"),
         y = paste0("PCoA2 (", pct[2], "%)"),
         colour = "Substrate category", shape = "Substrate category",
         title = title) +
    theme_bw() +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 4)))
  list(plot = plt, pcoa = p)
}

# read in metadata and select columns for different metadata categories
sample_metadata <- read_tsv("metadata/cleaned-combined-metadata-sheet.tsv") %>% 
  select(sample_code, sample, substrate_category, super_category, food_ontology_high)

# sample substrate category for uniform palettes 
cats   <- sort(unique(sample_metadata$super_category))
pal14 <- c("#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4",
           "#42D4F4", "#F032E6", "#BFEF45", "#469990", "#9A6324",
           "#800000", "#808000", "#000075", "#FFD700")

shapes14 <- rep(c(16, 17, 15, 18, 8, 4, 3), length.out = 14)

pal_named    <- setNames(pal14[seq_along(cats)], cats)
shapes_named <- setNames(shapes14[seq_along(cats)], cats)

###############################
# PCoA of metagenomics relative abundance colored by substrate category
###############################

# read in sylph profiles and metadata
sylph_profiles <- read_tsv("results/metagenomics/2026-01-30-seqcoast-supermarket-sweep-profiles.tsv") %>% 
  dplyr::rename(relative_abundance = Sequence_abundance) %>% 
  select(sample_code, species, relative_abundance)

# pivot sylph relative abundance wide to long with species as columns
abund <- sylph_profiles %>% 
  distinct(sample_code, species, .keep_all = TRUE) %>% 
  pivot_wider(names_from = species,
              values_from = relative_abundance,
              values_fill = 0) %>% 
  column_to_rownames("sample_code") %>% 
  as.matrix()

# match metadata in order of the matrix rownames
meta <- sample_metadata %>% 
  filter(sample_code %in% rownames(abund))
abund <- abund[meta$sample_code, , drop=FALSE]

# Bray-Curtis distance for PCoA
bc <- vegdist(abund / 100, method = "bray")
pcoa <- wcmdscale(bc, k=2, eig=TRUE)
eig <- pcoa$eig[pcoa$eig > 0]
pct <- round(100 * eig / sum(eig), 1)

scores_df <- as.data.frame(pcoa$points) %>% 
  setNames(c("PCoA1", "PCoA2")) %>% 
  rownames_to_column("sample_code") %>% 
  left_join(meta, by="sample_code")

# plot with substrate category coloring the points
ggplot(scores_df, aes(PCoA1, PCoA2,
                      colour = super_category,
                      shape  = super_category)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.4,
               alpha = 0.6, show.legend = FALSE) +
  scale_colour_manual(values = pal14) +
  scale_shape_manual(values = shapes14) +
  labs(x = paste0("PCoA1 (", pct[1], "%)"),
       y = paste0("PCoA2 (", pct[2], "%)"),
       colour = "Substrate category",
       shape  = "Substrate category",   # same title merges the two legends
       title = "Bray–Curtis PCoA of sylph profiles") +
  theme_bw() +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 4)))

adonis2(bc ~ super_category, data = meta, permutations = 999)
anova(betadisper(bc, meta$super_category))

# binary Jaccard sitance
jac_mg <- vegdist(abund > 0, method = "jaccard")

# plots with different distance metrics on same plot with shared legend
mg_bc  <- plot_pcoa(bc,     meta, "Metagenomics – Bray–Curtis")
mg_jac <- plot_pcoa(jac_mg, meta, "Metagenomics – Jaccard (presence/absence)")

combined_mg_plot <- mg_bc$plot / mg_jac$plot + plot_layout(guides = "collect")
combined_mg_plot

ggsave("figures/metagenomics-pcoa-comp-distances.png", combined_mg_plot, width=10, height=12, units=c("in"))

###############################
# PCoA of metabolomics data using Euclidean distance calculations, filter out rarely detected metabolites
###############################
hilic_tidy <- read_tsv("raw_data/metabolomics/tidy_dfs/hilic_metabolomics_tidy.tsv") %>% 
  filter(!str_detect(sample_id, "^QC")) %>% 
  dplyr::rename(sample_code = sample_id) %>% 
  mutate(feature_id = paste(metabolite_name, Adduct, Polarity, sep="_"))

# pivot long to wide for matrix
hilic_wide <- hilic_tidy %>% 
  select(sample_code, feature_id, metabolite_intensity) %>% 
  pivot_wider(names_from = feature_id,
              values_from = metabolite_intensity) %>% 
  column_to_rownames("sample_code") %>% 
  as.matrix()
hilic_wide[is.na(hilic_wide)] <- 0

metab_met <- sample_metadata %>%
  filter(sample_code %in% rownames(hilic_wide),
         !is.na(super_category))
metab_met <- metab_met[match(intersect(rownames(hilic_wide), metab_met$sample_code),
                             metab_met$sample_code), ]
keep <- metab_met$sample_code

# filter to only include feature ID (metabolites) that are present in at least 10% of samples
hilic_wide <- hilic_wide[, colSums(hilic_wide > 0) >=.10 * nrow(hilic_wide)]

# normalize to total signal per sample
normalized <- hilic_wide / rowSums(hilic_wide) * median(rowSums(hilic_wide))

imp <- apply(normalized, 2, function(x) {
  x[x == 0] <- min(x[x > 0]) / 2
  x
})

# log10 transform plus pareto scaling
X <- log10(imp)
X <- sweep(scale(X, center = TRUE, scale = FALSE), 2,
           sqrt(apply(X, 2, sd)), "/")

# euclidean distance and PCoA
d_euc <- dist(X, method = "euclidean")
pcoa  <- wcmdscale(d_euc, k = 2, eig = TRUE)

eig <- pcoa$eig[pcoa$eig > 0]
pct <- round(100 * eig / sum(eig), 1)

scores_df <- as.data.frame(pcoa$points) %>%
  setNames(c("PCoA1", "PCoA2")) %>%
  rownames_to_column("sample_code") %>%
  left_join(sample_metadata, by = "sample_code")

d_euc_k <- as.dist(as.matrix(d_euc)[keep, keep])


# binary jaccard on detected features, using the raw matrix
jac_met <- vegdist(hilic_wide[keep, ] > 0, method = "jaccard")

# plot PCoA of HILIC metabolites with same palette as BC PCoA metagenomics plot
pal14 <- c("#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4",
           "#42D4F4", "#F032E6", "#BFEF45", "#469990", "#9A6324",
           "#800000", "#808000", "#000075", "#FFD700")

shapes14 <- rep(c(16, 17, 15, 18, 8, 4, 3), length.out = 14)

ggplot(scores_df, aes(PCoA1, PCoA2, colour = super_category, shape = super_category)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.4,
               alpha = 0.6, show.legend = FALSE) +
  scale_colour_manual(values = pal14) +
  scale_shape_manual(values = shapes14) +
  labs(x = paste0("PCoA1 (", pct[1], "%)"),
       y = paste0("PCoA2 (", pct[2], "%)"),
       colour = "Substrate category", shape = "Substrate category",
       title = "HILIC metabolome – Euclidean (log10, Pareto-scaled)") +
  theme_bw() +
  guides(colour = guide_legend(override.aes = list(size = 4)))

# plot euclidean vs jaccard PCoA
metab_euc <- plot_pcoa(d_euc_k, metab_met, "Metabolomics – Euclidean (log10, Pareto)")
metab_jac <- plot_pcoa(jac_met, metab_met, "Metabolomics – Jaccard (presence/absence)")

combined_metabolomics_pcoa_plots <- metab_euc$plot / metab_jac$plot + plot_layout(guides = "collect")

combined_metabolomics_pcoa_plots

ggsave("figures/metabolomics-pcoa-comp-distances.png", combined_metabolomics_pcoa_plots, width=10, height=12, units=c("in"))

adonis2(jac_met ~ substrate_category, data = metab_met, permutations = 999)
adonis2(jac_mg ~ substrate_category, data = meta, permutations = 999)
anova(betadisper(jac_met, metab_met$substrate_category))

# make an interactive plot of the metabolomics PCoA plots to hover over and see the sample name and super category for individual points
scores_df$tooltip_text <- paste0(
  "Sample: ", scores_df$sample,
  "\nCategory: ", scores_df$super_category
)

p <- ggplot(scores_df, aes(PCoA1, PCoA2, colour = super_category, shape = super_category)) +
  geom_point_interactive(
    aes(tooltip = tooltip_text, data_id = sample),
    size = 3,
    alpha = 0.9
  ) +
  stat_ellipse(
    level = 0.95,
    linetype = 2,
    linewidth = 0.4,
    alpha = 0.6,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = pal14) +
  scale_shape_manual(values = shapes14) +
  labs(
    x = paste0("PCoA1 (", pct[1], "%)"),
    y = paste0("PCoA2 (", pct[2], "%)"),
    colour = "Substrate category",
    shape = "Substrate category",
    title = "HILIC metabolome – Euclidean (log10, Pareto-scaled)"
  ) +
  theme_bw() +
  guides(colour = guide_legend(override.aes = list(size = 4)))

girafe(ggobj = p)

# save as widget
g <- girafe(
  ggobj = p,
  width_svg = 8,
  height_svg = 6
)

# selfcontained = TRUE bundles JS/CSS into one shareable .html file
saveWidget(
  widget = g,
  file = "results/metabolomics/hil_pcoa_interactive.html",
  selfcontained = TRUE
)

###############################
# Statistical associations with IFN bioactivity
# Global structure associations
###############################
# read in filtered bioactivity table, calculate median IFN
filtered_ifn_bioactivity <- read_tsv("results/bioactivity/filtered-ifn-bioactivity-df.tsv")
median_ifn_bioactivity <- filtered_ifn_bioactivity %>% 
  group_by(sample_code) %>% 
  mutate(median_bioactivity = median(normalized_IFN)) %>% 
  select(sample_code, median_bioactivity) %>% 
  distinct()

# merge with metadata
median_ifn_metadata <- left_join(median_ifn_bioactivity, sample_metadata)

# function for aligning distance matrices with metadata and non-NA IFN samples
subset_for_ifn <- function(d_obj, meta_df, col = "median_bioactivity") {
  d_mat <- as.matrix(d_obj)
  avail <- rownames(d_mat)
  
  m <- meta_df %>%
    filter(!is.na(.data[[col]]), sample_code %in% avail) %>%
    distinct(sample_code, .keep_all = TRUE)
  
  # Optional: inspect which IFN samples were dropped from this omics matrix
  dropped <- setdiff(
    meta_df$sample_code[!is.na(meta_df[[col]])],
    m$sample_code
  )
  if (length(dropped) > 0) {
    message("Excluded from distance matrix (no profile): ", paste(dropped, collapse = ", "))
  }
  
  d_sub <- as.dist(d_mat[m$sample_code, m$sample_code, drop = FALSE])
  list(d = d_sub, meta = m)
}

mg_ifn  <- subset_for_ifn(bc, median_ifn_metadata, "median_bioactivity")
met_ifn <- subset_for_ifn(d_euc_k, median_ifn_metadata, "median_bioactivity")

# community-level tests controlling for substrate category
# Continuous IFN (unadjusted)
adonis2(mg_ifn$d  ~ median_bioactivity, data = mg_ifn$meta, permutations = 999)
adonis2(met_ifn$d ~ median_bioactivity, data = met_ifn$meta, permutations = 999)

# Adjusted for super_category (tests whether IFN explains variance *after* food type)
adonis2(mg_ifn$d ~ super_category + median_bioactivity,
        data = mg_ifn$meta, permutations = 999, by = "margin")

adonis2(met_ifn$d ~ super_category + median_bioactivity,
        data = met_ifn$meta, permutations = 999, by = "margin")

###############################
# Statistical associations with IFN bioactivity
# Individual features - individual species/metabolites and corrected for substrate category
###############################
correlate_features <- function(feat_mat, meta_df, col = "median_bioactivity") {
  avail <- rownames(feat_mat)
  if (is.null(avail)) stop("feat_mat must have sample_code rownames.")
  
  m <- meta_df %>%
    filter(!is.na(.data[[col]]), !is.na(sample_code), sample_code %in% avail) %>%
    distinct(sample_code, .keep_all = TRUE)
  
  dropped <- setdiff(
    meta_df$sample_code[!is.na(meta_df[[col]])],
    m$sample_code
  )
  if (length(dropped) > 0) {
    message("Excluded from feature correlation (no matrix row): ", paste(dropped, collapse = ", "))
  }
  
  mat <- feat_mat[m$sample_code, , drop = FALSE]
  y <- m[[col]]
  
  res <- apply(mat, 2, function(x) {
    ok <- complete.cases(x, y)
    if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
      return(c(n = sum(ok), rho = NA_real_, p = NA_real_))
    }
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    c(n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
  })
  
  as.data.frame(t(res)) %>%
    rownames_to_column("feature") %>%
    filter(!is.na(p)) %>%
    mutate(q = p.adjust(p, method = "BH")) %>%
    arrange(q, desc(abs(rho)))
}

# Run on metagenomics species (filtered to >=10% prevalence)
abund_filt <- abund[, colSums(abund > 0) >= 0.10 * nrow(abund), drop = FALSE]
mg_cors <- correlate_features(abund_filt, median_ifn_metadata, "median_bioactivity")

# Run on normalized/log-transformed metabolomics matrix (X)
met_cors <- correlate_features(X, median_ifn_metadata, "median_bioactivity")

head(mg_cors, 15)
head(met_cors, 50)

# function to control for substrate category with individual correlations
correlate_features_adj <- function(feat_mat, meta_df,
                                   col = "median_bioactivity",
                                   covar = "super_category") {
  avail <- rownames(feat_mat)
  m <- meta_df %>%
    filter(!is.na(.data[[col]]), !is.na(.data[[covar]]),
           !is.na(sample_code), sample_code %in% avail) %>%
    distinct(sample_code, .keep_all = TRUE)
  
  mat <- feat_mat[m$sample_code, , drop = FALSE]
  y <- m[[col]]
  cov_vec <- factor(m[[covar]])
  
  rows <- lapply(colnames(mat), function(fname) {
    x <- mat[, fname]
    df_tmp <- tibble(y = y, x = x, cov = cov_vec) %>% filter(complete.cases(.))
    if (nrow(df_tmp) < 5 || sd(df_tmp$x) == 0 || nlevels(droplevels(df_tmp$cov)) < 1) {
      return(NULL)
    }
    fit <- lm(y ~ x + cov, data = df_tmp)
    sm <- summary(fit)$coefficients
    if (!"x" %in% rownames(sm)) return(NULL)
    tibble(
      feature  = fname,
      n_adj    = nrow(df_tmp),
      est_adj  = sm["x", "Estimate"],
      t_adj    = sm["x", "t value"],
      p_adj    = sm["x", "Pr(>|t|)"]
    )
  })
  
  bind_rows(rows) %>%
    mutate(q_adj = p.adjust(p_adj, method = "BH")) %>%
    arrange(q_adj, desc(abs(est_adj)))
}

# Restrict to the top 50 metabolomics features from your Spearman table
met_features <- met_cors %>%
  pull(feature)

# Run adjusted models on all features (BH FDR is now computed across all of them)
met_adj <- correlate_features_adj(
  feat_mat = X[, intersect(met_features, colnames(X)), drop = FALSE],
  meta_df  = median_ifn_metadata,
  col      = "median_bioactivity",
  covar    = "super_category"
)

# Join unadjusted Spearman and adjusted LM results across all features
met_comp <- met_cors %>%
  filter(feature %in% met_features) %>%
  left_join(met_adj, by = "feature") %>%
  mutate(
    sig_adj = case_when(
      !is.na(q_adj) & q_adj < 0.05 ~ "FDR < 0.05 (adj)",
      !is.na(p_adj) & p_adj < 0.05 ~ "Nominal p < 0.05 (adj)",
      TRUE ~ "Not significant (adj)"
    ),
    feature_short = str_remove(feature, "_\\[M[+-].*$")
  )

# Inspect candidates that survive controlling for super_category
metabolite_candidates <- met_comp %>%
  filter(p_adj < 0.05) %>%
  arrange(q_adj, p_adj) %>%
  select(feature_short, rho, q_spearman = q, est_adj, p_adj, q_adj)

write_tsv(metabolite_candidates, "results/metabolomics/metabolite_spearman_correlation_substrate_correction_signf_candidates.tsv")

# check super category sizes 
meta_ifn_X <- median_ifn_metadata %>%
  distinct(sample_code, .keep_all = TRUE) %>%
  filter(sample_code %in% rownames(X), !is.na(median_bioactivity), !is.na(super_category))

meta_ifn_X %>% 
  group_by(super_category) %>% 
  count()

tsv_plot_df <- metabolite_candidates %>% 
  mutate(
    neg_log10_p = -log10(p_adj),
    dir_adj = if_else(est_adj >= 0, "Positive (adj)", "Negative (adj)"),
    label = if_else(p_adj < 0.0015 | q_adj < 0.25, feature_short, NA_character_)
  )

ggplot(tsv_plot_df, aes(x = est_adj, y = neg_log10_p, colour = dir_adj)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.8, size = 2.2) +
  ggrepel::geom_text_repel(aes(label = label), size = 3, max.overlaps = 15, show.legend = FALSE) +
  scale_colour_manual(values = c("Positive (adj)" = "#D95F02", "Negative (adj)" = "#1B9E77")) +
  labs(
    x = "Adjusted LM slope (controlling for super_category)",
    y = expression(-log[10](p[adj])),
    colour = NULL,
    title = "No HILIC features pass full-metabolome FDR after substrate adjustment"
  ) +
  theme_bw()
