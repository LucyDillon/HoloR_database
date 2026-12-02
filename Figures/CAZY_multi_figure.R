 # read in packages
library(tidyverse)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(gridExtra)
library(grid)

CAZYME_FILE  <- "cazyme_proteins.tsv"
METADATA_RDS <- "metadata_clean.rds"
OUT_DIR      <- "figures/"
TOP_PHYLA    <- 25     
MIN_MAGS     <- 50    
TOP_GH       <- 30    
MIN_GH_PREV  <- 2     

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load ─────────────────────────────────────────────────────────
cat("Loading CAZyme data …\n")
dbcan <- read_tsv(CAZYME_FILE, show_col_types = FALSE) %>%
  rename(genome_id = sample) %>%
  mutate(cazyme_family = str_remove(family, "\\|.*$"),
         cazyme_family = str_remove(cazyme_family, "\\(.*$"),
         cazyme_family = str_remove(cazyme_family, "_\\d+$"),  # e.g. GH5_1 → GH5
         cazyme_class  = case_when(
           str_starts(cazyme_family, "GH")  ~ "GH",
           str_starts(cazyme_family, "GT")  ~ "GT",
           str_starts(cazyme_family, "PL")  ~ "PL",
           str_starts(cazyme_family, "CE")  ~ "CE",
           str_starts(cazyme_family, "AA")  ~ "AA",
           str_starts(cazyme_family, "CBM") ~ "CBM",
           TRUE                              ~ "Other"
         )) %>%
  select(-family)

meta <- readRDS(METADATA_RDS)

dbcan <- dbcan %>%
  left_join(meta %>% select(genome_id, host, body_site, phylum, domain),
            by = "genome_id")

cat("  Genomes with CAZyme data:", n_distinct(dbcan$genome_id), "\n")
cat("  CAZyme gene hits        :", nrow(dbcan), "\n")
cat("  Families found          :", n_distinct(dbcan$cazyme_family), "\n")
cat("  Class breakdown:\n")
count(dbcan, cazyme_class, sort = TRUE) %>% print()

# ── CAZyme class colour palette ───────────────────────────────────
class_colours <- c(
  "GH"    = "#2166AC",
  "GT"    = "#74ADD1",
  "PL"    = "#1A9641",
  "CE"    = "#A6D96A",
  "AA"    = "#F46D43",
  "CBM"   = "#9970AB",
  "Other" = "#BABABA"
)

# ── Helper: stacked bar of CAZyme class proportions ───────────────
# n= labels (number of MAGs) are placed above each bar.
make_class_bar <- function(df, group_var, xlab = NULL, title = NULL) {
  all_classes <- names(class_colours)
  
  # Count distinct MAGs per group for the n= labels
  n_labels <- df %>%
    filter(!is.na(.data[[group_var]])) %>%
    distinct(genome_id, .data[[group_var]]) %>%
    count(.data[[group_var]], name = "n_mags") %>%
    mutate(label = paste0("", scales::comma(n_mags)))
  
  per_genome <- df %>%
    filter(!is.na(.data[[group_var]])) %>%
    count(genome_id, .data[[group_var]], cazyme_class, name = "n") %>%
    complete(
      nesting(genome_id, !!sym(group_var)),
      cazyme_class = all_classes,
      fill = list(n = 0)
    ) %>%
    group_by(genome_id, .data[[group_var]]) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
  
  mean_prop <- per_genome %>%
    group_by(.data[[group_var]], cazyme_class) %>%
    summarise(mean_prop = mean(prop), .groups = "drop") %>%
    mutate(cazyme_class = factor(cazyme_class, levels = names(class_colours)))
  
  ggplot(mean_prop,
         aes(x = .data[[group_var]], y = mean_prop, fill = cazyme_class)) +
    geom_col(position = "stack", colour = "white", linewidth = 0.2) +
    # n= counts sit just above the top of each bar
    geom_text(data = n_labels,
              aes(x = .data[[group_var]], y = 1.01,
                  label = label),
              inherit.aes = FALSE,
              size = 4.5, vjust = 0) +
    scale_fill_manual(values = class_colours, name = "CAZyme class",
                      drop = FALSE) +
    scale_y_continuous(labels = scales::percent_format(),
                       expand = expansion(mult = c(0, 0.10))) +  # headroom for labels
    labs(x = xlab %||% group_var, y = "Mean proportion", title = title) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x        = element_text(angle = 35, hjust = 1, size = 9),
      panel.grid.major.x = element_blank(),
      legend.position    = "right",
      plot.title         = element_text(size = 11, face = "bold")
    )
}

# ── Fig 3A: by host ───────────────────────────────────────────────
cat("Building Fig 3A (host) …\n")
fig3A <- make_class_bar(dbcan, "host",
                        xlab  = "Host",
                        title = "A. CAZyme classes by host")

# ── Fig 3B: by body site ─────────────────────────────────────────
cat("Building Fig 3B (body site) …\n")
fig3B <- make_class_bar(dbcan, "body_site",
                        xlab  = "Body site",
                        title = "B. CAZyme classes by body site")

# ── Supplementary: GH family heatmap × phylum ────────────────────
cat("Building supplementary GH heatmap (phylum) …\n")

top_phyla <- meta %>%
  filter(!is.na(phylum)) %>%
  count(phylum, sort = TRUE) %>%
  filter(n >= MIN_MAGS) %>%
  slice_head(n = TOP_PHYLA) %>%
  pull(phylum)

mags_per_phylum <- meta %>%
  filter(phylum %in% top_phyla) %>%
  count(phylum, name = "n_mags")

gh_prev <- dbcan %>%
  filter(cazyme_class == "GH", phylum %in% top_phyla) %>%
  distinct(genome_id, phylum, cazyme_family) %>%
  count(phylum, cazyme_family, name = "n_with") %>%
  left_join(mags_per_phylum, by = "phylum") %>%
  mutate(pct = 100 * n_with / n_mags)

top_gh_fams <- gh_prev %>%
  group_by(cazyme_family) %>%
  summarise(var_pct = var(pct), max_pct = max(pct), .groups = "drop") %>%
  filter(max_pct >= MIN_GH_PREV) %>%
  slice_max(var_pct, n = TOP_GH) %>%
  pull(cazyme_family)

hm_mat <- gh_prev %>%
  filter(cazyme_family %in% top_gh_fams) %>%
  pivot_wider(id_cols = phylum, names_from = cazyme_family,
              values_from = pct, values_fill = 0) %>%
  column_to_rownames("phylum") %>%
  as.matrix()

gh_nums <- as.numeric(str_remove(colnames(hm_mat), "^GH"))
hm_mat  <- hm_mat[, order(gh_nums)]

figS_ph <- pheatmap(
  hm_mat,
  color             = colorRampPalette(c("white", "#c6dbef", "#2166AC"))(100),
  clustering_method = "ward.D2",
  cluster_cols      = FALSE,
  fontsize_row      = 7,
  fontsize_col      = 9,
  border_color      = NA,
  main              = "GH family prevalence (% MAGs) × phylum",
  silent            = TRUE
)
figS_grob <- figS_ph$gtable

# ── Fig 3D: fibre-degrading GH families × body site (heatmap) ────
# "tissue" excluded from body_site
cat("Building Fig 3D (GH heatmap × body site) …\n")

rumen_ghs <- c(
  "GH1", "GH2", "GH3", "GH5", "GH8", "GH9",
  "GH10", "GH11", "GH12", "GH16", "GH26", "GH43",
  "GH48", "GH51", "GH74", "GH78", "GH94", "GH95"
)
rumen_ghs <- intersect(rumen_ghs, unique(dbcan$cazyme_family))

mags_per_site <- meta %>%
  filter(!is.na(body_site), body_site != "tissue") %>%
  count(body_site, name = "n_mags")

gh_site <- dbcan %>%
  filter(cazyme_class  == "GH",
         cazyme_family %in% rumen_ghs,
         !is.na(body_site),
         body_site     != "Tissue") %>%        # ← "tissue" removed
  distinct(genome_id, body_site, cazyme_family) %>%
  count(body_site, cazyme_family, name = "n_with") %>%
  left_join(mags_per_site, by = "body_site") %>%
  mutate(pct = 100 * n_with / n_mags)

# Build matrix: rows = body sites, cols = GH families (numerical order)
gh_site_mat <- gh_site %>%
  pivot_wider(id_cols = body_site, names_from = cazyme_family,
              values_from = pct, values_fill = 0) %>%
  column_to_rownames("body_site") %>%
  as.matrix()

gh_nums_site  <- as.numeric(str_remove(colnames(gh_site_mat), "^GH"))
gh_site_mat   <- gh_site_mat[, order(gh_nums_site)]

fig3D_ph <- pheatmap(
  gh_site_mat,
  color             = colorRampPalette(c("white", "#c6dbef", "#2166AC"))(100),
  clustering_method = "ward.D2",
  cluster_cols      = FALSE,
  fontsize_row      = 9,
  fontsize_col      = 9,
  border_color      = NA,
  main              = "C. Fibre-degrading GH families by body site (% MAGs)",
  silent            = TRUE
)
fig3D_grob <- fig3D_ph$gtable

# ── Save main 3-panel figure (A | B, D) ──────────────────────────
PANEL_WIDTH  <- 18
PANEL_HEIGHT <- 20
PANEL_DPI    <- 300

layout_mat <- rbind(c(1, 2),
                    c(3, 3))

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig3_cazyme_combined.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT)
  } else {
    png(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT,
        units = "in", res = PANEL_DPI)
  }
  
  grid.arrange(
    fig3A,       # A — stacked bar by host
    fig3B,       # B — stacked bar by body site
    fig3D_grob,  # D — GH heatmap × body site
    layout_matrix = layout_mat,
    heights = c(1, 1.6)
  )
  
  dev.off()
  cat("Saved:", out_file, "\n")
}

# ── Save supplementary GH × phylum heatmap ───────────────────────
SUPP_WIDTH  <- 14
SUPP_HEIGHT <- 10

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig_S_gh_heatmap.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = SUPP_WIDTH, height = SUPP_HEIGHT)
  } else {
    png(out_file, width = SUPP_WIDTH, height = SUPP_HEIGHT,
        units = "in", res = PANEL_DPI)
  }
  
  grid.draw(figS_grob)
  dev.off()
  cat("Saved:", out_file, "\n")
}

cat("Done. All figures written to:", OUT_DIR, "\n")

####### stats bit #####
# Build contingency table: body_site × cazyme_class (raw counts)
count_table <- dbcan %>%
  filter(!is.na(body_site), !body_site %in% c("tissue", "Tissue"),
         !is.na(cazyme_class)) %>%
  count(body_site, cazyme_class) %>%
  pivot_wider(names_from = cazyme_class, values_from = n, values_fill = 0) %>%
  column_to_rownames("body_site") %>%
  replace(is.na(.), 0)   # catch any remaining NAs

# Single pairwise comparison, e.g. milk vs rumen
pair <- count_table[c("Milk", "Rumen"), ]
chisq.test(pair)

# All pairwise comparisons with FDR correction
sites      <- rownames(count_table)
site_pairs <- combn(sites, 2, simplify = FALSE)

results <- map_dfr(site_pairs, function(pair) {
  test <- chisq.test(count_table[pair, ])
  tibble(site1 = pair[1], site2 = pair[2],
         chi_sq = test$statistic, p_value = test$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"),
         sig   = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01  ~ "**",
                           p_adj < 0.05  ~ "*",
                           TRUE          ~ "ns")) %>%
  arrange(p_adj)

print(results, n = Inf)
