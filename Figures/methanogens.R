# =============================================================================
# 04_methanogen_figures.R
# Methanogen subsection — archaeal MAGs, orders, pathway types
#
# Produces:
#   fig4A  Horizontal bar — methanogen MAG count by order (coloured by pathway)
#   fig4B  Tile heatmap   — methanogen orders × host (MAG count, sqrt scale)
#   fig4C  Heatmap        — methanogenesis KO prevalence × order
#   fig4D  Horizontal bar — top novel genera absent from Hungate1000
#   fig4   Combined single PNG + PDF
#
# Requires:
#   metadata_clean.rds   (from 00_prepare_metadata.R)
#   kegg_extracted.tsv   (genome_id | kegg_ko | kegg_pathway | kegg_module)
#
# References:
#   Thauer et al. (2008) Nat Rev Microbiol — methanogenesis biochemistry
#   Stewart et al. (2019) Nat Biotechnol   — Hungate1000 catalogue
# =============================================================================

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(gridExtra)
library(grid)

# ------------------------------------------------------------------
# EDIT: set paths
# ------------------------------------------------------------------
METADATA_RDS <- "metadata_clean.rds"
KEGG_FILE    <- "kegg_extracted.tsv"
OUT_DIR      <- "figures/"
# ------------------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Shared theme ──────────────────────────────────────────────────
pub_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title       = element_text(size = 12, face = "bold"),
    axis.line        = element_line(colour = "grey40"),
    axis.ticks       = element_line(colour = "grey40"),
    legend.key.size  = unit(0.5, "lines"),
    legend.text      = element_text(size = 9),
    legend.title     = element_text(size = 9, face = "bold")
  )

pathway_colours <- c(
  "Hydrogenotrophic"                    = "#2166AC",
  "Methylotrophic (H2-dependent)"       = "#1A9641",
  "Mixed (acetoclastic/methylotrophic)" = "#D6604D",
  "Unknown/Other"                       = "#969696"
)

# ── Load metadata ─────────────────────────────────────────────────
meta <- readRDS(METADATA_RDS)

# ── Identify archaeal and methanogen MAGs ─────────────────────────
archaea <- meta %>% filter(domain == "Archaea")
cat("Total archaeal MAGs:", nrow(archaea), "\n")

methanogens <- archaea %>%
  filter(str_detect(order, regex("methano", ignore_case = TRUE)) |
           str_detect(class, regex("methano", ignore_case = TRUE)))

cat("Methanogen MAGs:", nrow(methanogens), "\n")
cat("Orders:\n")
count(methanogens, order, sort = TRUE) %>% print(n = 20)

# ── Assign pathway type per order ────────────────────────────────
# Adjust this table to match GTDB-Tk order names in your data.
order_pathway <- tribble(
  ~order,                        ~pathway_type,
  "Methanobacteriales",          "Hydrogenotrophic",
  "Methanococcales",             "Hydrogenotrophic",
  "Methanomicrobiales",          "Hydrogenotrophic",
  "Methanocellales",             "Hydrogenotrophic",
  "Methanofastidiosales",        "Hydrogenotrophic",
  "Methanosarcinales",           "Mixed (acetoclastic/methylotrophic)",
  "Methanomassiliicoccales",     "Methylotrophic (H2-dependent)"
)

methanogens <- methanogens %>%
  left_join(order_pathway, by = "order") %>%
  mutate(pathway_type = replace_na(pathway_type, "Unknown/Other"))

# ── KEGG KOs for methanogenesis ───────────────────────────────────
methan_kos <- tribble(
  ~kegg_ko, ~gene,     ~pathway,
  "K00399", "mcrA",    "Universal",
  "K00401", "mcrB",    "Universal",
  "K00402", "mcrG",    "Universal",
  "K00200", "fwdA",    "Hydrogenotrophic",
  "K00672", "ftr",     "Hydrogenotrophic",
  "K14080", "mch",     "Hydrogenotrophic",
  "K00319", "mer",     "Hydrogenotrophic",
  "K00320", "mtd",     "Hydrogenotrophic",
  "K00318", "mtrA",    "Hydrogenotrophic",
  "K16178", "mtaA",    "Methylotrophic",
  "K16176", "mtaB",    "Methylotrophic",
  "K16177", "mtaC",    "Methylotrophic",
  "K14083", "mtmB",    "Methylotrophic",
  "K14084", "mtmC",    "Methylotrophic",
  "K00193", "cdhA",    "Acetoclastic",
  "K00194", "cdhB",    "Acetoclastic",
  "K14945", "acsB",    "Acetoclastic",
  "K01895", "acs",     "Acetoclastic"
)

# ── Fig 4A: MAG count by order ────────────────────────────────────
cat("Building Fig 4A …\n")

order_counts <- methanogens %>%
  count(order, pathway_type) %>%
  mutate(order = fct_reorder(order, n))

fig4A <- ggplot(order_counts,
                aes(x = order, y = n, fill = pathway_type)) +
  geom_col(width = 0.7, colour = NA) +
  geom_text(aes(label = scales::comma(n)),
            hjust = -0.15, size = 3.2, colour = "grey30") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = pathway_colours, name = "Pathway type") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                     labels = scales::comma) +
  labs(x = NULL, y = "Number of MAGs",
       title = "A  Methanogen MAGs by order") +
  pub_theme +
  theme(legend.position = "bottom",
        legend.direction = "vertical")

# ── Fig 4B: Order × host tile (MAG count, sqrt colour scale) ─────
cat("Building Fig 4B …\n")

order_host <- methanogens %>%
  filter(!is.na(host)) %>%
  count(order, host, name = "n")

# Reorder orders by total count (matches panel A)
order_lvls <- levels(order_counts$order)
order_host <- order_host %>%
  mutate(order = factor(order, levels = order_lvls))

fig4B <- ggplot(order_host,
                aes(x = host, y = order, fill = n)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_distiller(
    palette   = "Blues",
    direction = 1,
    name      = "MAGs",
    trans     = "sqrt",
    breaks    = c(1, 25, 100, 400, 900),
    labels    = scales::comma
  ) +
  labs(x = "Host", y = NULL,
       title = "B  Methanogen distribution by host") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.line   = element_blank(),
        axis.ticks  = element_blank(),
        panel.border = element_rect(colour = "grey80", fill = NA))

# ── Fig 4C: KO prevalence × order heatmap ────────────────────────
cat("Building Fig 4C …\n")

kegg_all  <- read_tsv(KEGG_FILE, show_col_types = FALSE)
kegg_meth <- kegg_all %>%
  filter(genome_id %in% methanogens$genome_id,
         kegg_ko    %in% methan_kos$kegg_ko) %>%
  left_join(methanogens %>% select(genome_id, order, pathway_type),
            by = "genome_id") %>%
  left_join(methan_kos, by = "kegg_ko")

mags_per_order <- methanogens %>%
  count(order, name = "n_mags")

ko_order_prev <- kegg_meth %>%
  distinct(genome_id, order, kegg_ko, gene) %>%
  count(order, kegg_ko, gene, name = "n_with") %>%
  left_join(mags_per_order, by = "order") %>%
  mutate(pct = 100 * n_with / n_mags)

hm_ko <- ko_order_prev %>%
  mutate(ko_label = paste0(gene, " (", kegg_ko, ")")) %>%
  pivot_wider(id_cols = ko_label, names_from = order,
              values_from = pct, values_fill = 0) %>%
  column_to_rownames("ko_label") %>%
  as.matrix()

# Row annotation: pathway type for each KO
row_ann <- methan_kos %>%
  mutate(ko_label = paste0(gene, " (", kegg_ko, ")")) %>%
  filter(ko_label %in% rownames(hm_ko)) %>%
  select(ko_label, pathway) %>%
  distinct() %>%
  column_to_rownames("ko_label")

ann_colours <- list(
  pathway = c(
    "Universal"       = "#737373",
    "Hydrogenotrophic"= "#2166AC",
    "Methylotrophic"  = "#1A9641",
    "Acetoclastic"    = "#D6604D"
  )
)

fig4C_ph <- pheatmap(
  hm_ko,
  color             = colorRampPalette(c("white", "#c6dbef", "#2166AC"))(100),
  clustering_method = "ward.D2",
  cluster_cols      = TRUE,
  annotation_row    = row_ann,
  annotation_colors = ann_colours,
  fontsize          = 10,
  fontsize_row      = 9,
  fontsize_col      = 10,
  border_color      = NA,
  main              = "C  Methanogenesis KO prevalence (% MAGs) × order",
  silent            = TRUE
)
fig4C_grob <- fig4C_ph$gtable

# ── Fig 4D: Novel genera absent from Hungate1000 ─────────────────
cat("Building Fig 4D …\n")
# Stewart et al. (2019) Nat Biotechnol — verify genus names against
# Supplementary Table 1 of that paper; GTDB renames some (e.g. Methanosaeta
# → Methanothrix).

hungate_methanogen_genera <- c(
  "Methanobrevibacter", "Methanobacterium", "Methanosphaera",
  "Methanococcus", "Methanomicrobium", "Methanoculleus",
  "Methanoplanus", "Methanosarcina", "Methanosaeta", "Methanothrix"
)

methanogens_genus <- methanogens %>%
  mutate(in_hungate = genus %in% hungate_methanogen_genera)

# Print summary for methods text
cat("\n=== Hungate coverage ===\n")
methanogens_genus %>%
  count(in_hungate) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  print()

# Top novel genera (absent from Hungate), by MAG count
top_novel <- methanogens_genus %>%
  filter(!in_hungate, !is.na(genus), genus != "") %>%
  count(genus, order, pathway_type, sort = TRUE) %>%
  slice_head(n = 15) %>%
  mutate(genus = fct_reorder(genus, n))

fig4D <- ggplot(top_novel,
                aes(x = genus, y = n, fill = pathway_type)) +
  geom_col(width = 0.7, colour = NA) +
  geom_text(aes(label = scales::comma(n)),
            hjust = -0.15, size = 3.2, colour = "grey30") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = pathway_colours, name = "Pathway type",
                    guide = "none") +   # legend shown in panel A
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                     labels = scales::comma) +
  labs(x = NULL, y = "Number of MAGs",
       title = "D  Novel methanogen genera\n(absent from Hungate1000)") +
  pub_theme

# ── Summary statistics for paper ─────────────────────────────────
cat("\n=== Summary statistics for methods / results ===\n")
cat("Total archaeal MAGs        :", nrow(archaea), "\n")
cat("Methanogen MAGs            :", nrow(methanogens), "\n")
cat("Methanogen orders          :", n_distinct(methanogens$order), "\n")
cat("Methanogen genera          :", n_distinct(methanogens$genus), "\n")
cat("\nMAGs by pathway type:\n")
count(methanogens, pathway_type, sort = TRUE) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% print()

# ── Save combined 4-panel figure ─────────────────────────────────
# Layout: A (order counts) | B (host tile) — top row (equal width)
#         C (KO heatmap)                   — middle row (full width, tall)
#         D (novel genera)                 — bottom row (full width)
PANEL_WIDTH  <- 18
PANEL_HEIGHT <- 26
PANEL_DPI    <- 300

layout_mat <- rbind(c(1, 2),
                    c(3, 3),
                    c(4, 4))

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig4_methanogen_combined.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT)
  } else {
    png(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT,
        units = "in", res = PANEL_DPI)
  }
  
  grid.arrange(
    fig4A,
    fig4D,
    layout_matrix = layout_mat,
    heights = c(6, 1.1)
  )
  
  dev.off()
  cat("Saved:", out_file, "\n")
}

cat("Done.\n")










# =============================================================================
# 04_methanogen_figures.R
# Methanogen subsection — archaeal MAGs, orders, pathway types
#
# Produces:
#   fig4A  Horizontal bar — methanogen MAG count by order (coloured by
#                           pathway; log₁₀ x-axis)
#   fig4D  Horizontal stacked bar — top genera by total MAG count, split by
#                                   Hungate1000 presence vs novel
#   fig4   Combined PNG + PDF (A over D, equal height panels)
#
# Requires:
#   metadata_clean.rds   (from 00_prepare_metadata.R)
#
# References:
#   Thauer et al. (2008) Nat Rev Microbiol — methanogenesis biochemistry
#   Stewart et al. (2019) Nat Biotechnol   — Hungate1000 catalogue
# =============================================================================

library(tidyverse)
library(patchwork)

# ------------------------------------------------------------------
# EDIT: set paths
# ------------------------------------------------------------------
METADATA_RDS <- "metadata_clean.rds"
OUT_DIR      <- "figures/"
# ------------------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Shared theme ──────────────────────────────────────────────────
pub_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(size = 12, face = "bold"),
    axis.line       = element_line(colour = "grey40"),
    axis.ticks      = element_line(colour = "grey40"),
    legend.key.size = unit(0.5, "lines"),
    legend.text     = element_text(size = 9),
    legend.title    = element_text(size = 9, face = "bold"),
    legend.position = "right"
  )

pathway_colours <- c(
  "Hydrogenotrophic"                    = "#2166AC",
  "Methylotrophic (H2-dependent)"       = "#1A9641",
  "Mixed (acetoclastic/methylotrophic)" = "#D6604D",
  "Unknown/Other"                       = "#969696"
)

# ── Load metadata ─────────────────────────────────────────────────
meta <- readRDS(METADATA_RDS)

# ── Identify archaeal and methanogen MAGs ─────────────────────────
archaea <- meta %>% filter(domain == "Archaea")
cat("Total archaeal MAGs:", nrow(archaea), "\n")

methanogens <- archaea %>%
  filter(str_detect(order, regex("methano", ignore_case = TRUE)) |
           str_detect(class, regex("methano", ignore_case = TRUE)))

cat("Methanogen MAGs:", nrow(methanogens), "\n")
cat("Orders:\n")
count(methanogens, order, sort = TRUE) %>% print(n = 20)

# ── Assign pathway type per order ────────────────────────────────
# Adjust order names to match your GTDB-Tk output if necessary.
order_pathway <- tribble(
  ~order,                     ~pathway_type,
  "Methanobacteriales",       "Hydrogenotrophic",
  "Methanococcales",          "Hydrogenotrophic",
  "Methanomicrobiales",       "Hydrogenotrophic",
  "Methanocellales",          "Hydrogenotrophic",
  "Methanofastidiosales",     "Hydrogenotrophic",
  "Methanosarcinales",        "Mixed (acetoclastic/methylotrophic)",
  "Methanomassiliicoccales",  "Methylotrophic (H2-dependent)"
)

methanogens <- methanogens %>%
  left_join(order_pathway, by = "order") %>%
  mutate(pathway_type = replace_na(pathway_type, "Unknown/Other"))

# ── Hungate1000 reference genera ─────────────────────────────────
# GTDB-Tk splits Methanobrevibacter into phylogroups (_A, _B, _C …).
# These map back to Methanobrevibacter sensu Hungate1000
# (Stewart et al. 2019), so they are collapsed before the in_hungate flag
# is assigned and do not appear as separate entries in panel D.

hungate_methanogen_genera <- c(
  "Methanobrevibacter", "Methanobacterium", "Methanosphaera",
  "Methanococcus",      "Methanomicrobium", "Methanoculleus",
  "Methanoplanus",      "Methanosarcina",   "Methanosaeta",
  "Methanothrix"
)

methanogens_genus <- methanogens %>%
  mutate(
    # Collapse Methanobrevibacter_A / _B / _C → Methanobrevibacter
    genus_display = str_replace(genus,
                                "^(Methanobrevibacter)_[A-Z]+$", "\\1"),
    in_hungate    = genus_display %in% hungate_methanogen_genera
  )

# ── Fig 4A: MAG count by order, log₁₀ scale ─────────────────────
cat("Building Fig 4A …\n")

order_counts <- methanogens %>%
  count(order, pathway_type) %>%
  mutate(order = fct_reorder(order, n))

fig4A <- ggplot(order_counts,
                aes(x = order, y = n, fill = pathway_type)) +
  geom_col(width = 0.7, colour = NA) +
  geom_text(aes(label = scales::comma(n)),
            hjust = -0.15, size = 3.2, colour = "grey30") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = pathway_colours, name = "Pathway type") +
  scale_y_log10(
    expand = expansion(mult = c(0.02, 0.35)),
    labels = scales::comma,
    breaks = c(1, 10, 100, 1000, 10000)
  ) +
  labs(x = NULL, y = "Number of MAGs (log10 scale)",
       title = "A. Methanogen MAGs by order") +
  pub_theme

# ── Fig 4D: Top genera — Hungate1000 stacked bar ─────────────────
cat("Building Fig 4D …\n")

# Count MAGs per genus × Hungate status
genera_split <- methanogens_genus %>%
  filter(!is.na(genus_display), genus_display != "") %>%
  count(genus_display, in_hungate, name = "n")

# Top 15 genera by total MAG count
genus_totals <- genera_split %>%
  group_by(genus_display) %>%
  summarise(total = sum(n), .groups = "drop") %>%
  arrange(desc(total)) %>%
  slice_head(n = 15)

top_genera_split <- genera_split %>%
  filter(genus_display %in% genus_totals$genus_display) %>%
  left_join(genus_totals, by = "genus_display") %>%
  mutate(
    genus_display = fct_reorder(genus_display, total),
    status        = if_else(in_hungate,
                            "In Hungate catalogue",
                            "Novel genus")
  )

# Total-count labels — must share the same factor levels as the plot data
genus_totals_fct <- genus_totals %>%
  filter(genus_display %in% levels(top_genera_split$genus_display)) %>%
  mutate(genus_display = factor(genus_display,
                                levels = levels(top_genera_split$genus_display)))

fig4D <- ggplot(top_genera_split,
                aes(x = genus_display, y = n, fill = status)) +
  geom_col(width = 0.7, colour = NA) +
  geom_text(
    data        = genus_totals_fct,
    aes(x = genus_display, y = total, label = scales::comma(total)),
    inherit.aes = FALSE,
    hjust       = -0.15, size = 3.2, colour = "grey30"
  ) +
  coord_flip(clip = "off") +
  scale_fill_manual(
    values = c("In Hungate catalogue" = "#969696",
               "Novel genus"         = "#D6604D"),
    name   = "Hungate1000 status"
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.20)),
    labels = scales::comma
  ) +
  labs(x = NULL, y = "Number of MAGs",
       title = "B. Top methanogen genera — Hungate1000 coverage") +
  pub_theme

# ── Combine — equal-height panels, legends on right ───────────────
combined <- fig4A / fig4D +
  plot_layout(ncol = 1, heights = c(1, 1))

PANEL_WIDTH  <- 10
PANEL_HEIGHT <- 14   # 7 in per panel
PANEL_DPI    <- 300

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig4_methanogen_AD.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT)
    print(combined)
    dev.off()
  } else {
    png(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT,
        units = "in", res = PANEL_DPI)
    print(combined)
    dev.off()
  }
  cat("Saved:", out_file, "\n")
}

# ── Summary statistics for paper ─────────────────────────────────
cat("\n=== Summary statistics ===\n")
cat("Total archaeal MAGs        :", nrow(archaea), "\n")
cat("Methanogen MAGs            :", nrow(methanogens), "\n")
cat("Methanogen orders          :", n_distinct(methanogens$order), "\n")
cat("Methanogen genera (display):", n_distinct(methanogens_genus$genus_display), "\n")
cat("\nMAGs by pathway type:\n")
count(methanogens, pathway_type, sort = TRUE) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% print()
cat("\nHungate coverage:\n")
methanogens_genus %>%
  count(in_hungate) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% print()

cat("Done.\n")
