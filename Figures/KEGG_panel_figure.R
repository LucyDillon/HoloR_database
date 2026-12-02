# =============================================================================
# 02_kegg_figures.R
# KEGG KO figures
#
# Produces:
#   fig2A  Heatmap — KEGG pathway presence (% MAGs) × top phyla
#   fig2B  Dot plot — pathways enriched in host / body site comparisons
#
# Requires:
#   kegg_extracted.csv  (from extract_kegg_kos.py)
#   metadata_clean.rds  (from 00_prepare_metadata.R)
#
# NOTE ON KEGG MODULE COMPLETENESS
# ---------------------------------
# This script uses KO presence/absence (% genomes carrying each KO).
# For KEGG module completeness (the gold standard), use the R package
# KEGGREST or the standalone tool 'MicrobeAnnotator' / 'KEGGDecoder' after
# extracting KOs. See: https://github.com/cruizperez/MicrobeAnnotator
# =============================================================================

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(patchwork)
library(gridExtra)
library(grid)

# ------------------------------------------------------------------
# EDIT: set paths
# ------------------------------------------------------------------
KEGG_FILE    <- "kegg_extracted.tsv"
METADATA_RDS <- "metadata_clean.rds"
OUT_DIR      <- "figures/"
TOP_PHYLA    <- 25
MIN_MAGS     <- 50
TOP_KOS      <- 60    # top variable KOs to show in heatmap
# ------------------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load ─────────────────────────────────────────────────────────
cat("Loading KEGG data …\n")
kegg <- read_tsv(KEGG_FILE, show_col_types = FALSE)
meta <- readRDS(METADATA_RDS)

meta <- meta %>%
  mutate(phylum = str_remove(phylum, "_[A-Z]$"))
kegg <- kegg %>%
  left_join(meta %>% select(genome_id, host, body_site, phylum, domain),
            by = "genome_id")

# ── KEGG pathway annotations (BRITE-based broad groups) ─────────
# Map pathways to broad metabolic categories
# kegg_pathway column contains comma-separated map IDs like "map00010,map01100"
# Expand to one row per pathway per gene
kegg_path <- kegg %>%
  filter(!is.na(kegg_pathway), kegg_pathway != "-") %>%
  mutate(kegg_pathway = str_split(kegg_pathway, ",")) %>%
  unnest(kegg_pathway) %>%
  mutate(kegg_pathway = str_trim(kegg_pathway))

# Broad KEGG pathway categories (map IDs)
# This is a minimal set — extend as needed
pathway_groups <- tribble(
  ~map_prefix, ~broad_group,
  "map009",   "Metabolism of terpenoids & polyketides",
  "map008",   "Metabolism of cofactors & vitamins",
  "map007",   "Xenobiotics biodegradation",
  "map006",   "Metabolism of other amino acids",
  "map005",   "Amino acid metabolism",
  "map004",   "Glycan biosynthesis",
  "map003",   "Lipid metabolism",
  "map002",   "Carbohydrate metabolism",
  "map001",   "Global & overview",
  "map011",   "Biosynthesis of secondary metabolites",
  "map012",   "Cellular processes",
  "map020",   "Signal transduction",
)

# ── Fig 2A: KO prevalence heatmap × phylum ───────────────────────
cat("Building Fig 2A (KO × phylum heatmap) …\n")

# Bacteria only — archaeal phyla (methanogens etc.) dominate the variance
# and obscure bacterial signal; they are covered in the methanogen figure.
top_phyla <- meta %>%
  filter(!is.na(phylum), domain == "Bacteria") %>%
  count(phylum, sort = TRUE) %>%
  filter(n >= MIN_MAGS) %>%
  slice_head(n = TOP_PHYLA) %>%
  pull(phylum)

# Count MAGs per phylum (bacteria only)
mags_per_phylum <- meta %>%
  filter(phylum %in% top_phyla, domain == "Bacteria") %>%
  count(phylum, name = "n_mags")

# KO prevalence: % MAGs with each KO, within each phylum (bacteria only)
ko_prev <- kegg %>%
  filter(phylum %in% top_phyla, !is.na(kegg_ko), domain == "Bacteria") %>%
  distinct(genome_id, phylum, kegg_ko) %>%          # one row per genome×KO
  count(phylum, kegg_ko, name = "n_with_ko") %>%
  left_join(mags_per_phylum, by = "phylum") %>%
  mutate(pct = 100 * n_with_ko / n_mags)

# Select the most variable KOs across phyla
top_kos <- ko_prev %>%
  group_by(kegg_ko) %>%
  summarise(var_pct = var(pct), mean_pct = mean(pct), .groups = "drop") %>%
  filter(mean_pct >= 1) %>%             # at least 1% prevalence on average
  slice_max(var_pct, n = TOP_KOS) %>%
  pull(kegg_ko)

hm_mat <- ko_prev %>%
  filter(kegg_ko %in% top_kos) %>%
  pivot_wider(id_cols = phylum, names_from = kegg_ko,
              values_from = pct, values_fill = 0) %>%
  column_to_rownames("phylum") %>%
  as.matrix()

fig2A_ph <- pheatmap(
  hm_mat,
  color             = colorRampPalette(c("white", "#fee08b", "#d73027"))(100),
  clustering_method = "ward.D2",
  fontsize_row      = 7,
  fontsize_col      = 7,
  border_color      = NA,
  main              = "A. KO prevalence (% MAGs) × phylum",
  silent            = TRUE           # capture as grob; do not write file here
)
fig2A_grob <- fig2A_ph$gtable

# ── Fig 2B: dot plot — KO prevalence by host ─────────────────────
cat("Building Fig 2B (KO × host dot plot) …\n")

mags_per_host <- meta %>%
  filter(!is.na(host)) %>%
  count(host, name = "n_mags")

# Same top KOs, now by host (bacteria only — matches the heatmap filter)
mags_per_host_bac <- meta %>%
  filter(!is.na(host), domain == "Bacteria") %>%
  count(host, name = "n_mags")

ko_prev_host <- kegg %>%
  filter(!is.na(host), !is.na(kegg_ko), kegg_ko %in% top_kos,
         domain == "Bacteria") %>%
  distinct(genome_id, host, kegg_ko) %>%
  count(host, kegg_ko, name = "n_with_ko") %>%
  left_join(mags_per_host_bac, by = "host") %>%
  mutate(pct = 100 * n_with_ko / n_mags)

# Colour limits adapt to actual data range (not fixed 0–100 which makes
# low-prevalence KOs all look the same pale shade).
pct_max <- ceiling(max(ko_prev_host$pct, na.rm = TRUE) / 10) * 10

fig2B <- ggplot(ko_prev_host,
                aes(x = host, y = kegg_ko, size = pct, colour = pct)) +
  geom_point(alpha = 0.85) +
  scale_size_continuous(name = "% MAGs", range = c(0.5, 7),
                        breaks = c(5, 15, 30, 50, 75)) +
  scale_colour_distiller(palette = "YlOrRd", direction = 1,
                         name = "% MAGs",
                         limits = c(0, pct_max)) +
  labs(x = "Host", y = "KEGG Ortholog",
       title = "B. KO prevalence by host (top variable KOs, bacteria)") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.text.y = element_text(size = 7),
    panel.grid  = element_line(colour = "grey92"),
    plot.title  = element_text(size = 11, face = "bold")
  )

# ── Save combined 2-panel figure ─────────────────────────────────
# Layout: A (heatmap) full-width top, B (dot plot) full-width bottom
PANEL_WIDTH  <- 18
PANEL_HEIGHT <- 24
PANEL_DPI    <- 300

layout_mat <- rbind(c(1),
                    c(2))

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig2_kegg_combined.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT)
  } else {
    png(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT,
        units = "in", res = PANEL_DPI)
  }
  
  grid.arrange(
    fig2A_grob,  # A — KO heatmap (pheatmap gtable)
    fig2B,       # B — KO dot plot by host
    layout_matrix = layout_mat,
    heights = c(1.4, 1)
  )
  
  dev.off()
  cat("Saved:", out_file, "\n")
}

cat("Done. Figures written to:", OUT_DIR, "\n")

# ── NOTE: KEGG module completeness ───────────────────────────────
# For module completeness per genome, consider KEGGDecoder:
#   https://github.com/bjtully/BioData/tree/master/KEGGDecoder
# or MicrobeAnnotator:
#   https://github.com/cruizperez/MicrobeAnnotator
# Both take the per-genome KO list and return module completeness scores.
cat("\nTip: for KEGG module completeness, see KEGGDecoder or MicrobeAnnotator.\n")
cat("Export per-genome KO lists with:\n")
cat('  kegg %>% distinct(genome_id, kegg_ko) %>%\n')
cat('    write_tsv("genome_ko_list.tsv")\n')
