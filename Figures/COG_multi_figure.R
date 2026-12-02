# =============================================================================
# COG functional category figures


library(tidyverse)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(gridExtra)
library(grid)

# ------------------------------------------------------------------
# EDIT: set paths
# ------------------------------------------------------------------
COG_FILE     <- "eggnog_extracted.csv"
METADATA_RDS <- "metadata_clean.rds"
OUT_DIR      <- "figures/"
TOP_PHYLA    <- 25    # number of phyla in heatmap (by MAG count)
MIN_MAGS     <- 50    # minimum MAGs for a phylum to be shown
# ------------------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load data ────────────────────────────────────────────────────
cat("Loading COG data …\n")
cog <- read_csv(COG_FILE, col_names = c("genome_id", "cog_id", "cog_category"),
                show_col_types = FALSE)

meta <- readRDS(METADATA_RDS)

# Some genes have multi-letter COG categories (e.g. "PQ"); split to one row each
cog <- cog %>%
  mutate(cog_category = str_split(cog_category, "")) %>%
  unnest(cog_category) %>%
  filter(cog_category %in% LETTERS)

# ── COG category labels ───────────────────────────────────────────
cog_labels <- tribble(
  ~cog_category, ~cog_label,
  "J", "Translation",
  "A", "RNA processing",
  "K", "Transcription",
  "L", "Replication & repair",
  "B", "Chromatin structure",
  "D", "Cell cycle & division",
  "V", "Defence mechanisms",
  "T", "Signal transduction",
  "M", "Cell wall/membrane",
  "N", "Cell motility",
  "U", "Intracellular trafficking",
  "O", "Protein turnover",
  "X", "Mobilome",
  "C", "Energy production",
  "G", "Carbohydrate metabolism",
  "E", "Amino acid metabolism",
  "F", "Nucleotide metabolism",
  "H", "Coenzyme metabolism",
  "I", "Lipid metabolism",
  "P", "Inorganic ion transport",
  "Q", "Secondary metabolism",
  "R", "General function",
  "S", "Unknown function"
)

# Broad grouping for colouring
cog_groups <- tribble(
  ~cog_category, ~broad_group,
  "J","Information",  "A","Information",  "K","Information",
  "L","Information",  "B","Information",
  "D","Cellular",     "V","Cellular",     "T","Cellular",
  "M","Cellular",     "N","Cellular",     "U","Cellular",  "O","Cellular",
  "X","Mobile",
  "C","Metabolism",   "G","Metabolism",   "E","Metabolism",
  "F","Metabolism",   "H","Metabolism",   "I","Metabolism",
  "P","Metabolism",   "Q","Metabolism",
  "R","Poorly characterised", "S","Poorly characterised"
)

cog <- cog %>%
  left_join(cog_labels,  by = "cog_category") %>%
  left_join(cog_groups,  by = "cog_category") %>%
  left_join(meta %>% select(genome_id, host, body_site, phylum, domain),
            by = "genome_id")

# ── Colour palette ────────────────────────────────────────────────
# 23 categories — use a manually curated palette
# Information = blues, Metabolism = greens/yellows, Cellular = purples/pinks,
# Mobile = orange, Poorly characterised = greys
cog_colours <- c(
  "J" = "#2166AC", "A" = "#4393C3", "K" = "#74ADD1",
  "L" = "#ABD9E9", "B" = "#D1E5F0",
  "D" = "#762A83", "V" = "#9970AB", "T" = "#C2A5CF",
  "M" = "#E7D4E8", "N" = "#AF8DC3", "U" = "#7B3294", "O" = "#DDA0DD",
  "X" = "#F46D43",
  "C" = "#1A9641", "G" = "#A6D96A", "E" = "#FDAE61",
  "F" = "#66BD63", "H" = "#D9EF8B", "I" = "#FEE08B",
  "P" = "#006837", "Q" = "#78C679",
  "R" = "#878787", "S" = "#BABABA"
)

# ── Helper: stacked bar proportions ──────────────────────────────
make_stacked_bar <- function(df, group_var, fill_var = "cog_category",
                             xlab = NULL, title = NULL) {
  # Count genes per genome, per group, per category
  # Then average across genomes within group → proportion
  per_genome <- df %>%
    count(genome_id, .data[[group_var]], .data[[fill_var]], name = "n_genes") %>%
    group_by(genome_id, .data[[group_var]]) %>%
    mutate(prop = n_genes / sum(n_genes)) %>%
    ungroup()
  
  # Mean proportion per group × category
  mean_prop <- per_genome %>%
    group_by(.data[[group_var]], .data[[fill_var]]) %>%
    summarise(mean_prop = mean(prop), .groups = "drop")
  
  ggplot(mean_prop,
         aes(x = .data[[group_var]], y = mean_prop,
             fill = .data[[fill_var]])) +
    geom_col(position = "stack", colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = cog_colours, name = "COG category",
                      guide = guide_legend(ncol = 1, keyheight = 0.8)) +
    scale_y_continuous(labels = scales::percent_format(),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab %||% group_var, y = "Mean proportion", title = title) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x  = element_text(angle = 35, hjust = 1, size = 9),
      panel.grid.major.x = element_blank(),
      legend.position = "right",
      plot.title = element_text(size = 11, face = "bold")
    )
}

# ── Fig 1A: by host ───────────────────────────────────────────────
cat("Building Fig 1A (host) …\n")
fig1A <- cog %>%
  filter(!is.na(host)) %>%
  make_stacked_bar("host", xlab = "Host", title = "A. COG categories by host")

# ── Fig 1B: by body site ─────────────────────────────────────────
cat("Building Fig 1B (body site) …\n")
fig1B <- cog %>%
  filter(!is.na(body_site)) %>%
  make_stacked_bar("body_site", xlab = "Body site",
                   title = "B. COG categories by body site")


# ── Combined panel: A + B 
# Adjust width/height (inches) and res (dpi) to suit your journal's requirements
PANEL_WIDTH  <- 18   # total width in inches
PANEL_HEIGHT <- 10   # total height in inches
PANEL_DPI    <- 300

# Layout matrix: panels 1 & 2 share the top row; panel 3 spans the bottom
layout_mat <- rbind(c(1, 2))

for (ext in c("pdf", "png")) {
  out_file <- file.path(OUT_DIR, paste0("fig1_cog_combined.", ext))
  
  if (ext == "pdf") {
    pdf(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT)
  } else {
    png(out_file, width = PANEL_WIDTH, height = PANEL_HEIGHT,
        units = "in", res = PANEL_DPI)
  }
  
  grid.arrange(
    fig1A,      
    fig1B,     
    layout_matrix = layout_mat,
    heights = c(1)  
  )
  
  dev.off()
  cat("Saved:", out_file, "\n")
}

cat("Done. Figures written to:", OUT_DIR, "\n")
