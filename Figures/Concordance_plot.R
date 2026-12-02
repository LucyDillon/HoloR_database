# concordance plot for  gtdbtk whole genome and 16S classification

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(forcats)
library(scales)

# ── Paths ─────────────────────────────────────────────────────────────────────
out_dir   <- "concordance_output"
pct_file  <- file.path(out_dir, "concordance_percent.tsv")
cnt_file  <- file.path(out_dir, "concordance_counts.tsv")

if (!file.exists(pct_file)) stop("Cannot find ", pct_file,
                                 ". Run the Python script first.")

# ── Load & tidy ───────────────────────────────────────────────────────────────
rank_order <- c("domain", "phylum", "class", "order", "family", "genus", "species")

pct <- read_tsv(pct_file, show_col_types = FALSE) |>
  rename(rank = 1) |>                          # first column is the rank label
  pivot_longer(-rank, names_to = "category", values_to = "pct") |>
  mutate(rank = factor(rank, levels = rank_order))

cnt <- read_tsv(cnt_file, show_col_types = FALSE) |>
  rename(rank = 1) |>
  pivot_longer(-rank, names_to = "category", values_to = "n") |>
  mutate(rank = factor(rank, levels = rank_order))

df <- left_join(pct, cnt, by = c("rank", "category"))

# Order categories so Match is at the bottom of the stack
cat_order  <- c("Match", "Mismatch", "Unclassified", "Inherited mismatch")
cat_present <- intersect(cat_order, unique(df$category))

df <- df |>
  filter(category %in% cat_present) |>
  mutate(category = factor(category, levels = rev(cat_present)))  # rev → Match at base

# Label positions (midpoint of each segment, for count annotations)
df <- df |>
  arrange(rank, category) |>
  group_by(rank) |>
  mutate(
    ymax = cumsum(pct),
    ymin = ymax - pct,
    ymid = (ymin + ymax) / 2
  ) |>
  ungroup()

# ── Colour palette ─────────────────────────────────────────────────────────────
# Keeping your original colours; swapping label order so legend reads top-down
palette <- c(
  "Match"              = "#025ecf",
  "Mismatch"           = "#d1495b",
  "Unclassified"       = "#b8b8b8",
  "Inherited mismatch" = "#e8a0a9"
)[cat_present]

# ── Theme ─────────────────────────────────────────────────────────────────────
theme_publication <- function(base_size = 10, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      # Axis
      axis.title        = element_text(size = base_size, colour = "black"),
      axis.text         = element_text(size = base_size - 1, colour = "black"),
      axis.line         = element_line(colour = "black", linewidth = 0.4),
      axis.ticks        = element_line(colour = "black", linewidth = 0.4),
      # Legend
      legend.title      = element_blank(),
      legend.text       = element_text(size = base_size - 1),
      legend.key.size   = unit(4, "mm"),
      legend.position   = "right",
      legend.background = element_blank(),
      # Panel
      panel.grid        = element_blank(),
      plot.background   = element_blank(),
      # Margin
      plot.margin       = margin(6, 12, 6, 6, "mm")
    )
}

# ── Build plot ─────────────────────────────────────────────────────────────────
# Count annotations: only show where segment ≥ 3 % (avoids crowding)
label_df <- df |> filter(pct >= 3)

 ggplot(df, aes(x = rank, y = pct, fill = category)) +
  geom_col(width = 0.65, colour = NA) +
  # Count labels inside segments
  scale_fill_manual(
    values = palette,
    breaks = cat_present        # legend order: Match first
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.01)),
    labels = label_number(suffix = "%")
  ) +
  labs(
    x = "Taxonomic rank",
    y = "Genomes (%)",
    title = NULL                # journals usually want no panel title
  ) +
  theme_publication()

# ── Save ──────────────────────────────────────────────────────────────────────
ggsave(
  filename = file.path(out_dir, "concordance_by_rank.pdf"),
  plot     = p,
  width    = 120,   # mm — fits a single journal column
  height   = 80,
  units    = "mm",
  device   = cairo_pdf
)

ggsave(
  filename = file.path(out_dir, "concordance_by_rank.png"),
  plot     = p,
  width    = 120,
  height   = 80,
  units    = "mm",
  dpi      = 300
)

message("Saved concordance_by_rank.pdf and .png to ", normalizePath(out_dir))
