library(ggplot2)
library(dplyr)
library(rstatix)

alignment_data <- read.csv("read_mapping_comparison_hungate_mgnify.csv")

alignment_data$Internal_external <- factor(
  alignment_data$Internal_external,
  levels = c("Internal_rumen", "Internal_non_rumen", "External_rumen")
)

alignment_data <- alignment_data %>%
  arrange(Internal_external, Sample_number, Database)

is_outlier <- function(x) {
  q   <- quantile(x, probs = c(0.25, 0.75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  x < (q[1] - 1.5 * iqr) | x > (q[2] + 1.5 * iqr)
}

alignment_data <- alignment_data %>%
  group_by(Database, Internal_external) %>%
  mutate(outlier = is_outlier(overall_alignment)) %>%
  ungroup()

# ── Pairwise paired Wilcoxon tests ────────────────────────────────────────────
stat_test <- alignment_data %>%
  group_by(Internal_external) %>%
  pairwise_wilcox_test(
    overall_alignment ~ Database,
    paired          = TRUE,
    p.adjust.method = "BH"
  ) %>%
  add_significance("p.adj")

# ── Print results table ───────────────────────────────────────────────────────
results_table <- stat_test %>%
  select(Internal_external, group1, group2, statistic, p, p.adj, p.adj.signif) %>%
  arrange(Internal_external, group1, group2)

print(results_table, n = Inf)

write.csv(results_table, "wilcoxon_results.csv", row.names = FALSE)
message("Saved wilcoxon_results.csv")

# ── Colours ───────────────────────────────────────────────────────────────────
cat_colors <- c(
  "Internal_rumen"           = "#4477AA",
  "Internal_non_rumen" = "#EE7733",
  "External_rumen"     = "#228833"
)

# ── Plot (no significance brackets) ──────────────────────────────────────────
p <- ggplot(alignment_data,
            aes(x = Database, y = overall_alignment,
                fill = Internal_external, colour = Internal_external)) +
  geom_boxplot(
    aes(fill = Internal_external),
    position = position_dodge(width = 0.75), width = 0.55,
    outlier.shape = NA, alpha = 0.55, colour = "grey25", linewidth = 0.45
  ) +
  geom_jitter(
    data = filter(alignment_data, !outlier), inherit.aes = FALSE,
    aes(x = Database, y = overall_alignment, group = Internal_external),
    position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.75),
    shape = 21, size = 2.2, stroke = 0.4, alpha = 0.65,
    fill = "white", colour = "grey40"
  ) +
  geom_point(
    data = alignment_data, inherit.aes = FALSE,
    aes(x = Database, y = overall_alignment, fill = Internal_external),
    position = position_dodge(width = 0.75), shape = 23,
    size  = ifelse(alignment_data$outlier, 3.5, 0),
    stroke = 0.7, colour = "grey10",
    alpha = ifelse(alignment_data$outlier, 0.95, 0)
  ) +
  scale_fill_manual(values = cat_colors, name = "Sample type") +
  scale_colour_manual(values = cat_colors, name = "Sample type") +
  scale_y_continuous(
    limits = c(0, 105), breaks = seq(0, 100, by = 10),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.05))
    
  ) +
  scale_x_discrete(
    labels = c(
      "HoloR"   = "HoloR\n(81,445)",
      "Hungate" = "Hungate\n(410)",
      "MGnify"  = "MGnify\n(8,482)"
    )
  ) +
  labs(
    title    = "Overall alignment by database and sample type",
    x = "Database", y = "Overall alignment (%)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
    panel.border       = element_rect(colour = "grey60"),
    legend.position    = "right", legend.key.size = unit(0.9, "lines"),
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, colour = "grey40"),
    axis.text          = element_text(colour = "grey20"),
    axis.title         = element_text(size = 12)
  )

print(p)
ggsave("alignment_boxplot.pdf", plot = p, width = 9, height = 6)
ggsave("alignment_boxplot.png", plot = p, width = 9, height = 6, dpi = 300)
message("Saved alignment_boxplot.pdf and alignment_boxplot.png")
