library(ggplot2)
library(dplyr)
library(rstatix)

kraken_classified <- read.csv("Kraken_database_results.csv")



kraken_classified <- kraken_classified %>%
  arrange(Database, Sample_ID)

is_outlier <- function(x) {
  q   <- quantile(x, probs = c(0.25, 0.75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  x < (q[1] - 1.5 * iqr) | x > (q[2] + 1.5 * iqr)
}

kraken_classified <- kraken_classified %>%
  group_by(Database) %>%
  mutate(outlier = is_outlier(Reads_classified)) %>%
  ungroup()

# ── Pairwise paired Wilcoxon test ─────────────────────────────────────────────
# Data must be ordered consistently so rows pair correctly (HoloR row i ↔ Standard row i)
# The arrange(Database, Sample_ID) above already does this.

stat_test <- kraken_classified %>%
  pairwise_wilcox_test(
    Reads_classified ~ Database,
    paired          = TRUE,
    p.adjust.method = "BH"
  ) %>%
  add_significance("p.adj")

# ── Print results table ────────────────────────────────────────────────────────
results_table <- stat_test %>%
  select(group1, group2, statistic, p, p.adj, p.adj.signif) %>%
  arrange(group1, group2)

print(results_table, n = Inf)
write.csv(results_table, "wilcoxon_results.csv", row.names = FALSE)
message("Saved wilcoxon_results.csv")

# ── Colours ───────────────────────────────────────────────────────────────────
cat_colors <- c(
  "Standard" = "#4477AA",
  "HoloR" = "#EE7733"
)

# ── Plot (no significance brackets) ──────────────────────────────────────────
p <- ggplot(kraken_classified,
            aes(x = Database, y = Reads_classified,
                fill = Database, colour = Database)) +
  geom_boxplot(
    aes(fill = Database),
    position = position_dodge(width = 0.75), width = 0.55,
    outlier.shape = NA, alpha = 0.55, colour = "grey25", linewidth = 0.45
  ) +
  geom_jitter(
    data = filter(kraken_classified, !outlier), inherit.aes = FALSE,
    aes(x = Database, y = Reads_classified, group = Database),
    position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.75),
    shape = 21, size = 2.2, stroke = 0.4, alpha = 0.65,
    fill = "white", colour = "grey40"
  ) +
  geom_point(
    data = kraken_classified, inherit.aes = FALSE,
    aes(x = Database, y = Reads_classified, fill = Database),
    position = position_dodge(width = 0.75), shape = 23,
    size  = ifelse(kraken_classified$outlier, 3.5, 0),
    stroke = 0.7, colour = "grey10",
    alpha = ifelse(kraken_classified$outlier, 0.95, 0)
  ) +
  scale_fill_manual(values = cat_colors, name = "Database") +
  scale_colour_manual(values = cat_colors, name = "Database") +
  scale_y_continuous(
    limits = c(0, 105), breaks = seq(0, 100, by = 10),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    title    = "Percentage of reads classified by Kraken2 by the respective databases",
    x = "Database", y = "Reads classified (%)"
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
ggsave("kraken_classified_boxplot.pdf", plot = p, width = 9, height = 6)
ggsave("kraken_classified_boxplot.png", plot = p, width = 9, height = 6, dpi = 300)
message("Saved alignment_boxplot.pdf and alignment_boxplot.png")
