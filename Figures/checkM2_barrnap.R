##### HoloR database quality multifigure: #####
# Read in packages
library(ggplot2)
library(dplyr)
library(gridExtra)
library(tidyverse)
# Read in data
data <- read.csv("Checkm_all_representatives.csv")
##### Part A: CheckM2 boxplot #####

A <- ggplot(data, aes(x = CheckM2, y = Percentage)) +
  geom_boxplot(
    aes(fill = Quality_grade),
    width = 0.75,
    outlier.shape = NA,
    alpha = 0.7,
    colour = "black"
  ) +
  geom_hline(
    yintercept = c(5, 80),
    colour = "grey70",
    linetype = "dashed"
  ) +
  scale_y_log10(
    breaks = c(1, 5, 10, 20, 40, 60, 80, 100),
    labels = function(x) paste0(x, "%")
  ) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "A. CheckM2 quality measures",
    x = "CheckM2",
    y = "Percentage (%)",
    fill = "Quality grade"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )


###### Part B: barrnap graph split by poor, medium, high quality MAGs #####

df <- read_csv("barrnap_long_format.csv")

# one row per genome, one column per metric (missing = 0)
wide <- df %>%
  pivot_wider(names_from = barrnap_metric,
              values_from = copy_number,
              values_fn = max,
              values_fill = 0)

# metric column, minimum copies required, plot label
criteria <- tribble(
  ~metric,        ~thr, ~label,
  "16S_copies",    1,   "≥1 16S",
  "23S_copies",    1,   "≥1 23S",
  "5S_copies",     1,   "≥1 5S",
  "tRNAs_copies",  18,  "≥18 tRNAs"
)

plot_df <- criteria %>%
  rowwise() %>%
  mutate(
    yes   = mean(wide[[metric]] >= thr) * 100,
    no    = 100 - yes,
    n_yes = sum(wide[[metric]] >= thr)
  ) %>%
  ungroup() %>%
  select(label, yes, no, n_yes) %>%
  pivot_longer(c(yes, no), names_to = "status", values_to = "pct") %>%
  mutate(
    status = factor(status,
                    levels = c("no", "yes"),
                    labels = c("Criterion not met", "Criterion met")),
    label = factor(label, levels = criteria$label)
  )

B <- ggplot(plot_df, aes(label, pct, fill = status)) +
  geom_col(width = 0.7) +
  geom_text(
    data = filter(plot_df, status == "Criterion met"),
    aes(label = sprintf("%.1f%%", pct)),
    position = position_stack(vjust = 0.5),
    colour = "white", fontface = "bold"
  ) +
  geom_text(
    data = filter(plot_df, status == "Criterion met"),
    aes(y = 100, label = n_yes),
    vjust = -0.4,
    fontface = "bold",
    size = 4
  ) +
  scale_fill_manual(values = c("Criterion met"     = "#317dd4",
                               "Criterion not met" = "#e76f51")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 108)) +
  labs(
    title = "B. Barrnap rRNA and tRNA extractions",
    x = "rRNA or tRNA",
    y = "Percentage of genomes (%)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(face = "bold"),
    legend.position = "right"
  )
##### PART C: MIMAG quality.
mimag <- read.csv("barrnap_checks.csv")

sample_order <- c("Draft quality", "Medium quality", "High quality")
mimag$miMAG_classification <- factor(
  mimag$miMAG_classification,
  levels = sample_order
)

C <- ggplot(mimag, aes(x=miMAG_classification, fill=miMAG_classification )) +  
  geom_bar( ) +
  #scale_fill_manual(values = c("red", "green", "blue") ) +
  labs(
    title = "C. MIMAG classifications of HoloR data",
    x = "MIMAG classification",
    y = "Number of MAGs/genomes"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right")




##### put all graphs together
grid.arrange(A,B,C, ncol=2)

