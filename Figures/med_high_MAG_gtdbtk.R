############################################################
# Holoruminant GTDB-Tk results
# MAG taxonomy and diversity plots
############################################################

# ==========================================================
# 1. Load packages
# ==========================================================

library(tidyverse)
library(gridExtra)
library(ggplot2)


# ==========================================================
# 2. Read and clean data
# ==========================================================

df <- read.csv(
  "gtdbtk.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Convert empty strings to NA
df <- df %>%
  mutate(
    across(
      c(
        Animal,
        sample_site,
        Domain,
        Phyla,
        Class,
        Order,
        Family,
        Genus,
        Species
      ),
      ~ na_if(trimws(.), "")
    )
  )

# Remove suffixes from GTDB-Tk phylum names
# e.g. p__Firmicutes_A -> p__Firmicutes
df <- df %>%
  mutate(
    Phyla_grouped = sub("_.*$", "", Phyla)
  )


# ==========================================================
# 3. Journal-style theme
# ==========================================================

journal_theme <- theme_classic(base_size = 12) +
  theme(
    text = element_text(family = "sans"),
    
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0
    ),
    
    plot.subtitle = element_text(
      size = 11,
      colour = "grey30"
    ),
    
    axis.title = element_text(
      size = 11,
      face = "bold"
    ),
    
    axis.text = element_text(
      size = 10,
      colour = "black"
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    legend.title = element_text(
      size = 10,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 9
    ),
    
    legend.position = "right",
    
    plot.margin = margin(
      10, 10, 10, 10
    )
  )


# ==========================================================
# 4. Colour palette
# ==========================================================

journal_palette <- c(
  "#0072B2",  # blue
  "#E69F00",  # orange
  "#009E73",  # bluish green
  "#CC79A7",  # reddish purple
  "#56B4E9",  # sky blue
  "#D55E00",  # vermillion
  "#F0E442",  # yellow
  "#000000",  # black
  "#117733",  # dark green
  "#332288",  # dark blue-purple
  "#AA4499",  # magenta
  "#44AA99",
  "#DDCC77",  # tan
  "#882255",  # wine
  "#88CCEE",  # light blue
  "#661100",  # dark brown
  "#999933",  # olive
  "#6699CC",  # muted blue
  "#CC6677",  # muted red
  "#447744",  # muted green
  "#AA4466",  # muted pink
  "#7755AA"
)


# ==========================================================
# 5. Top 25 phyla
# ==========================================================

top_phyla <- df %>%
  filter(!is.na(Phyla_grouped)) %>%
  group_by(Phyla_grouped) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  arrange(desc(MAGs)) %>%
  slice_head(n = 25)


A <- ggplot(
  top_phyla,
  aes(
    x = reorder(Phyla_grouped, MAGs),
    y = MAGs
  )
) +
  geom_col(
    width = 0.75,
    fill = "#0072B2"
  ) +
  coord_flip() +
  labs(
    x = "Phylum",
    y = "Number of MAGs",
    title = "A. Top 25 phyla represented in the MAG collection"
  ) +
  journal_theme


# ==========================================================
# 6. Top 25 genera
# ==========================================================

top_genus <- df %>%
  filter(!is.na(Genus)) %>%
  group_by(Genus) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  arrange(desc(MAGs)) %>%
  slice_head(n = 25)


B <- ggplot(
  top_genus,
  aes(
    x = reorder(Genus, MAGs),
    y = MAGs
  )
) +
  geom_col(
    width = 0.75,
    fill = "#0072B2"
  ) +
  coord_flip() +
  labs(
    x = "Genus",
    y = "Number of MAGs",
    title = "B. Top 25 genera represented in the MAG collection"
  ) +
  journal_theme


# ==========================================================
# 7. Identify top 15 phyla
# ==========================================================

top15_phyla <- df %>%
  filter(!is.na(Phyla_grouped)) %>%
  group_by(Phyla_grouped) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  arrange(desc(MAGs)) %>%
  slice_head(n = 15) %>%
  pull(Phyla_grouped)


# ==========================================================
# 8. Taxonomic composition by animal
#
# Keep animals with >= 50 MAGs.
# Animals with < 50 MAGs are grouped as "Other".
# ==========================================================

valid_animals <- df %>%
  filter(!is.na(Animal)) %>%
  group_by(Animal) %>%
  summarise(
    total_MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  filter(total_MAGs >= 50) %>%
  pull(Animal)


animal_phyla <- df %>%
  filter(
    !is.na(Phyla_grouped),
    !is.na(Animal)
  ) %>%
  mutate(
    Animal_plot = if_else(
      Animal %in% valid_animals,
      Animal,
      "Other"
    ),
    
    Phyla_plot = if_else(
      Phyla_grouped %in% top15_phyla,
      Phyla_grouped,
      "Other"
    )
  ) %>%
  group_by(
    Animal_plot,
    Phyla_plot
  ) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  group_by(Animal_plot) %>%
  mutate(
    Percent = MAGs / sum(MAGs) * 100,
    Total_MAGs = sum(MAGs)
  ) %>%
  ungroup()


# Order animals by total MAG count
animal_order <- animal_phyla %>%
  group_by(Animal_plot) %>%
  summarise(
    Total_MAGs = first(Total_MAGs),
    .groups = "drop"
  ) %>%
  arrange(desc(Total_MAGs)) %>%
  pull(Animal_plot)

# Put Other at the end
animal_order <- c(
  setdiff(animal_order, "Other"),
  "Other"
)

animal_phyla <- animal_phyla %>%
  mutate(
    Animal_plot = factor(
      Animal_plot,
      levels = animal_order
    )
  )


# Data frame containing one label per bar
animal_labels <- animal_phyla %>%
  group_by(Animal_plot) %>%
  summarise(
    Total_MAGs = first(Total_MAGs),
    .groups = "drop"
  )


C <- ggplot(
  animal_phyla,
  aes(
    x = Animal_plot,
    y = Percent,
    fill = Phyla_plot
  )
) +
  geom_col(
    width = 0.7
  ) +
  
  # Total MAG count above each bar
  geom_text(
    data = animal_labels,
    aes(
      x = Animal_plot,
      y = 103,
      label = Total_MAGs
    ),
    inherit.aes = FALSE,
    size = 3.5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = journal_palette
  ) +
  
  scale_y_continuous(
    limits = c(0, 110),
    breaks = seq(0, 100, 20),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  labs(
    x = "Animal",
    y = "MAGs (%)",
    fill = "Phylum",
    title = "C. Taxonomic composition of MAGs by animal"
  ) +
  
  journal_theme


# ==========================================================
# 9. Taxonomic composition by sample site
#
# Keep sample sites with >= 500 MAGs.
# Sample sites with < 500 MAGs are grouped as "Other".
# ==========================================================

valid_sample_sites <- df %>%
  filter(!is.na(sample_site)) %>%
  group_by(sample_site) %>%
  summarise(
    total_MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  filter(total_MAGs >= 500) %>%
  pull(sample_site)


sample_site_phyla <- df %>%
  filter(
    !is.na(Phyla_grouped),
    !is.na(sample_site)
  ) %>%
  mutate(
    sample_site_plot = if_else(
      sample_site %in% valid_sample_sites,
      sample_site,
      "Other"
    ),
    
    Phyla_plot = if_else(
      Phyla_grouped %in% top15_phyla,
      Phyla_grouped,
      "Other"
    )
  ) %>%
  group_by(
    sample_site_plot,
    Phyla_plot
  ) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  group_by(sample_site_plot) %>%
  mutate(
    Percent = MAGs / sum(MAGs) * 100,
    Total_MAGs = sum(MAGs)
  ) %>%
  ungroup()


# Order sample sites by total MAG count
sample_site_order <- sample_site_phyla %>%
  group_by(sample_site_plot) %>%
  summarise(
    Total_MAGs = first(Total_MAGs),
    .groups = "drop"
  ) %>%
  arrange(desc(Total_MAGs)) %>%
  pull(sample_site_plot)

# Put Other at the end
sample_site_order <- c(
  setdiff(sample_site_order, "Other"),
  "Other"
)

sample_site_phyla <- sample_site_phyla %>%
  mutate(
    sample_site_plot = factor(
      sample_site_plot,
      levels = sample_site_order
    )
  )


# Data frame containing one label per bar
sample_site_labels <- sample_site_phyla %>%
  group_by(sample_site_plot) %>%
  summarise(
    Total_MAGs = first(Total_MAGs),
    .groups = "drop"
  )


D <- ggplot(
  sample_site_phyla,
  aes(
    x = sample_site_plot,
    y = Percent,
    fill = Phyla_plot
  )
) +
  geom_col(
    width = 0.7
  ) +
  
  # Total MAG count above each bar
  geom_text(
    data = sample_site_labels,
    aes(
      x = sample_site_plot,
      y = 103,
      label = Total_MAGs
    ),
    inherit.aes = FALSE,
    size = 3.5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = journal_palette
  ) +
  
  scale_y_continuous(
    limits = c(0, 110),
    breaks = seq(0, 100, 20),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  labs(
    x = "Sample site",
    y = "MAGs (%)",
    fill = "Phylum",
    title = "D. Taxonomic composition of MAGs by sample site"
  ) +
  
  journal_theme


# ==========================================================
# 10. MAG richness by animal and sample site
# ==========================================================

mag_counts <- df %>%
  filter(
    !is.na(Animal),
    !is.na(sample_site)
  ) %>%
  group_by(
    Animal,
    sample_site
  ) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  )


mag_counts


ggplot(
  mag_counts,
  aes(
    x = interaction(
      Animal,
      sample_site,
      sep = " / "
    ),
    y = MAGs
  )
) +
  geom_col(
    fill = "#0072B2"
  ) +
  labs(
    x = "Animal / sample site",
    y = "Number of MAGs",
    title = "Number of MAGs by animal and sample site"
  ) +
  journal_theme


# ==========================================================
# 11. Top 25 species
# ==========================================================

top_species <- df %>%
  filter(!is.na(Species)) %>%
  group_by(Species) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  arrange(desc(MAGs)) %>%
  slice_head(n = 25)


E <- ggplot(
  top_species,
  aes(
    x = reorder(Species, MAGs),
    y = MAGs
  )
) +
  geom_col(
    width = 0.75,
    fill = "#0072B2"
  ) +
  coord_flip() +
  labs(
    x = "Species",
    y = "Number of MAGs",
    title = "Top 25 species represented in the MAG collection"
  ) +
  journal_theme


# ==========================================================
# 12. Taxonomic breadth
# ==========================================================

taxonomy_breadth <- tibble(
  Rank = c(
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species"
  ),
  
  Taxa = c(
    n_distinct(
      df$Phyla_grouped,
      na.rm = TRUE
    ),
    n_distinct(
      df$Class,
      na.rm = TRUE
    ),
    n_distinct(
      df$Order,
      na.rm = TRUE
    ),
    n_distinct(
      df$Family,
      na.rm = TRUE
    ),
    n_distinct(
      df$Genus,
      na.rm = TRUE
    ),
    n_distinct(
      df$Species,
      na.rm = TRUE
    )
  )
)


ggplot(
  taxonomy_breadth,
  aes(
    x = Rank,
    y = Taxa
  )
) +
  geom_col(
    width = 0.7,
    fill = "#0072B2"
  ) +
  labs(
    x = "Taxonomic rank",
    y = "Number of unique taxa",
    title = "Taxonomic breadth of the MAG collection"
  ) +
  journal_theme


# ==========================================================
# 13. Species redundancy
# ==========================================================

species_redundancy <- df %>%
  filter(!is.na(Species)) %>%
  group_by(Species) %>%
  summarise(
    MAGs = n_distinct(genome),
    .groups = "drop"
  ) %>%
  arrange(desc(MAGs))


head(
  species_redundancy,
  25
)


# ==========================================================
# 14. Combine main panels
# ==========================================================

grid.arrange(
  A,
  B,
  C,
  D,
  ncol = 2
)

