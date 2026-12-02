library(tidyverse)
library(patchwork)

# ── 0. Configuration ----------------------------------------------------------


# Output
OUT_PDF  <- "ARG_heatmap_panel.pdf"
OUT_TIFF <- "ARG_heatmap_panel.tiff"

# Top N phyla to display (phylum panel can get crowded)
TOP_N_PHYLA <- 15

# Split combined drug classes (e.g. "LINCOSAMIDE/MACROLIDE/STREPTOGRAMIN")?
# TRUE  → each gene counted once per constituent class (more complete)
# FALSE → keep combined string as-is (simpler but long labels)
SPLIT_DRUG_CLASSES <- TRUE


# ── 1. Load data --------------------------------------------------------------

ncbi_raw <- read.csv("NCBI_results.csv")
resf_raw <- read.csv("resfinder_results.csv")

# ── 2. Clean and harmonise ----------------------------------------------------

strip_gtdb_prefix <- function(x) stringr::str_remove(x, "^[a-z]__")

# Handle both "No_data" and Excel's "#N/A" as missing
clean_shared_cols <- function(df) {
  df %>%
    mutate(
      Phylum      = strip_gtdb_prefix(Phylum),
      Animal      = if_else(Animal      %in% c("No_data", "#N/A", "NA"), NA_character_, Animal),
      Sample_site = if_else(Sample_site %in% c("No_data", "#N/A", "NA"), NA_character_, Sample_site)
    )
}

ncbi <- ncbi_raw %>%
  clean_shared_cols() %>%
  rename(genome_id = genome_ID) %>%
  rename(gene = ARG)

# ResFinder: standardise column names
resf <- resf_raw %>%
  clean_shared_cols() %>%
  rename(
    genome_id = Sample,
    gene      = Resistance_gene
  )


# ── 3. Derive Drug_class for each tool independently -------------------------

# NCBI: split combined classes (e.g. "LINCOSAMIDE/MACROLIDE/STREPTOGRAMIN")
if (SPLIT_DRUG_CLASSES) {
  ncbi <- ncbi %>%
    separate_rows(Drug_class, sep = "/")
}

# ResFinder: map Phenotype (individual antibiotic names) → drug class.
# Each Phenotype entry is a comma-separated list of specific antibiotics.
# This lookup covers the antibiotics ResFinder commonly reports.
resf_phenotype_lookup <- c(
  # TETRACYCLINE
  "Tetracycline"         = "TETRACYCLINE",
  "Doxycycline"          = "TETRACYCLINE",
  "Minocycline"          = "TETRACYCLINE",
  "Oxytetracycline"      = "TETRACYCLINE",
  "Chlortetracycline"    = "TETRACYCLINE",
  "Tigecycline"          = "TETRACYCLINE",
  # MACROLIDE
  "Erythromycin"         = "MACROLIDE",
  "Azithromycin"         = "MACROLIDE",
  "Clarithromycin"       = "MACROLIDE",
  "Roxithromycin"        = "MACROLIDE",
  "Spiramycin"           = "MACROLIDE",
  "Oleandomycin"         = "MACROLIDE",
  "Tylosin"              = "MACROLIDE",
  "Tilmicosin"           = "MACROLIDE",
  "Tulathromycin"        = "MACROLIDE",
  "Carbomycin"           = "MACROLIDE",
  "Leucomycin"           = "MACROLIDE",
  "Josamycin"            = "MACROLIDE",
  "Telithromycin"        = "MACROLIDE",
  # LINCOSAMIDE
  "Lincomycin"           = "LINCOSAMIDE",
  "Clindamycin"          = "LINCOSAMIDE",
  "Pirlimycin"           = "LINCOSAMIDE",
  # STREPTOGRAMIN
  "Quinupristin"         = "STREPTOGRAMIN",
  "Dalfopristin"         = "STREPTOGRAMIN",
  "Pristinamycin IA"     = "STREPTOGRAMIN",
  "Pristinamycin IIA"    = "STREPTOGRAMIN",
  "Virginiamycin S"      = "STREPTOGRAMIN",
  "Virginiamycin M"      = "STREPTOGRAMIN",
  "Streptogramin A"      = "STREPTOGRAMIN",
  "Streptogramin B"      = "STREPTOGRAMIN",
  # AMINOGLYCOSIDE
  "Kanamycin"            = "AMINOGLYCOSIDE",
  "Streptomycin"         = "AMINOGLYCOSIDE",
  "Gentamicin"           = "AMINOGLYCOSIDE",
  "Tobramycin"           = "AMINOGLYCOSIDE",
  "Neomycin"             = "AMINOGLYCOSIDE",
  "Spectinomycin"        = "AMINOGLYCOSIDE",
  "Amikacin"             = "AMINOGLYCOSIDE",
  "Apramycin"            = "AMINOGLYCOSIDE",
  "Hygromycin"           = "AMINOGLYCOSIDE",
  "Sisomicin"            = "AMINOGLYCOSIDE",
  "Netilmicin"           = "AMINOGLYCOSIDE",
  "Dibekacin"            = "AMINOGLYCOSIDE",
  "Paromomycin"          = "AMINOGLYCOSIDE",
  "Ribostamycin"         = "AMINOGLYCOSIDE",
  "Butirosin"            = "AMINOGLYCOSIDE",
  # BETA-LACTAM
  "Ampicillin"           = "BETA-LACTAM",
  "Amoxicillin"          = "BETA-LACTAM",
  "Cefotaxime"           = "BETA-LACTAM",
  "Cephalothin"          = "BETA-LACTAM",
  "Piperacillin"         = "BETA-LACTAM",
  "Penicillin"           = "BETA-LACTAM",
  "Oxacillin"            = "BETA-LACTAM",
  "Cefoxitin"            = "BETA-LACTAM",
  "Cefuroxime"           = "BETA-LACTAM",
  "Ceftriaxone"          = "BETA-LACTAM",
  "Imipenem"             = "BETA-LACTAM",
  "Meropenem"            = "BETA-LACTAM",
  "Ertapenem"            = "BETA-LACTAM",
  "Aztreonam"            = "BETA-LACTAM",
  "Cefepime"             = "BETA-LACTAM",
  "Cefazolin"            = "BETA-LACTAM",
  "Ceftazidime"          = "BETA-LACTAM",
  "Methicillin"          = "BETA-LACTAM",
  "Cloxacillin"          = "BETA-LACTAM",
  "Dicloxacillin"        = "BETA-LACTAM",
  # TRIMETHOPRIM
  "Trimethoprim"         = "TRIMETHOPRIM",
  # SULFONAMIDE
  "Sulfamethoxazole"     = "SULFONAMIDE",
  "Sulfisoxazole"        = "SULFONAMIDE",
  "Sulfonamide"          = "SULFONAMIDE",
  "Sulfadiazine"         = "SULFONAMIDE",
  "Sulfadimethoxine"     = "SULFONAMIDE",
  # PHENICOL
  "Chloramphenicol"      = "PHENICOL",
  "Florfenicol"          = "PHENICOL",
  "Thiamphenicol"        = "PHENICOL",
  # NITROIMIDAZOLE
  "Metronidazole"        = "NITROIMIDAZOLE",
  "Tinidazole"           = "NITROIMIDAZOLE",
  "Ornidazole"           = "NITROIMIDAZOLE",
  "Secnidazole"          = "NITROIMIDAZOLE",
  # QUINOLONE
  "Ciprofloxacin"        = "QUINOLONE",
  "Nalidixic acid"       = "QUINOLONE",
  "Norfloxacin"          = "QUINOLONE",
  "Enrofloxacin"         = "QUINOLONE",
  "Flumequine"           = "QUINOLONE",
  "Ofloxacin"            = "QUINOLONE",
  "Levofloxacin"         = "QUINOLONE",
  "Moxifloxacin"         = "QUINOLONE",
  "Gatifloxacin"         = "QUINOLONE",
  "Marbofloxacin"        = "QUINOLONE",
  "Danofloxacin"         = "QUINOLONE",
  "Difloxacin"           = "QUINOLONE",
  "Sarafloxacin"         = "QUINOLONE",
  # GLYCOPEPTIDE
  "Vancomycin"           = "GLYCOPEPTIDE",
  "Teicoplanin"          = "GLYCOPEPTIDE",
  "Avoparcin"            = "GLYCOPEPTIDE",
  # PLEUROMUTILIN
  "Tiamulin"             = "PLEUROMUTILIN",
  "Valnemulin"           = "PLEUROMUTILIN",
  "Retapamulin"          = "PLEUROMUTILIN",
  # OXAZOLIDINONE
  "Linezolid"            = "OXAZOLIDINONE",
  "Tedizolid"            = "OXAZOLIDINONE",
  # FOSFOMYCIN
  "Fosfomycin"           = "FOSFOMYCIN",
  # NITROFURAN
  "Nitrofurantoin"       = "NITROFURAN",
  "Furazolidone"         = "NITROFURAN",
  "Nitrofurazone"        = "NITROFURAN",
  # RIFAMYCIN
  "Rifampicin"           = "RIFAMYCIN",
  "Rifampin"             = "RIFAMYCIN",
  "Rifaximin"            = "RIFAMYCIN",
  # STREPTOTHRICIN
  "Streptothricin"       = "STREPTOTHRICIN",
  "Nourseothricin"       = "STREPTOTHRICIN",
  # QUATERNARY AMMONIUM
  "Benzalkonium chloride" = "QUATERNARY AMMONIUM",
  # FUSIDIC ACID
  "Fusidic acid"         = "FUSIDIC ACID",
  # MUPIROCIN
  "Mupirocin"            = "MUPIROCIN",
  # BACITRACIN
  "Bacitracin"           = "BACITRACIN"
)

# Split Phenotype into one antibiotic per row, map to drug class, deduplicate
resf <- resf %>%
  separate_rows(Phenotype, sep = ",\\s*") %>%
  mutate(Drug_class = resf_phenotype_lookup[Phenotype]) %>%
  # Keep only rows where the antibiotic was recognised
  filter(!is.na(Drug_class)) %>%
  # Each genome × drug class combination counted once (avoid duplication
  # when multiple antibiotics from the same class appear in one Phenotype)
  distinct(genome_id, gene, Drug_class, Animal, Sample_site, Phylum)

# Report any antibiotics not in the lookup (add them above if needed)
unmatched_ab <- resf_raw %>%
  rename(gene = Resistance_gene) %>%
  separate_rows(Phenotype, sep = ",\\s*") %>%
  filter(!Phenotype %in% names(resf_phenotype_lookup)) %>%
  distinct(Phenotype) %>%
  pull(Phenotype)
if (length(unmatched_ab) > 0) {
  message("Unrecognised ResFinder phenotype terms (not mapped to a drug class):\n  ",
          paste(unmatched_ab, collapse = "\n  "))
}


# ── 5. Summarise: unique genomes per Drug_class × grouping variable -----------

# Returns a tidy data frame with columns: Drug_class, group, n_genomes
summarise_genomes <- function(df, x_var) {
  df %>%
    filter(!is.na(!!sym(x_var)), !is.na(Drug_class)) %>%
    group_by(Drug_class, group = !!sym(x_var)) %>%
    summarise(n_genomes = n_distinct(genome_id), .groups = "drop")
}

ncbi_animal  <- summarise_genomes(ncbi, "Animal")
ncbi_site    <- summarise_genomes(ncbi, "Sample_site")
ncbi_phylum  <- summarise_genomes(ncbi, "Phylum")

resf_animal  <- summarise_genomes(resf, "Animal")
resf_site    <- summarise_genomes(resf, "Sample_site")
resf_phylum  <- summarise_genomes(resf, "Phylum")


# ── 6. Restrict phylum panel to top N phyla ----------------------------------

top_phyla <- bind_rows(ncbi_phylum, resf_phylum) %>%
  group_by(group) %>%
  summarise(total = sum(n_genomes), .groups = "drop") %>%
  slice_max(total, n = TOP_N_PHYLA, with_ties = FALSE) %>%
  pull(group)

ncbi_phylum <- filter(ncbi_phylum, group %in% top_phyla)
resf_phylum <- filter(resf_phylum, group %in% top_phyla)


# ── 7. Drug class ordering — separate per tool (independent nomenclature) -----
# Each tool's y-axis is ordered by that tool's own prevalence totals.

ncbi_drug_order <- bind_rows(ncbi_animal, ncbi_site, ncbi_phylum) %>%
  group_by(Drug_class) %>%
  summarise(total = sum(n_genomes), .groups = "drop") %>%
  arrange(total) %>%     # ascending → most common at top of y-axis
  pull(Drug_class)

resf_drug_order <- bind_rows(resf_animal, resf_site, resf_phylum) %>%
  group_by(Drug_class) %>%
  summarise(total = sum(n_genomes), .groups = "drop") %>%
  arrange(total) %>%
  pull(Drug_class)


# ── 8. Journal-ready theme ---------------------------------------------------

theme_arg_heatmap <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 6.5),
      axis.text.y      = element_text(size = 6.5),
      axis.title.x     = element_text(size = 7.5, margin = margin(t = 3)),
      axis.title.y     = element_text(size = 7.5, margin = margin(r = 3)),
      legend.title     = element_text(size = 7),
      legend.text      = element_text(size = 6.5),
      legend.key.size  = unit(0.3, "cm"),
      legend.margin    = margin(0, 0, 0, 2),
      plot.title       = element_text(size = 8, face = "bold",
                                      margin = margin(b = 4)),
      panel.border     = element_rect(colour = "grey40", fill = NA,
                                      linewidth = 0.4),
      plot.margin      = margin(4, 6, 4, 4)
    )
}


# ── 9. Heatmap factory -------------------------------------------------------

make_heatmap <- function(df,
                         title,
                         x_label,
                         drug_levels,
                         show_legend  = FALSE,
                         show_y_axis  = TRUE,
                         max_fill     = NULL) {
  
  df_plot <- df %>%
    mutate(Drug_class = factor(Drug_class, levels = drug_levels))
  
  # Shared fill scale limits across all panels for direct comparability;
  # set max_fill to the global maximum if you want this.
  fill_limits <- if (!is.null(max_fill)) c(1, max_fill) else c(1, NA)
  
  p <- ggplot(df_plot, aes(x = group, y = Drug_class, fill = n_genomes)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    scale_fill_distiller(
      palette   = "YlOrRd",
      direction = 1,
      name      = "Genomes\n(n)",
      na.value  = "grey94",
      limits    = fill_limits,
      trans     = "log1p",
      breaks    = c(1, 5, 25, 100, 500),
      labels    = c("1", "5", "25", "100", "500")
    ) +
    scale_x_discrete(expand = expansion(0)) +
    scale_y_discrete(expand = expansion(0)) +
    labs(
      title = title,
      x     = x_label,
      y     = if (show_y_axis) "Drug class" else NULL
    ) +
    theme_arg_heatmap()
  
  if (!show_legend) {
    p <- p + guides(fill = "none")
  }
  
  if (!show_y_axis) {
    p <- p + theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  
  p
}


# ── 10. Build the 6 panels ---------------------------------------------------
# Layout: 2 rows (tool) × 3 columns (grouping)
# Each row uses its own drug class order and its own colour scale max,
# because the two tools use independent drug class nomenclature.

ncbi_max <- bind_rows(ncbi_animal, ncbi_site, ncbi_phylum) %>%
  pull(n_genomes) %>% max()

resf_max <- bind_rows(resf_animal, resf_site, resf_phylum) %>%
  pull(n_genomes) %>% max()

p1 <- make_heatmap(ncbi_animal,  "A.  NCBI AMRFinder+\nRuminant host",
                   "Host",      ncbi_drug_order, show_legend = FALSE, show_y_axis = TRUE,
                   max_fill = ncbi_max)

p2 <- make_heatmap(ncbi_site,   "B.  NCBI AMRFinder+\nBody site",
                   "Body site", ncbi_drug_order, show_legend = FALSE, show_y_axis = FALSE,
                   max_fill = ncbi_max)

p3 <- make_heatmap(ncbi_phylum, "C  NCBI AMRFinder+\nPhylum",
                   "Phylum",    ncbi_drug_order, show_legend = TRUE,  show_y_axis = FALSE,
                   max_fill = ncbi_max)

p4 <- make_heatmap(resf_animal,  "D.  ResFinder\nRuminant host",
                   "Host",      resf_drug_order, show_legend = FALSE, show_y_axis = TRUE,
                   max_fill = resf_max)

p5 <- make_heatmap(resf_site,   "E.  ResFinder\nBody site",
                   "Body site", resf_drug_order, show_legend = FALSE, show_y_axis = FALSE,
                   max_fill = resf_max)

p6 <- make_heatmap(resf_phylum, "F.  ResFinder\nPhylum",
                   "Phylum",    resf_drug_order, show_legend = TRUE,  show_y_axis = FALSE,
                   max_fill = resf_max)


# ── 11. Assemble panel with patchwork ----------------------------------------
# The two tools have independent colour scales, so legends are kept per-row.

panel <- (p1 | p2 | p3) /
  (p4 | p5 | p6) &
  theme(
    legend.position      = "right",
    legend.justification = "top"
  )


# ── 12. Save -----------------------------------------------------------------
# Width 180 mm = 1-column Nature/Elsevier width; adjust as required by journal

ggsave(
  OUT_PDF,
  plot   = panel,
  width  = 190, height = 140,
  units  = "mm",
  device = cairo_pdf   # better font/vector rendering for PDFs
)

ggsave(
  OUT_TIFF,
  plot        = panel,
  width       = 190, height = 140,
  units       = "mm",
  dpi         = 300,
  compression = "lzw"
)

message("Saved: ", OUT_PDF, " and ", OUT_TIFF)




# ── 1b. Load denominator table -----------------------------------------------

summary_df <- read.csv("Summary_of_data.csv")

# Adjust the genome-ID column name if needed (assumed: representatives_clean)
GENOME_ID_COL <- "representatives_clean"

denom_animal <- summary_df %>%
  mutate(Animal = if_else(Host %in% c("No_data", "#N/A", "NA"), NA_character_, Host)) %>%
  filter(!is.na(Animal)) %>%
  group_by(group = Animal) %>%
  summarise(total_genomes = n_distinct(.data[[GENOME_ID_COL]]), .groups = "drop")

denom_site <- summary_df %>%
  mutate(Sample_site = if_else(Sample_site %in% c("No_data", "#N/A", "NA"),
                               NA_character_, Sample_site)) %>%
  filter(!is.na(Sample_site)) %>%
  group_by(group = Sample_site) %>%
  summarise(total_genomes = n_distinct(.data[[GENOME_ID_COL]]), .groups = "drop")

# Phylum isn't in Summary_of_data.csv, so derive from the ARG data themselves
# (counts all genomes that appear in either tool's results)
denom_phylum_raw <- bind_rows(
  ncbi_raw %>% rename(genome_id = genome_ID) %>%
    mutate(Phylum = strip_gtdb_prefix(Phylum)) %>%
    select(genome_id, Phylum),
  resf_raw %>% rename(genome_id = Sample) %>%
    mutate(Phylum = strip_gtdb_prefix(Phylum)) %>%
    select(genome_id, Phylum)
) %>%
  filter(!is.na(Phylum), Phylum != "", !Phylum %in% c("No_data", "#N/A", "NA")) %>%
  distinct(genome_id, Phylum)

denom_phylum <- denom_phylum_raw %>%
  group_by(group = Phylum) %>%
  summarise(total_genomes = n_distinct(genome_id), .groups = "drop")


# ── 5b. Compute prevalence (normalised by total genomes per group) -----------

add_prevalence <- function(df, denom_df) {
  df %>%
    left_join(denom_df, by = "group") %>%
    mutate(prevalence = n_genomes / total_genomes * 100)  # percentage
}

ncbi_animal_p <- add_prevalence(ncbi_animal, denom_animal)
ncbi_site_p   <- add_prevalence(ncbi_site,   denom_site)
ncbi_phylum_p <- add_prevalence(ncbi_phylum, denom_phylum)

resf_animal_p <- add_prevalence(resf_animal, denom_animal)
resf_site_p   <- add_prevalence(resf_site,   denom_site)
resf_phylum_p <- add_prevalence(resf_phylum, denom_phylum)

# Sanity check — flag any groups with no denominator match
missing_denoms <- bind_rows(
  ncbi_animal_p %>% filter(is.na(total_genomes)) %>% mutate(src = "ncbi_animal"),
  ncbi_site_p   %>% filter(is.na(total_genomes)) %>% mutate(src = "ncbi_site"),
  resf_animal_p %>% filter(is.na(total_genomes)) %>% mutate(src = "resf_animal"),
  resf_site_p   %>% filter(is.na(total_genomes)) %>% mutate(src = "resf_site")
)
if (nrow(missing_denoms) > 0) {
  message("Groups with no denominator match (check name spelling):\n",
          paste(unique(paste(missing_denoms$src, missing_denoms$group)), collapse = "\n  "))
}

make_heatmap <- function(df,
                         title,
                         x_label,
                         drug_levels,
                         fill_var     = "n_genomes",   # <-- new argument
                         show_legend  = FALSE,
                         show_y_axis  = TRUE,
                         max_fill     = NULL) {
  
  df_plot <- df %>%
    mutate(
      Drug_class = factor(Drug_class, levels = drug_levels),
      fill_value = .data[[fill_var]]
    )
  
  if (fill_var == "prevalence") {
    fill_scale <- scale_fill_distiller(
      palette   = "YlOrRd",
      direction = 1,
      name      = "Prevalence\n(%)",
      na.value  = "grey94",
      limits    = c(0, max_fill),
      breaks    = c(0, 10, 25, 50, 75, 100),
      labels    = c("0", "10", "25", "50", "75", "100")
    )
  } else {
    fill_limits <- if (!is.null(max_fill)) c(1, max_fill) else c(1, NA)
    fill_scale <- scale_fill_distiller(
      palette   = "YlOrRd",
      direction = 1,
      name      = "Genomes\n(n)",
      na.value  = "grey94",
      limits    = fill_limits,
      trans     = "log1p",
      breaks    = c(1, 5, 25, 100, 500),
      labels    = c("1", "5", "25", "100", "500")
    )
  }
  
  p <- ggplot(df_plot, aes(x = group, y = Drug_class, fill = fill_value)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    fill_scale +
    scale_x_discrete(expand = expansion(0)) +
    scale_y_discrete(expand = expansion(0)) +
    labs(
      title = title,
      x     = x_label,
      y     = if (show_y_axis) "Drug class" else NULL
    ) +
    theme_arg_heatmap()
  
  if (!show_legend) p <- p + guides(fill = "none")
  if (!show_y_axis) p <- p + theme(axis.text.y = element_blank(),
                                   axis.ticks.y = element_blank())
  p
}

ncbi_max_p <- 100  # percentage scale always 0–100
resf_max_p <- 100

p1p <- make_heatmap(ncbi_animal_p,  "A.  NCBI AMRFinder+\nRuminant host",
                    "Host",      ncbi_drug_order, fill_var = "prevalence",
                    show_legend = FALSE, show_y_axis = TRUE,  max_fill = ncbi_max_p)
p2p <- make_heatmap(ncbi_site_p,    "B.  NCBI AMRFinder+\nBody site",
                    "Body site", ncbi_drug_order, fill_var = "prevalence",
                    show_legend = FALSE, show_y_axis = FALSE, max_fill = ncbi_max_p)
p3p <- make_heatmap(ncbi_phylum_p,  "C.  NCBI AMRFinder+\nPhylum",
                    "Phylum",    ncbi_drug_order, fill_var = "prevalence",
                    show_legend = TRUE,  show_y_axis = FALSE, max_fill = ncbi_max_p)
p4p <- make_heatmap(resf_animal_p,  "D.  ResFinder\nRuminant host",
                    "Host",      resf_drug_order, fill_var = "prevalence",
                    show_legend = FALSE, show_y_axis = TRUE,  max_fill = resf_max_p)
p5p <- make_heatmap(resf_site_p,    "E.  ResFinder\nBody site",
                    "Body site", resf_drug_order, fill_var = "prevalence",
                    show_legend = FALSE, show_y_axis = FALSE, max_fill = resf_max_p)
p6p <- make_heatmap(resf_phylum_p,  "F.  ResFinder\nPhylum",
                    "Phylum",    resf_drug_order, fill_var = "prevalence",
                    show_legend = TRUE,  show_y_axis = FALSE, max_fill = resf_max_p)

panel_norm <- (p1p | p2p | p3p) /
  (p4p | p5p | p6p) &
  theme(legend.position = "right", legend.justification = "top")

ggsave("ARG_heatmap_panel_normalised.pdf",
       plot = panel_norm, width = 190, height = 140, units = "mm",
       device = cairo_pdf)
ggsave("ARG_heatmap_panel_normalised.tiff",
       plot = panel_norm, width = 190, height = 140, units = "mm",
       dpi = 300, compression = "lzw")

message("Saved normalised panel.")
