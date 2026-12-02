library(tidyverse)
library(ggplot2)
library(gridExtra)
library(patchwork)
# ============================================================
# 1. Read and prepare data
# ============================================================
dat <- read.csv("GTDB-tk_classifications.csv") %>%
  separate(
    classification,
    into = c("domain", "phylum", "class", "order",
             "family", "genus", "species"),
    sep = ";",
    fill = "right"
  ) %>%
  mutate(
    across(
      domain:species,
      ~ if_else(str_detect(.x, "__$"), NA_character_, .x)
    ),
    domain = str_remove(domain, "^d__")
  )
# ============================================================
# 2. Rarefaction function
# ============================================================
rarefy_taxa <- function(x, n_perm = 100) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NULL)
  }
  map_dfr(seq_len(n_perm), function(p) {
    shuffled <- sample(x)
    tibble(
      perm = p,
      n_mags = seq_along(shuffled),
      richness = cumsum(!duplicated(shuffled))
    )
  })
}
# ============================================================
# 3. General plotting settings
# ============================================================
levels_to_plot <- c(
  "phylum",
  "class",
  "order",
  "family",
  "genus",
  "species"
)
# Colour-blind-friendly palette
rank_cols <- c(
  phylum  = "#0072B2",
  class   = "#56B4E9",
  order   = "#009E73",
  family  = "#E69F00",
  genus   = "#D55E00",
  species = "#CC79A7"
)
# ============================================================
# 4. PANEL A — rarefaction by domain
# ============================================================
set.seed(42)
domains <- na.omit(unique(dat$domain))
curves_A <- expand_grid(
  domain = domains,
  rank = levels_to_plot
) %>%
  mutate(
    res = map2(domain, rank, function(d, r) {
      x <- dat %>%
        filter(domain == d) %>%
        pull(all_of(r))
      rarefy_taxa(x, n_perm = 100)
    })
  ) %>%
  unnest(res) %>%
  group_by(domain, rank, n_mags) %>%
  summarise(
    mean = mean(richness),
    lo = quantile(richness, 0.025),
    hi = quantile(richness, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    rank = factor(rank, levels = levels_to_plot)
  )
A <- ggplot(
  curves_A,
  aes(
    x = n_mags,
    y = mean,
    colour = rank,
    fill = rank
  )
) +
  # 95% confidence interval
  geom_ribbon(
    aes(ymin = lo, ymax = hi),
    alpha = 0.12,
    colour = NA
  ) +
  # Mean rarefaction curve
  geom_line(
    linewidth = 0.9
  ) +
  facet_wrap(
    ~ domain,
    scales = "free_y"
  ) +
  scale_colour_manual(
    values = rank_cols
  ) +
  scale_fill_manual(
    values = rank_cols
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.02, 0.03))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "Number of MAGs sampled",
    y = "Observed taxon richness",
    colour = "Taxonomic rank",
    fill = "Taxonomic rank",
    title = "A. Rarefaction curves across taxonomic ranks"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13,
      margin = margin(b = 10)
    ),
    axis.title = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(
      colour = "black",
      size = 10
    ),
    axis.ticks = element_line(
      linewidth = 0.4,
      colour = "black"
    ),
    strip.background = element_rect(
      fill = "grey95",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "bottom",
    legend.title = element_text(
      face = "bold"
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.key.width = unit(1.2, "cm"),
    panel.spacing = unit(1.2, "lines"),
    plot.margin = margin(
      8, 8, 8, 8
    )
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        linewidth = 1.5,
        alpha = 1
      )
    ),
    fill = "none"
  )
# ============================================================
# 5. PANEL B — rarefaction by sample site
# ============================================================
top_sites <- dat %>%
  filter(Sample_site != "Missing_data") %>%
  count(Sample_site, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(Sample_site)
print(top_sites)
dat_top <- dat %>%
  filter(Sample_site %in% top_sites)
set.seed(42)
curves_B <- expand_grid(
  site = top_sites,
  rank = levels_to_plot
) %>%
  mutate(
    res = map2(site, rank, function(s, r) {
      x <- dat_top %>%
        filter(Sample_site == s) %>%
        pull(all_of(r))
      rarefy_taxa(x, n_perm = 100)
    })
  ) %>%
  unnest(res) %>%
  group_by(site, rank, n_mags) %>%
  summarise(
    mean = mean(richness),
    lo = quantile(richness, 0.025),
    hi = quantile(richness, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    rank = factor(rank, levels = levels_to_plot)
  )
B <- ggplot(
  curves_B,
  aes(
    x = n_mags,
    y = mean,
    colour = rank,
    fill = rank
  )
) +
  # 95% confidence interval
  geom_ribbon(
    aes(ymin = lo, ymax = hi),
    alpha = 0.12,
    colour = NA
  ) +
  # Mean rarefaction curve
  geom_line(
    linewidth = 0.9
  ) +
  facet_wrap(
    ~ site,
    scales = "free"
  ) +
  scale_colour_manual(
    values = rank_cols
  ) +
  scale_fill_manual(
    values = rank_cols
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.02, 0.03))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "Number of MAGs sampled",
    y = "Observed taxon richness",
    colour = "Taxonomic rank",
    fill = "Taxonomic rank",
    title = "B. Rarefaction curves across the three most sampled sites"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13,
      margin = margin(b = 10)
    ),
    axis.title = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(
      colour = "black",
      size = 10
    ),
    axis.ticks = element_line(
      linewidth = 0.4,
      colour = "black"
    ),
    strip.background = element_rect(
      fill = "grey95",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "bottom",
    legend.title = element_text(
      face = "bold"
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.key.width = unit(1.2, "cm"),
    panel.spacing = unit(1.2, "lines"),
    plot.margin = margin(
      8, 8, 8, 8
    )
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        linewidth = 1.5,
        alpha = 1
      )
    ),
    fill = "none"
  )
# ============================================================
# 6. Combine panels
# ============================================================
figure <- A / B +
  plot_layout(
    heights = c(1, 1)
  )
# Display
figure
# ============================================================
# 7. Export publication-quality versions
# ============================================================
ggsave(
  "rarefaction_curves.pdf",
  figure,
  width = 8.5,
  height = 10,
  units = "in",
  device = cairo_pdf
)
ggsave(
  "rarefaction_curves.png",
  figure,
  width = 8.5,
  height = 10,
  units = "in",
  dpi = 600
)

# ============================================================
# 8. iNEXT: asymptotic richness, completeness & sampling effort
#    (addresses reviewer comment on Panel B / per-site analysis)
#    Requires: install.packages("iNEXT")  — version ≥ 3.0
# ============================================================
library(iNEXT)

# Taxonomic ranks to assess (the ones mentioned in the text)
ranks_inext <- c("family", "genus", "species")

# Build an abundance-based frequency vector for iNEXT:
# each element = number of MAGs assigned to that taxon at the site.
make_freq_vec <- function(site_name, rank_col) {
  dat %>%
    filter(Sample_site == site_name) %>%
    pull(all_of(rank_col)) %>%
    na.omit() %>%
    table() %>%
    as.integer()
}

# Run iNEXT with extrapolation to 5× the observed sample size.
# endpoint = 5× gives enough headroom to reach the 95% target even
# for poorly-sampled assemblages.
run_inext <- function(freq_vec) {
  if (length(freq_vec) < 2) return(NULL)
  tryCatch(
    iNEXT(
      list(x    = freq_vec),
      q         = 0,            # q = 0 → taxon richness
      datatype  = "abundance",
      endpoint  = 5 * sum(freq_vec),
      nboot     = 200
    ),
    error = function(e) NULL
  )
}

set.seed(42)
inext_res <- expand_grid(site = top_sites, rank = ranks_inext) %>%
  mutate(
    freq = map2(site, rank, make_freq_vec),
    obj  = map(freq,  run_inext)
  )

# ── Table 1: Asymptotic richness & sample completeness ───────
# Completeness = observed richness / estimated asymptotic richness × 100
asym_df <- inext_res %>%
  filter(!map_lgl(obj, is.null)) %>%
  mutate(
    ae = map(obj, ~ .x$AsyEst %>%
               filter(Diversity == "Species richness"))
  ) %>%
  unnest(ae) %>%
  transmute(
    Site              = site,
    Rank              = factor(rank, levels = ranks_inext),
    Obs_richness      = Observed,
    Est_richness      = round(Estimator,   1),
    Est_SE            = round(s.e.,        1),
    CI_lower          = round(LCL,         1),
    CI_upper          = round(UCL,         1),
    Completeness_pct  = round(100 * Observed / Estimator, 1)
  ) %>%
  arrange(Rank, Site)

print(asym_df)
write_csv(asym_df, "asymptotic_richness_completeness.csv")

# ── Table 2: MAGs needed to reach 95 % of estimated richness ─
effort_df <- inext_res %>%
  filter(!map_lgl(obj, is.null)) %>%
  mutate(
    obs_n     = map_int(freq, sum),
    est_rich  = map_dbl(obj, ~ .x$AsyEst %>%
                          filter(Diversity == "Species richness") %>%
                          pull(Estimator)),
    target_95 = 0.95 * est_rich,
    
    # Find the smallest extrapolated sample size where qD ≥ 95% target
    mags_to_95 = map2_int(obj, target_95, function(o, tgt) {
      sb <- o$iNextEst$size_based %>%          # iNEXT ≥ 3.0 name
        filter(Order.q == 0)                   # richness only
      hit <- sb %>%
        filter(qD >= tgt) %>%
        slice_min(m, n = 1, with_ties = FALSE)
      if (nrow(hit) == 0) NA_integer_          # 5× not enough — flag it
      else as.integer(ceiling(hit$m))
    }),
    
    extra_needed = map2_int(mags_to_95, obs_n, function(m, n) {
      if (is.na(m)) NA_integer_ else pmax(0L, m - n)
    })
  ) %>%
  transmute(
    Site              = site,
    Rank              = factor(rank, levels = ranks_inext),
    Obs_MAGs          = obs_n,
    Est_richness      = round(est_rich,  1),
    Target_95pct      = round(target_95, 1),
    MAGs_for_95pct    = mags_to_95,     # NA means >5× still not enough
    Extra_MAGs_needed = extra_needed
  ) %>%
  arrange(Rank, Site)

print(effort_df)
write_csv(effort_df, "sampling_effort_95pct.csv")

# How many singleton families at each site?
# Chao1 inflates the asymptote if there are many n=1 taxa
dat %>%
  filter(Sample_site %in% top_sites, !is.na(family)) %>%
  count(Sample_site, family) %>%
  group_by(Sample_site) %>%
  summarise(
    total_families   = n(),
    singleton_fams   = sum(n == 1),
    pct_singletons   = round(100 * singleton_fams / total_families, 1)
  )

