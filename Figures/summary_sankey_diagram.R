# Sankey diagram for data summary:
# read in packages
library(dplyr)
library(stringr)
library(tidyr)
library(plotly)


# read in data
df <- read.csv("Summary_of_data.csv")

## ---------------------------------------------------------------
## 1. Recode. Quality/Host/Site are NA whenever the row shouldn't
##    continue past that stage -- that's what lets the flow "stop"
##    in the final plot instead of being forced through every axis.
## ---------------------------------------------------------------
sankey_data <- df %>%
  mutate(
    Published = case_when(
      str_to_lower(Published_or_not) == "yes" ~ "Published",
      str_to_lower(Published_or_not) == "no"  ~ "Unpublished",
      TRUE ~ "Unknown"
    ),
    
    Representative = if_else(
      !is.na(representatives_clean), "Representative", "Non-representative"
    ),
    
    # Only representative rows get a Quality label; everyone else is NA
    # (and therefore excluded from the next link table -> flow ends here)
    Quality = case_when(
      Representative != "Representative" ~ NA_character_,
      !is.na(Med_high_rep)               ~ "Medium/High",
      TRUE                                ~ "Poor"
    ),
    
    # Only Medium/High rows get a Host / Site label
    Host_sankey = case_when(
      is.na(Quality) | Quality != "Medium/High" ~ NA_character_,
      is.na(Host)          ~ "Unknown",
      Host == "No_data"    ~ "Unknown ruminant host",
      TRUE                 ~ Host
    ),
    Site_sankey = case_when(
      is.na(Quality) | Quality != "Medium/High" ~ NA_character_,
      is.na(Sample_site)         ~ "Unknown",
      Sample_site == "No_data"   ~ "Unknown sample site",
      TRUE                       ~ Sample_site
    )
  )

## ---------------------------------------------------------------
## 1b. Collapse rare Host/Site categories into "Other" so the plot
##     isn't cluttered with dozens of tiny, overlapping labels.
## ---------------------------------------------------------------
MIN_N <- 500

collapse_rare <- function(x, min_n = MIN_N) {
  counts <- table(x, useNA = "no")
  rare   <- names(counts)[counts < min_n]
  if_else(x %in% rare, "Other", x)
}

sankey_data <- sankey_data %>%
  mutate(
    Host_sankey = collapse_rare(Host_sankey),
    Site_sankey = collapse_rare(Site_sankey)
  )

## ---------------------------------------------------------------
## 2. Node table: one row per (stage, label). Stage order = column
##    order below, which fixes the left-to-right position.
## ---------------------------------------------------------------
order_with_other_last <- function(x) {
  x <- unique(x)
  c(sort(x[x != "Other"]), if ("Other" %in% x) "Other")
}

stage_levels <- list(
  Published      = c("Published", "Unpublished"),
  Representative = c("Representative", "Non-representative"),
  Quality        = c("Medium/High", "Poor"),
  Host           = order_with_other_last(na.omit(sankey_data$Host_sankey)),
  Site           = order_with_other_last(na.omit(sankey_data$Site_sankey))
)

nodes <- bind_rows(lapply(names(stage_levels), function(s) {
  tibble(stage = s, label = stage_levels[[s]])
})) %>%
  mutate(id = row_number() - 1)  # plotly node indices are 0-based


stage_order <- names(stage_levels)
stage_x <- setNames(seq(0, 1, length.out = length(stage_order)), stage_order)
stage_x[1]                    <- 0.001  # plotly dislikes exact 0/1
stage_x[length(stage_order)]  <- 0.999

nodes <- nodes %>%
  mutate(x = stage_x[stage])

get_id <- function(stage_name, label_vec) {
  tibble(label = label_vec) %>%
    left_join(nodes %>% filter(stage == stage_name), by = "label") %>%
    pull(id)
}

## ---------------------------------------------------------------
## 3. Link tables -- one per transition.
## ---------------------------------------------------------------
link1 <- sankey_data %>%
  count(Published, Representative, name = "value") %>%
  transmute(
    source = get_id("Published", Published),
    target = get_id("Representative", Representative),
    value,
    flow = Representative
  )

link2 <- sankey_data %>%
  filter(Representative == "Representative") %>%
  count(Representative, Quality, name = "value") %>%
  transmute(
    source = get_id("Representative", Representative),
    target = get_id("Quality", Quality),
    value,
    flow = Quality
  )

link3 <- sankey_data %>%
  filter(Quality == "Medium/High") %>%
  count(Quality, Host_sankey, name = "value") %>%
  transmute(
    source = get_id("Quality", Quality),
    target = get_id("Host", Host_sankey),
    value,
    flow = "Medium/High"
  )

link4 <- sankey_data %>%
  filter(Quality == "Medium/High") %>%
  count(Host_sankey, Site_sankey, name = "value") %>%
  transmute(
    source = get_id("Host", Host_sankey),
    target = get_id("Site", Site_sankey),
    value,
    flow = "Medium/High"
  )

links <- bind_rows(link1, link2, link3, link4)

## ---------------------------------------------------------------
## 3b. y positions
## ---------------------------------------------------------------
outflow <- links %>% group_by(source) %>% summarise(out = sum(value), .groups = "drop")
inflow  <- links %>% group_by(target) %>% summarise(inn = sum(value), .groups = "drop")

nodes <- nodes %>%
  left_join(outflow, by = c("id" = "source")) %>%
  left_join(inflow,  by = c("id" = "target")) %>%
  mutate(weight = coalesce(out, inn, 0)) %>%
  select(-out, -inn) %>%
  group_by(stage) %>%
  mutate(
    stage_total = sum(weight),
    cum_before  = cumsum(lag(weight, default = 0)),
    y_center    = (cum_before + weight / 2) / stage_total,
    # keep a small margin so nodes don't get clipped at the very top/bottom
    y = 0.02 + y_center * 0.96
  ) %>%
  ungroup() %>%
  select(-stage_total, -cum_before, -y_center) %>%
  # show the absolute count on every node, e.g. "Representative (79,864)"
  mutate(label_display = paste0(label, " (", format(weight, big.mark = ",", scientific = FALSE), ")"))

## ---------------------------------------------------------------
## 4. Colour links by their category
## ---------------------------------------------------------------
flow_colors <- c(
  "Representative"      = "grey70",
  "Non-representative"  = "#66c2a5",  # green  = drops out, not representative
  "Medium/High"         = "#fc8d62",  # red/orange = carries all the way through
  "Poor"     = "#8da0cb"   # blue = drops out, low quality
)

links$color <- adjustcolor(flow_colors[links$flow], alpha.f = 0.55)

## ---------------------------------------------------------------
## 5. Plot
## ---------------------------------------------------------------
plot_ly(
  type = "sankey",
  orientation = "h",
  arrangement = "fixed",  
  node = list(
    label = nodes$label_display,
    x = nodes$x,
    y = nodes$y,
    pad = 20,
    thickness = 16,
    color = "grey85",
    line = list(color = "black", width = 0.3)
  ),
  link = list(
    source = links$source,
    target = links$target,
    value  = links$value,
    color  = links$color
  )
) %>%
  layout(
    title = "MAGs: publication -> representativeness -> quality -> host -> sample site",
    font = list(size = 13),
    height = 900  
  )

