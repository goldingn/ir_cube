# Figures of the check panel (R/check_hut_model.R panel) of the final model,
# from its results (temporary/hut_model/results/check_panel.csv): grids of the
# tests' Kolmogorov-Smirnov p-values, printed in square cells; cells of a grid
# with no test are outlined in light grey.
#   check_panel_primary.png: the primary tests, one grid per model component
#     (rows the test's grouping, columns the outcomes).
#   check_panel_grid.png: the exploratory tests, one grid per family (rows the
#     grouping variable and level, columns the outcomes the family has; feeding
#     success labelled "Success").
#   Rscript R/fig_hut_check_panel.R
suppressMessages(library(tidyverse))
source("R/hut_model_functions.R")
tests <- read_csv(step_file("check_panel.csv"), show_col_types = FALSE)
thr_adj <- tests$thr_adj[1]
fams <- c(
  "Counts left out",
  "Arm",
  "Against control",
  "Between nets",
  "Aged vs new"
)
outs <- c("Mortality", "24 h share", "Feeding", "Entering", "Feeding success")
vlab <- c(
  untreated_hut = "Untreated, hut design",
  type = "Net type / pair",
  region = "Region",
  hut = "Hut design",
  era = "Era",
  species = "Species",
  source = "Source",
  pyrethroid = "Pyrethroid",
  age = "Net age",
  reported = "Mortality reported",
  kband = "Bioassay k"
)
# p printed in four characters (3e-3 for p < 0.01), the text sized to fill a
# square cell of side `cell` cm
lab_p <- function(p) {
  if_else(
    p < 0.01,
    sub("e-0", "e-", formatC(p, format = "e", digits = 0)),
    sprintf("%.2f", p)
  )
}
# mm: four characters of about 0.56 em across 80% of the cell
text_size <- function(cell) 0.8 * cell * 10 / (4 * 0.56)
blank <- grey(0.82) # outline of a cell with no test
# passing cells, by shade (0 to 1 in steps of 0.01)
blues <- colorRampPalette(c("#F2F5F9", "#3E6E9E"))(101)
# the figure's size (inches) from its fixed panel sizes
fig_size <- function(g) {
  pdf(NULL)
  on.exit(dev.off())
  gt <- ggplotGrob(g)
  c(
    grid::convertWidth(sum(gt$widths), "in", TRUE),
    grid::convertHeight(sum(gt$heights), "in", TRUE)
  )
}
save_grid <- function(g, name) {
  s <- fig_size(g)
  ggsave(
    fig_file(name),
    g,
    width = s[1],
    height = s[2],
    dpi = 200,
    bg = "white"
  )
}
cell_text <- function(cell) {
  geom_text(
    aes(
      label = lab_p(p),
      colour = if_else(cls != "pass" | shade > 0.6, "white", "grey25")
    ),
    size = text_size(cell)
  )
}
theme_grid <- theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 11, face = "bold"),
    strip.placement = "outside",
    plot.margin = margin(6, 6, 6, 12),
    axis.text = element_text(size = 9),
    axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5)
  )
# each grid's columns and rows in a fixed order (free scales otherwise take them
# in the order the layers meet them)
in_order <- function(lev) function(x) intersect(lev, x)

# cell colour red if p < the familywise threshold, orange if p < the test's
# calibrated 0.05 threshold, otherwise blue deepening as p falls from 1 towards
# 0.05
gt <- tests %>%
  mutate(
    family = factor(family, fams),
    outcome = factor(outcome, outs),
    row = if_else(var == "All", "All sites", paste0(vlab[var], ": ", level)),
    cls = case_when(
      primary & p < thr_adj ~ "adj",
      p < thr05 ~ "c05",
      TRUE ~ "pass"
    ),
    shade = pmin(-log10(pmax(p, 0.05)) / -log10(0.05), 1)
  )

# primary tests: one grid per model component, rows the test's grouping, columns
# the outcomes. Grids with fewer rows are padded below with unlabelled rows (not
# outlined), so that every cell is the same size
cell <- 1
pt <- gt %>%
  filter(primary) %>%
  mutate(
    component = factor(
      component,
      c("Error model", "Baseline", "Exposure", "Net structure")
    ),
    prow = case_when(
      component == "Baseline" & var == "type" ~ "All sites",
      component == "Baseline" ~ paste("Hut design:", level),
      family == "Aged vs new" ~ "Aged vs new",
      var == "era" ~ paste("Era:", level),
      TRUE ~ level
    ),
    outcome = fct_drop(outcome),
    fillc = case_when(
      cls == "adj" ~ "#C03A2B",
      cls == "c05" ~ "#E8952F",
      TRUE ~ blues[round(100 * shade) + 1]
    )
  )
dims <- pt %>%
  group_by(component) %>%
  summarise(nc = n_distinct(outcome), nr = n_distinct(prow)) %>%
  mutate(npad = max(nr) - nr)
pad <- dims %>%
  mutate(off = cumsum(npad) - npad) %>%
  filter(npad > 0) %>%
  reframe(prow = strrep(" ", off + seq_len(npad)), .by = component) %>%
  # a label of blanks unique to each padding row
  mutate(outcome = factor("Mortality", levels(pt$outcome)))
# rows top down: the net types in their order, then the other rows in reverse
# alphabetical order; bottom up, the padding first
types <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
rlev <- c(
  sort(unique(pad$prow)),
  rev(c(
    intersect(types, pt$prow),
    sort(setdiff(unique(pt$prow), types), decreasing = TRUE)
  ))
)
empty <- pt %>%
  distinct(component, outcome) %>%
  inner_join(
    distinct(pt, component, prow),
    by = "component",
    relationship = "many-to-many"
  ) %>%
  anti_join(pt, by = c("component", "outcome", "prow"))
fy <- function(x) mutate(x, prow = factor(prow, rlev))
gp <- ggplot(fy(pt), aes(outcome, prow)) +
  geom_blank(data = fy(pad)) +
  geom_tile(
    data = fy(empty),
    width = 0.92,
    height = 0.92,
    fill = NA,
    colour = blank,
    linewidth = 0.4
  ) +
  geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.8) +
  scale_fill_identity() +
  cell_text(cell) +
  scale_colour_identity() +
  facet_wrap(~component, nrow = 1, scales = "free") +
  scale_x_discrete(position = "top", limits = in_order(levels(pt$outcome))) +
  scale_y_discrete(limits = in_order(rlev)) +
  labs(x = NULL, y = NULL) +
  theme_grid +
  theme(
    panel.spacing.x = unit(1.2, "lines"),
    panel.widths = unit(dims$nc * cell, "cm"),
    panel.heights = unit(max(dims$nr) * cell, "cm")
  )
save_grid(gp, "check_panel_primary.png")

# exploratory tests: one grid per family, rows the grouping variable and level,
# columns the outcomes the family has (feeding success as "Success"). Cells
# failing the calibrated 0.05: orange at that threshold deepening to red at the
# familywise threshold of the primary tests (log scale), shown for scale only
cell <- 0.75
et <- gt %>%
  filter(!primary) %>%
  mutate(outcome = fct_recode(fct_drop(outcome), Success = "Feeding success"))
rows <- et %>%
  distinct(var, row) %>%
  mutate(var = factor(var, c("All", names(vlab)))) %>%
  arrange(var, row) %>%
  pull(row) %>%
  unique()
hot <- colorRampPalette(c("#E8952F", "#C03A2B"))(101)
et <- et %>%
  mutate(
    row = factor(row, rev(rows)),
    heat = pmin(
      pmax((log(p) - log(thr05)) / (log(thr_adj) - log(thr05)), 0),
      1
    ),
    fillc = case_when(
      cls != "pass" ~ hot[round(100 * heat) + 1],
      TRUE ~ blues[round(100 * shade) + 1]
    )
  )
empty <- et %>%
  distinct(family, outcome) %>%
  cross_join(tibble(row = factor(rows, levels(et$row)))) %>%
  anti_join(et, by = c("family", "outcome", "row"))
g <- ggplot(et, aes(outcome, row)) +
  geom_tile(
    data = empty,
    width = 0.92,
    height = 0.92,
    fill = NA,
    colour = blank,
    linewidth = 0.3
  ) +
  geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.6) +
  scale_fill_identity() +
  cell_text(cell) +
  scale_colour_identity() +
  facet_grid(
    ~family,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(family = label_wrap_gen(9))
  ) +
  scale_x_discrete(position = "top", limits = in_order(levels(et$outcome))) +
  scale_y_discrete(limits = in_order(levels(et$row))) +
  labs(x = NULL, y = NULL) +
  theme_grid +
  theme(
    strip.text = element_text(size = 9.5, face = "bold"),
    panel.spacing.x = unit(1, "lines"),
    panel.widths = unit(
      count(distinct(et, family, outcome), family)$n * cell,
      "cm"
    ),
    panel.heights = unit(length(rows) * cell, "cm")
  )
save_grid(g, "check_panel_grid.png")
