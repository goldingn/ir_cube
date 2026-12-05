# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Superseded by tornado_v5.R (fifth design) and its plot scripts.
# The tornado screen's figure (supplement), from tornado.csv (tornado.R): one
# horizontal 100% stacked bar per scenario, the shares of the 2025 population
# at risk (within the limits of transmission) in panel C's five probability
# classes, left to right pyrethroid-only >= 90%, >= 75%, uncertain, dual-AI
# >= 75%, >= 90%, in panel C's colours (R/fig_ento_epi_impact.R band_cols).
# The baseline is the middle row, in bold, with a gap either side. Above it,
# each item's low or alternative value (low / high: biting on people and
# indoor biting low / high, seasonal / perennial, every cell at PfPR 5% / 60%,
# e* 0.80 / 0.855 and 0.90, net retention half-life 1.8 / 3.5 y), and the items with only an alternative value
# (dual-AI product, dual-AI decay, emulator error); below it, the high values.
# All rows, the baseline included, are ranked by the mean class over the
# population at risk (pyrethroid-only >= 90% = -2 ... dual-AI >= 90% = +2),
# most towards dual-AI at the top, so rows above the baseline shift the
# population towards dual-AI nets and rows below towards pyrethroid-only. The emulator error's
# second seed is in the table only. Writes tornado.png here.
suppressMessages({ library(tidyverse); library(ggtext) })
OUT2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/fig5_v2"
tab <- read_csv(file.path(OUT2, "tornado.csv"), show_col_types = FALSE)

# panel C's colours, computed as in R/fig_ento_epi_impact.R
pyrethroid_col <- "#56B1F7"
dual_ai_col <- "#AE017E"
band_cols <- c(pyr90 = pyrethroid_col,
               pyr75 = "#98C5F4",
               uncertain = colorRampPalette(
                 c(colorRampPalette(c(pyrethroid_col, dual_ai_col))(3)[2], "white"))(5)[4],
               dual75 = colorRampPalette(c(dual_ai_col, "white"))(3)[2],
               dual90 = dual_ai_col)
class_labels <- c(pyr90 = "Pyrethroid-only ≥90%", pyr75 = "Pyrethroid-only ≥75%",
                  uncertain = "Uncertain", dual75 = "Dual-AI ≥75%", dual90 = "Dual-AI ≥90%")

# the rows: each item's low (or alternative) values above the baseline and
# its high values below, order within an item from the baseline outwards
values <- tribble(
  ~item, ~value, ~label, ~side, ~within,
  "Biting on people", "low", "Biting on people: low", "above", 1,
  "Biting on people", "high", "Biting on people: high", "below", 1,
  "Indoor biting", "low", "Indoor biting: low", "above", 1,
  "Indoor biting", "high", "Indoor biting: high", "below", 1,
  "Seasonality", "seasonal", "Seasonality: seasonal", "above", 1,
  "Seasonality", "perennial", "Seasonality: perennial", "below", 1,
  "Prevalence", "every cell at PfPR 5%", "Prevalence: all at PfPR 5%", "above", 1,
  "Prevalence", "every cell at PfPR 60%", "Prevalence: all at PfPR 60%", "below", 1,
  "Break-even e*", "0.80", "Break-even e*: 0.80", "above", 1,
  "Break-even e*", "0.855 (use concavity, freight)", "Break-even e*: 0.855", "below", 1,
  "Break-even e*", "0.90", "Break-even e*: 0.90", "below", 2,
  "Dual-AI product", "PermaNet Dual", "Dual-AI product: PermaNet Dual", "above", 1,
  "Dual-AI decay", "MINT: pyrethroid-only gamman", "Dual-AI decay: MINT convention", "above", 1,
  "Net retention", "half-life 1.8 y", "Net retention: half-life 1.8 y", "above", 1,
  "Net retention", "half-life 3.5 y", "Net retention: half-life 3.5 y", "below", 1,
  "Emulator error", "added (seed 1)", "Emulator error: added", "above", 1
) %>%
  left_join(tab, by = c("item", "value"))
# rows ranked by the mean class over the population at risk (pyrethroid-only >= 90% = -2, >= 75% = -1, uncertain 0,
# dual-AI >= 75% = +1, >= 90% = +2), most towards dual-AI at the top; the baseline takes its place in the same
# ranking, with a gap either side
base <- filter(tab, item == "Baseline")
score <- function(d) 2 * d$dual90 + d$dual75 - d$pyr75 - 2 * d$pyr90   # mean class, pyrethroid-only >= 90% = -2 ... dual-AI >= 90% = +2
rows <- values %>%
  mutate(score = score(.)) %>%
  select(item, value, label, score) %>%
  bind_rows(tibble(item = "Baseline", value = base$value, label = "Baseline", score = score(base))) %>%
  arrange(desc(score)) %>%
  mutate(r = seq_len(n()), rb = r[item == "Baseline"],
         y = case_when(r < rb ~ rb - r + 0.5, r > rb ~ rb - r - 0.5, TRUE ~ 0),
         side = case_when(r < rb ~ "above", r > rb ~ "below", TRUE ~ "baseline")) %>%
  select(item, value, label, side, y)
cat("rows from the top:\n"); cat(rows$label, sep = "\n")
plot_data <- rows %>%
  left_join(tab, by = c("item", "value")) %>%
  pivot_longer(names(band_cols), names_to = "class", values_to = "share") %>%
  mutate(class = factor(class, rev(names(band_cols))),
         share = share / 100)
stopifnot(!anyNA(plot_data$share), nrow(plot_data) == 5 * nrow(rows))

fig <- ggplot(plot_data, aes(x = share, y = y, fill = class)) +
  geom_col(orientation = "y", width = 0.75, position = position_fill()) +
  scale_fill_manual(values = band_cols, labels = class_labels,
                    breaks = names(band_cols), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_y_continuous(breaks = rows$y,
                     labels = if_else(rows$side == "baseline", paste0("**", rows$label, "**"), rows$label),
                     expand = expansion(add = 0.5)) +
  labs(x = "Population at risk", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y.left = element_markdown(colour = "black"),
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.35, "cm"),
        plot.margin = margin(5.5, 14, 5.5, 5.5)) +
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(OUT2, "tornado.png"), fig, width = 7, height = 4.6, dpi = 300, bg = "white")
cat("wrote", file.path(OUT2, "tornado.png"), "\n")
