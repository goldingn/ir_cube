# The tornado screen's figure (supplement), from tornado.csv (tornado.R): one
# horizontal 100% stacked bar per scenario, the shares of the 2025 population
# at risk (within the limits of transmission) in panel C's five probability
# classes, left to right pyrethroid-only >= 90%, >= 75%, uncertain, dual-AI
# >= 75%, >= 90%, in panel C's colours (R/fig_ento_epi_impact.R band_cols).
# The baseline is the middle row, in bold, with a gap either side. Above it,
# each item's low or alternative value (low / high: biting on people and
# indoor biting low / high, seasonal / perennial, every cell at PfPR 5% / 60%,
# e* 0.80 / 0.855 and 0.90), and the items with only an alternative value
# (dual-AI product, dual-AI decay, emulator error); below it, the high values.
# On each side items are ordered by their swing, the largest absolute change
# from the baseline in the share where dual-AI nets are more cost-effective
# at probability >= 0.75 (dual-AI >= 75% plus >= 90%), the largest nearest the
# baseline; e* 0.855 is nearer the baseline than 0.90. The emulator error's
# second seed is in the table only. Writes tornado.png here.
suppressMessages({ library(tidyverse); library(ggtext) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT2 <- file.path(HUT_OUT, "fig5_v2")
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
  "Emulator error", "added (seed 1)", "Emulator error: added", "above", 1
) %>%
  left_join(tab, by = c("item", "value"))
slots <- values %>%
  group_by(item) %>%
  summarise(swing = max(abs(shift_dual_at_75)), .groups = "drop") %>%
  arrange(desc(swing))
# y: the baseline at 0, a gap of half a row either side; each side's rows
# from the baseline outwards by swing, then within the item
rows <- values %>%
  left_join(slots, by = "item") %>%
  arrange(side, desc(swing), within) %>%
  group_by(side) %>%
  mutate(y = if_else(side == "above", 1, -1) * (seq_len(n()) + 0.5)) %>%
  ungroup() %>%
  select(item, value, label, side, y) %>%
  bind_rows(tibble(item = "Baseline", value = "as Fig. 5", label = "Baseline", side = "baseline", y = 0)) %>%
  arrange(desc(y))
cat("swing by item (percentage points of the population at risk):\n"); print(as.data.frame(slots), row.names = FALSE)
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
