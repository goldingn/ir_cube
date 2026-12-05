# The tornado screen as one figure of three columns, on the main design
# (third, v3): the averaged map's class shares (tornado.csv) and those of the
# maps pinned at the 10th and 90th percentiles of the hut-model posterior
# (tornado_pinned.csv), both from tornado.R. Each column a horizontal 100%
# stacked bar per scenario of the shares of the 2025 population at risk
# (within the limits of transmission) in panel C's five probability classes,
# left to right pyrethroid-only >= 90%, >= 75%, uncertain, dual-AI >= 75%,
# >= 90%, in panel C's colours (as tornado_plot.R). One row order for all
# three: rows ranked by their mean class in the averaged column
# (pyrethroid-only >= 90% = -2, >= 75% = -1, uncertain 0, dual-AI >= 75% = 1,
# >= 90% = 2, weighted by the shares), highest at the top; the baseline in its
# place in that ranking, in bold, with a gap either side. The emulator error's
# second seed is in the tables only. Writes tornado3.png here.
suppressMessages({ library(tidyverse); library(ggtext) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
OUT2 <- file.path(HUT_OUT, "fig5_v2")
# TORNADO_TAG (e.g. _v5, tornado_v5.R): the tables read and the figure written carry it (default none: the third design)
tag <- Sys.getenv("TORNADO_TAG")
classes <- c("pyr90", "pyr75", "uncertain", "dual75", "dual90")
tab <- bind_rows(
  read_csv(file.path(OUT2, paste0("tornado", tag, ".csv")), show_col_types = FALSE) %>%
    select(item, value, all_of(classes)) %>% mutate(map = "Averaged"),
  read_csv(file.path(OUT2, paste0("tornado_pinned", tag, ".csv")), show_col_types = FALSE) %>%
    mutate(map = sprintf("%.0fth percentile", 100 * quantile)) %>% select(-quantile)
) %>%
  filter(value != "added (seed 2)") %>%
  mutate(map = factor(map, c("10th percentile", "Averaged", "90th percentile")))
stopifnot(!anyNA(tab$map), all(count(tab, item, value)$n == 3))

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
class_values <- c(pyr90 = -2, pyr75 = -1, uncertain = 0, dual75 = 1, dual90 = 2)

labels <- tribble(
  ~item, ~value, ~label,
  "Baseline", "as Fig. 5", "Baseline",
  "Biting on people", "low", "Biting on people: low",
  "Biting on people", "high", "Biting on people: high",
  "Indoor biting", "low", "Indoor biting: low",
  "Indoor biting", "high", "Indoor biting: high",
  "Seasonality", "seasonal", "Seasonality: seasonal",
  "Seasonality", "perennial", "Seasonality: perennial",
  "Prevalence", "every cell at PfPR 5%", "Prevalence: all at PfPR 5%",
  "Prevalence", "every cell at PfPR 60%", "Prevalence: all at PfPR 60%",
  "Break-even e*", "0.80", "Break-even e*: 0.80",
  "Break-even e*", "0.855 (use concavity, freight)", "Break-even e*: 0.855",
  "Break-even e*", "0.90", "Break-even e*: 0.90",
  "Dual-AI product", "PermaNet Dual", "Dual-AI product: PermaNet Dual",
  "Dual-AI decay", "MINT: pyrethroid-only gamman", "Dual-AI decay: MINT convention",
  "Net retention", "half-life 1.8 y", "Net retention: half-life 1.8 y",
  "Net retention", "half-life 3.5 y", "Net retention: half-life 3.5 y",
  "Emulator error", "added (seed 1)", "Emulator error: added",
  "Resistance scalings", "East everywhere", "Resistance scalings: East everywhere",
  "Resistance scalings", "West and Central everywhere", "Resistance scalings: West/Central everywhere"
)

# the rows ranked by the mean class in the averaged column; y with the
# baseline at 0 and a gap of half a row either side
long <- tab %>%
  pivot_longer(all_of(classes), names_to = "class", values_to = "share")
rows <- long %>%
  filter(map == "Averaged") %>%
  group_by(item, value) %>%
  summarise(score = sum(share * class_values[class]) / 100, .groups = "drop") %>%
  left_join(labels, by = c("item", "value")) %>%
  arrange(desc(score)) %>%
  mutate(r = seq_len(n()), rb = r[item == "Baseline"],
         y = case_when(r < rb ~ rb - r + 0.5, r > rb ~ rb - r - 0.5, TRUE ~ 0),
         side = if_else(item == "Baseline", "baseline", "other"))
stopifnot(!anyNA(rows$label))   # every row labelled (the labels of items a design lacks unused)
cat("rows from the top (mean class, averaged map):\n")
print(as.data.frame(select(rows, label, score)), digits = 3, row.names = FALSE)

plot_data <- long %>%
  left_join(select(rows, item, value, y), by = c("item", "value")) %>%
  mutate(class = factor(class, rev(names(band_cols))),
         share = share / 100)
stopifnot(!anyNA(plot_data$y))

fig <- ggplot(plot_data, aes(x = share, y = y, fill = class)) +
  geom_col(orientation = "y", width = 0.75, position = position_fill()) +
  facet_wrap(~ map, nrow = 1) +
  scale_fill_manual(values = band_cols, labels = class_labels,
                    breaks = names(band_cols), name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_y_continuous(breaks = rows$y,
                     labels = if_else(rows$side == "baseline", paste0("**", rows$label, "**"), rows$label),
                     expand = expansion(add = 0.5)) +
  labs(x = "Population at risk", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y.left = element_markdown(colour = "black"),
        strip.text = element_text(size = 9),
        panel.spacing.x = unit(0.8, "cm"),
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.35, "cm"),
        plot.margin = margin(5.5, 14, 5.5, 5.5)) +
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(OUT2, paste0("tornado3", tag, ".png")), fig, width = 7, height = 4.6, dpi = 300, bg = "white")
cat("wrote", file.path(OUT2, paste0("tornado3", tag, ".png")), "\n")
