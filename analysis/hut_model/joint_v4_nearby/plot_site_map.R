# Map of the located hut-trial sites (sites.csv) on Africa, and zoomed to West Africa, Cameroon and East Africa.
# Point size: trials at the site in joint_v4/data_v6; orange: the site has a dual-AI arm. Writes
# figures/hut_sites_map.png.
suppressMessages({library(tidyverse); library(sf); library(ggrepel); library(patchwork)})
NB <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby"
D6 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4/data_v6"
borders <- readRDS("/home/nick/Dropbox/github/ir_cube/data/clean/country_borders.RDS")
trials <- read_csv(file.path(D6, "trials.csv"), show_col_types = FALSE)
arms <- read_csv(file.path(D6, "arms.csv"), show_col_types = FALSE)
dual_trials <- arms %>% filter(type == "dual") %>% distinct(trial)
sites <- read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude)) %>%
  left_join(trials %>% group_by(site) %>%
              summarise(n_trials = n(), dual = any(trial %in% dual_trials$trial), .groups = "drop"), by = "site") %>%
  mutate(n_trials = replace_na(n_trials, 0), dual = replace_na(dual, FALSE))
boxes <- tribble(~name, ~xmin, ~xmax, ~ymin, ~ymax,
                 "West Africa", -7, 5.5, 4.5, 13,
                 "Cameroon", 8.5, 16.5, 1.5, 11,
                 "East Africa", 31.5, 40.5, -9.5, 9)
map_panel <- function(xlim, ylim, title, labels) {
  p <- ggplot() + geom_sf(data = borders, fill = grey(0.95), colour = grey(0.6), linewidth = 0.2) +
    geom_point(data = sites, aes(longitude, latitude, size = n_trials, colour = dual), alpha = 0.85) +
    scale_size_area(max_size = 5, breaks = c(1, 5, 10), name = "Trials") +
    scale_colour_manual(values = c(`FALSE` = grey(0.3), `TRUE` = "#E6550D"),
                        labels = c("No dual-AI arm", "Dual-AI arm"), name = NULL) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) + ggtitle(title) +
    theme_bw(base_size = 8) + theme(axis.title = element_blank(), panel.grid = element_blank())
  inside <- filter(sites, between(longitude, xlim[1], xlim[2]), between(latitude, ylim[1], ylim[2])) %>%
    group_by(latitude, longitude) %>% summarise(label = paste(label, collapse = " / "), .groups = "drop")
  if (labels) p <- p + geom_text_repel(data = inside, aes(longitude, latitude, label = label), size = 2.3,
                                       min.segment.length = 0, seed = 1, max.overlaps = 30)
  p
}
africa <- map_panel(c(-18, 52), c(-35, 25), "Africa", FALSE) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA,
            colour = "black", linewidth = 0.3)
zooms <- pmap(boxes, function(name, xmin, xmax, ymin, ymax) map_panel(c(xmin, xmax), c(ymin, ymax), name, TRUE))
fig <- (africa + zooms[[1]] + zooms[[2]] + zooms[[3]]) + plot_layout(ncol = 2, guides = "collect")
dir.create(file.path(NB, "figures"), showWarnings = FALSE)
ggsave(file.path(NB, "figures", "hut_sites_map.png"), fig, width = 9, height = 8.5, dpi = 200, bg = "white")
print(sites %>% select(label, region, n_trials, dual), n = 30)
