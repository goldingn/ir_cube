# Figure: number of nearby bioassays attached to each located hut site under each option (2 Dec 2026), by region.
# Writes figures/nearby_counts.png and nearby/counts.csv. Arguments: options as nearby_km:nearby_window:loc_slope.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4_nearby/common.R"))
args <- commandArgs(TRUE)
settings <- map(args, ~ { v <- as.numeric(str_split(.x, ":")[[1]])
  modifyList(default_opts, list(drop_pbo = 1, nearby_km = v[1], nearby_window = v[2], loc_slope = v[3])) })
sites <- read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude))
counts <- map_dfr(settings, function(o) {
  nearby_records(o) %>% separate_rows(site, sep = ";") %>% count(site, name = "bioassays") %>%
    right_join(sites %>% select(site), by = "site") %>%
    mutate(bioassays = coalesce(bioassays, 0L), option = option_label(o))
}) %>% left_join(sites %>% select(site, label, region), by = "site")
write_csv(counts, file.path(NB, "nearby", "counts.csv"))
counts$option <- factor(counts$option, levels = map_chr(settings, option_label))
counts$label <- factor(counts$label, levels = rev(sort(unique(counts$label))))
counts$region <- factor(counts$region, levels = c("East Africa", "West and Central Africa"))
fig <- ggplot(counts, aes(bioassays, label)) +
  geom_col(fill = "#08519C", width = 0.7) +
  geom_text(aes(label = bioassays), hjust = -0.2, size = 2.4, colour = grey(0.3)) +
  facet_grid(region ~ option, scales = "free_y", space = "free_y") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Nearby bioassays", y = NULL) +
  theme_bw(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
ggsave(file.path(NB, "figures", "nearby_counts.png"), fig, width = 1.8 + 2 * length(settings),
       height = 1 + 0.17 * nrow(sites), dpi = 220, bg = "white")
print(counts %>% select(option, label, bioassays) %>% pivot_wider(names_from = option, values_from = bioassays))
