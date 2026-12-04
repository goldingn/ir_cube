# New-trial PIT residuals z = qnorm(PIT) by net product, one panel per net type (all quantities pooled; colour by
# quantity). Usage: Rscript pit_product.R <fit>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
fit <- commandArgs(TRUE)[1]
D <- file.path(HUT, "share_v1")
key <- read_csv(file.path(HUT_OUT, "products/product_key.csv"), show_col_types = FALSE)
r <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(level == "New trial", type != "Untreated") %>%
  left_join(key %>% select(arm = arm_id, product), by = "arm") %>%
  mutate(z = qnorm(pmin(pmax(pit, 0.001), 0.999)),
         type = factor(type, c("Pyrethroid-only", "PBO", "Dual-AI")))
stopifnot(!anyNA(r$product))
ord <- r %>% count(type, product) %>% arrange(type, n)
r <- r %>% mutate(product = factor(product, unique(ord$product)))
p <- ggplot(r, aes(z, product)) +
  geom_vline(xintercept = 0, colour = grey(0.6)) + geom_vline(xintercept = c(-2, 2), colour = grey(0.85), linetype = "22") +
  geom_jitter(aes(colour = quantity), height = 0.15, width = 0, alpha = 0.7, size = 1.3) +
  stat_summary(fun = mean, geom = "point", shape = 3, size = 3) +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("#3182BD", "#E6550D", "#31A354"), name = NULL) +
  labs(x = "PIT residual, new trial", y = NULL) +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text.y = element_text(angle = 0, face = "bold"),
                                       legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("pit_product_", fit, ".png")), p, width = 6.5, height = 6, dpi = 200)
print(r %>% group_by(type, product) %>% summarise(n = n(), mean_z = round(mean(z), 2), .groups = "drop") %>% arrange(type, -n), n = 30)
