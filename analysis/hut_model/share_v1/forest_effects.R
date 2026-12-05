# share_v1: forest plot of the pyrethroid and product parameters of a fit. Left: differences between pyrethroids in
# bioassay survival (m_i, logit scale, deltamethrin = 0; positive = more survivors, i.e. lower bioassay mortality at the
# same population), which carry each pyrethroid's bioassay mortality k into the hut model (the hut model has no
# separate pyrethroid term). Right: product effects exp(nu_p), the multiplier on a product's net hazard relative to its
# net type (product_eff, prod_net = 1), by net type; label: arms / trials, survey weight within the type. Posterior
# median, 50% and 95% intervals.
#   Rscript forest_effects.R <fit>      writes figures/forest_effects_<fit>.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
pyr <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")   # model order (check below)
stopifnot(sd$ref_i == 2, ncol(d$m) == 4)
q <- function(x) tibble(med = median(x), lo = quantile(x, 0.025), hi = quantile(x, 0.975), lo50 = quantile(x, 0.25), hi50 = quantile(x, 0.75))
nb <- table(factor(sd$pyr_l[sd$lat_b], 1:4))
pm <- map_dfr(1:4, \(i) q(d$m[, i]) %>% mutate(lab = sprintf("%s (%d bioassays)", pyr[i], nb[i]), ref = i == sd$ref_i)) %>%
  mutate(lab = fct_reorder(lab, med))
pe <- read_csv(file.path(SV_OUT, "results", paste0("product_effects_", fit, ".csv")), show_col_types = FALSE)
pidx <- read_csv(fit_data_index <- (function() { source(file.path(SV, "fit_data.R")); fit_data(fit)$index })(), show_col_types = FALSE)
nu <- as.vector(d$sigma_nu) * d$z_nu
tl <- c(pyrethroid = "Pyrethroid-only", pbo = "Pyrethroid-PBO", dual = "Dual-AI")
pp <- pe %>% mutate(p = pidx$p[match(product, pidx$product)]) %>%
  bind_cols(map_dfr(.$p, \(j) q(exp(nu[, j])))) %>%
  mutate(type = factor(tl[net_type], tl),
         lab = sprintf("%s  (%d / %d%s)", product, arms, trials, if_else(is.na(survey_weight), "", sprintf(", %.0f%%", 100 * survey_weight))),
         lab = fct_reorder(lab, med))
cols <- c(`Pyrethroid-only` = "#56B1F7", `Pyrethroid-PBO` = "#8279BE", `Dual-AI` = "#AE017E")
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
                                           axis.title.y = element_blank())
a <- ggplot(pm, aes(med, lab)) + geom_vline(xintercept = 0, colour = grey(0.6), linetype = "22") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) + geom_linerange(aes(xmin = lo50, xmax = hi50), linewidth = 1.2) +
  geom_point(size = 1.6) + labs(x = "Difference in logit bioassay survival\nfrom deltamethrin (reference)", title = "Pyrethroid") + th
b <- ggplot(pp, aes(med, lab, colour = type)) + geom_vline(xintercept = 1, colour = grey(0.6), linetype = "22") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) + geom_linerange(aes(xmin = lo50, xmax = hi50), linewidth = 1.2) +
  geom_point(size = 1.6) + facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) + scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Product effect: multiplier on the net hazard\n(log scale; 1 = typical product of the type)",
       title = "Product") + th
g <- (a / plot_spacer() + plot_layout(heights = c(1, 3))) | b
g <- g + plot_layout(widths = c(1, 1.3)) + plot_annotation(caption = sprintf("%s. Labels: arms / trials, survey share within the net type. Points: posterior median; thick: 50%%; thin: 95%% interval. sigma_nu = %.2f (%.2f, %.2f).",
  fit, median(d$sigma_nu), quantile(d$sigma_nu, 0.025), quantile(d$sigma_nu, 0.975)))
ggsave(file.path(SV_OUT, "figures", paste0("forest_effects_", fit, ".png")), g, width = 9, height = 6, dpi = 220, bg = "white")
print(pm %>% select(lab, med, lo, hi) %>% mutate(across(where(is.double), ~ round(., 2))))
