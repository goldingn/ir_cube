# Residual analysis of the 24 h / 72 h split (2 Dec 2026, data_v6). Base model M0: for arms with both counts,
# d24 | d72 ~ Binomial(d72, f_t), one share per net type (untreated, pyrethroid-only, PBO, dual-AI), nothing else.
# Mid-p randomised quantile residuals (standard normal if M0 is right), split into between-trial and within-trial
# parts, then plotted against a fixed list of candidate variables on identical axes.
# Usage: Rscript resid_m0.R [extra terms for the model formula, e.g. "aged"]
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT
DATA <- file.path(D, "joint_v4/data_v6"); OUT <- file.path(HUT_OUT, "share_resid")
extra <- commandArgs(TRUE); tag <- if (length(extra)) paste0("m_", paste(extra, collapse = "_")) else "m0"

regions <- c(Cotedivoire = "West of Ghana", BurkinaFaso = "West of Ghana", Benin = "East of Ghana", Togo = "East of Ghana",
             Nigeria = "East of Ghana", Cameroon = "Cameroon", Tanzania = "East Africa", Uganda = "East Africa",
             Kenya = "East Africa", Ethopia = "Ethiopia", Ethiopia = "Ethiopia")
types <- c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
k_pop <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  group_by(population = trial) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
x <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE) %>%
  filter(!is.na(d24), !is.na(d72), d72 > 0) %>%
  left_join(trials, by = "trial") %>% left_join(k_pop, by = "population") %>%
  mutate(type = factor(types[type], levels = types), aged = age_years > 0,
         region = factor(regions[sub(".*_", "", site)], levels = unique(regions)),
         source = case_when(str_detect(sources, "derived") ~ "Derived (longevity)",
                            str_detect(sources, "figure read") ~ "Read off a figure",
                            str_detect(trial, "^Nash") ~ "Nash et al. data",
                            TRUE ~ "Dual-AI extraction"),
         lm72 = qlogis(pmin(pmax(d72 / n, 0.005), 0.995)))
stopifnot(!anyNA(x$region))

# fit
fm <- reformulate(c("0", "type", extra), response = "cbind(d24, d72 - d24)")
fit <- glm(fm, family = binomial, data = x)
x$f <- fitted(fit)
cat(tag, ": ", deparse(fm), "\n", sep = ""); print(round(coef(summary(fit))[, 1:2], 3))
cat("deviance", round(deviance(fit), 1), "on", df.residual(fit), "df; AIC", round(AIC(fit), 1), "\n")

# mid-p quantile residuals
x <- x %>% mutate(z = qnorm(0.5 * (pbinom(d24 - 1, d72, f) + pbinom(d24, d72, f))),
                  z = pmax(pmin(z, 6), -6))
# between / within trial split (one-way ANOVA on z; under M0 both mean squares are about 1)
tm <- x %>% group_by(trial) %>% summarise(n_arms = n(), z_trial = mean(z), .groups = "drop")
x <- x %>% left_join(tm %>% select(trial, z_trial), by = "trial") %>% mutate(z_within = z - z_trial)
ms_w <- sum(x$z_within^2) / (nrow(x) - nrow(tm))
ms_b <- sum(tm$n_arms * tm$z_trial^2) / (nrow(tm))
var_b <- max((ms_b - ms_w) / mean(tm$n_arms), 0)
cat(sprintf("residual mean square: all %.2f; within-trial %.2f (df %d); between-trial %.2f (df %d); between-trial variance of the trial mean %.2f\n",
            mean(x$z^2), ms_w, nrow(x) - nrow(tm), ms_b, nrow(tm), var_b))

# candidate variables: within-trial slopes (trial fixed effects) and between-trial regressions of the trial mean
x <- x %>% group_by(trial) %>% mutate(lm72_c = lm72 - mean(lm72), n_types = n_distinct(type)) %>% ungroup()
w_m <- lm(z ~ trial + lm72_c, data = x); w_a <- lm(z ~ trial + aged, data = x)
cat("within trial: z on centred logit 72 h mortality", round(coef(w_m)["lm72_c"], 2), "SE", round(summary(w_m)$coef["lm72_c", 2], 2),
    "; z on aged", round(coef(w_a)["agedTRUE"], 2), "SE", round(summary(w_a)$coef["agedTRUE", 2], 2), "\n")
tr <- x %>% group_by(trial, site, region, year, source) %>%
  summarise(z_trial = mean(z), lm72 = mean(lm72), k = first(k), n_arms = n(),
            z_untr = mean(z[type == "Untreated"]), z_trt = mean(z[type != "Untreated"]), .groups = "drop")
for (v in c("region", "year", "lm72", "k", "source")) {
  m <- lm(reformulate(v, "z_trial"), data = tr, weights = n_arms)
  a <- anova(m); cat(sprintf("between trials: %-7s F %.2f p %.3f (%d trials)\n", v, a$`F value`[1], a$`Pr(>F)`[1], sum(!is.na(tr[[v]]))))
}
both <- filter(tr, !is.na(z_untr), !is.na(z_trt))
ct <- cor.test(both$z_untr, both$z_trt)
cat(sprintf("trials with untreated and treated arms: %d; cor(untreated z, treated mean z) %.2f (95%% %.2f to %.2f)\n",
            nrow(both), ct$estimate, ct$conf.int[1], ct$conf.int[2]))
write_csv(x %>% select(arm_id, trial, site, region, year, type, aged, source, n, d24, d72, f, z, z_trial, z_within, lm72, lm72_c, k),
          file.path(OUT, paste0("resid_", tag, ".csv")))

# figures: identical y axis throughout
cols <- c(Untreated = "grey40", `Pyrethroid-only` = "#3182BD", PBO = "#31A354", `Dual-AI` = "#AE017E")
yl <- range(c(x$z, x$z_within, -3, 3))
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                           legend.position = "none")
band <- list(geom_hline(yintercept = 0, colour = grey(0.6)),
             geom_hline(yintercept = c(-2, 2), colour = grey(0.85), linetype = "22"))
pt <- function(p) p + geom_point(aes(colour = type, size = d72), alpha = 0.7) + scale_colour_manual(values = cols) +
  scale_size_area(max_size = 3) + coord_cartesian(ylim = yl) + th
p_mort <- pt(ggplot(x, aes(lm72_c, z_within)) + band + facet_wrap(~ type, nrow = 1)) +
  labs(x = "Logit 72 h mortality, centred within trial", y = "Residual, within trial")
p_age <- pt(ggplot(filter(x, type != "Untreated"), aes(if_else(aged, "Aged", "New"), z_within)) + band +
              facet_wrap(~ type, nrow = 1) + geom_jitter(width = 0)) + labs(x = NULL, y = "Residual, within trial")
ggsave(file.path(OUT, "figures", paste0("within_", tag, ".png")), p_mort / p_age, width = 9, height = 5.5, dpi = 200)

tx <- x %>% distinct(trial, type, .keep_all = TRUE)   # for colour legend only
p_reg <- ggplot(tr, aes(region, z_trial)) + band + geom_jitter(aes(size = n_arms), width = 0.15, height = 0, alpha = 0.6) +
  labs(x = NULL, y = "Trial mean residual") + coord_cartesian(ylim = yl) + scale_size_area(max_size = 3) + th
p_year <- ggplot(tr, aes(year, z_trial)) + band + geom_point(aes(size = n_arms), alpha = 0.6) +
  labs(x = "Year", y = "Trial mean residual") + coord_cartesian(ylim = yl) + scale_size_area(max_size = 3) + th
p_m <- ggplot(tr, aes(plogis(lm72), z_trial)) + band + geom_point(aes(size = n_arms), alpha = 0.6) +
  scale_x_continuous(labels = scales::percent) + labs(x = "Trial mean 72 h mortality", y = "Trial mean residual") +
  coord_cartesian(ylim = yl) + scale_size_area(max_size = 3) + th
p_k <- ggplot(filter(tr, !is.na(k)), aes(k, z_trial)) + band + geom_point(aes(size = n_arms), alpha = 0.6) +
  scale_x_continuous(labels = scales::percent) + labs(x = "Bioassay mortality (pooled, own tests)", y = "Trial mean residual") +
  coord_cartesian(ylim = yl) + scale_size_area(max_size = 3) + th
p_src <- ggplot(tr, aes(str_wrap(source, 12), z_trial)) + band + geom_jitter(aes(size = n_arms), width = 0.15, height = 0, alpha = 0.6) +
  labs(x = NULL, y = "Trial mean residual") + coord_cartesian(ylim = yl) + scale_size_area(max_size = 3) + th
p_ut <- ggplot(both, aes(z_untr, z_trt)) + geom_hline(yintercept = 0, colour = grey(0.6)) +
  geom_vline(xintercept = 0, colour = grey(0.6)) + geom_point(aes(size = n_arms), alpha = 0.6) +
  labs(x = "Untreated arm residual", y = "Treated arms, mean residual") + coord_cartesian(ylim = yl, xlim = yl) +
  scale_size_area(max_size = 3) + th
ggsave(file.path(OUT, "figures", paste0("between_", tag, ".png")),
       (p_reg + p_year + p_m) / (p_k + p_src + p_ut), width = 10, height = 6, dpi = 200)
