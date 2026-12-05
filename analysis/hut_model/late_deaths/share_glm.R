# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Which simple form for the share of 72 h deaths already dead at 24 h (d24 of d72, uncorrected; data_v6 arms with
# both time points and d72 >= 5)? Binomial GLMs compared by AIC, with the dispersion (Pearson chi2 / df) as the
# check of whether the form fits or the scatter is beyond binomial.
suppressMessages(library(tidyverse))
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
x <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE) %>%
  filter(!is.na(d24), !is.na(d72), d72 >= 5) %>%
  mutate(m72 = d72 / n, H = -log(pmax(1 - m72, 0.002)), aged = age_years > 0,
         type = factor(type, levels = c("untreated", "pyrethroid", "pbo", "dual")))
fits <- list(
  `one share` = glm(cbind(d24, d72 - d24) ~ 1, binomial, x),
  `share by net type` = glm(cbind(d24, d72 - d24) ~ type, binomial, x),
  `by type + aged` = glm(cbind(d24, d72 - d24) ~ type + aged, binomial, x),
  `by type + log H` = glm(cbind(d24, d72 - d24) ~ type + log(H), binomial, x),
  `log H only` = glm(cbind(d24, d72 - d24) ~ log(H), binomial, x),
  `by trial` = glm(cbind(d24, d72 - d24) ~ factor(trial), binomial, x),
  `by trial + type` = glm(cbind(d24, d72 - d24) ~ factor(trial) + type, binomial, x))
print(tibble(form = names(fits), params = map_int(fits, ~ length(coef(.x))), AIC = round(map_dbl(fits, AIC)),
             dispersion = round(map_dbl(fits, ~ sum(residuals(.x, "pearson")^2) / df.residual(.x)), 1)))
cat("arms", nrow(x), "trials", n_distinct(x$trial), "\n")
print(round(plogis(cumsum(coef(fits[["share by net type"]])[c(1, 1, 1, 1)] * c(1, 0, 0, 0) + c(0, coef(fits[["share by net type"]])[-1]))), 3))
nd <- expand_grid(type = factor(levels(x$type), levels = levels(x$type)), aged = c(FALSE, TRUE))
print(nd %>% mutate(share = round(predict(fits[["by type + aged"]], nd, type = "response"), 3)))
print(x %>% group_by(trial) %>% summarise(arms = n(), share = round(sum(d24) / sum(d72), 2),
                                          untreated = round(sum(d24[type == "untreated"]) / sum(d72[type == "untreated"]), 2)) %>% arrange(share))
