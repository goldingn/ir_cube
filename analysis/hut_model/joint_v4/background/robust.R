# robustness of the year association in control mortality (see explore.R): drop Covè; drop arms above 40%; sites
# with trials in several years only; and the years of the trials without an untreated arm
source_lines <- readLines("explore.R")
eval(parse(text = source_lines[1:grep("^stopifnot", source_lines)]))
long <- u %>% pivot_longer(c(d24, d72), names_to = "timepoint", values_to = "dead", names_prefix = "d") %>%
  filter(!is.na(dead)) %>% mutate(t72 = as.integer(timepoint == "72"), mort = dead / n)
f <- cbind(dead, n - dead) ~ t72 + year_c + (1 | site) + (1 | trial) + (1 | arm_id)
yr <- function(d, name) {
  s <- summary(glmer(f, data = d, family = binomial(link = "cloglog"), control = glmerControl(optimizer = "bobyqa")))$coefficients
  tibble(subset = name, arms = n_distinct(d$arm_id), sites = n_distinct(d$site), est = s["year_c", 1],
         lo = est - 1.96 * s["year_c", 2], hi = est + 1.96 * s["year_c", 2])
}
multi <- u %>% group_by(site) %>% filter(n_distinct(year) > 1) %>% pull(site) %>% unique()
print(bind_rows(yr(long, "all"), yr(filter(long, station != "Covè (Benin)"), "without Covè"),
                yr(filter(long, !arm_id %in% u$arm_id[pmax(u$d24, u$d72, na.rm = TRUE) / u$n > 0.4]), "without arms above 40%"),
                yr(filter(long, site %in% multi), "sites with several years")) %>% mutate(across(est:hi, ~ round(.x, 2))))
arms_all <- read_csv(file.path(V4, "arms.csv"), show_col_types = FALSE)
no_u <- trials %>% filter(!trial %in% u$trial) %>%
  left_join(arms_all %>% group_by(trial) %>% summarise(types = paste(sort(unique(type)), collapse = "+"),
                                                       tp = paste(c(if (any(!is.na(d24))) "24", if (any(!is.na(d72))) "72"), collapse = "+")), by = "trial")
print(no_u %>% select(trial, site, year, types, tp), n = 30)
