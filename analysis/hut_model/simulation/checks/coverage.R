suppressMessages(library(tidyverse))
f <- "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/hutout/fig5"
d <- bind_rows(lapply(c("east", "west"), function(r) read_csv(file.path(f, paste0("net_draws_", r, ".csv")), show_col_types = FALSE) %>% mutate(region = r))) %>%
  pivot_longer(-c(draw, k, region), names_to = c(".value", "type"), names_pattern = "^(s|q|dn0|rn0|gamman)_(.*)$") %>%
  mutate(H = gamman * log(2) / 365)
d %>% group_by(region, type) %>% summarise(s_max = max(s), s_q999 = quantile(s, 0.999), q_min = min(q), q_max = max(q), q_q999 = quantile(q, 0.999),
  H_min = min(H), pct_H_lt_0.5 = 100 * mean(H < 0.5), pct_H_gt_25 = 100 * mean(H > 25), pct_H_gt_50 = 100 * mean(H > 50), pct_H_gt_100 = 100 * mean(H > 100), pct_H_at_bound = 100 * mean(H > 1890), .groups = "drop") %>%
  mutate(across(where(is.double), ~ signif(.x, 3))) %>% print(width = 250)
cat("overall: s max", max(d$s), "q max", max(d$q), "q min", min(d$q), "\n")
