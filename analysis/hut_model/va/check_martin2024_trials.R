# Per-seasonal-trial counts in Martin et al. 2024 (S1 Data) and check against Churcher's exact x
suppressMessages({library(tidyverse); library(haven)})
d <- read_dta("lit/supp/martin2024a/pgph.0002586.s002.dta") %>% mutate(nettype = as.character(as_factor(nettype)))
ch <- read_csv("../churcher2024_dual_ai_data_both_arms.csv", show_col_types = FALSE)
s <- d %>% group_by(huttrialno, nettype, netage) %>%
  summarise(start = min(as.Date(date, "%d-%b-%Y")), ga_n = sum(gaftot), ga_d72 = sum(gadead72), ga_d24 = sum(gadead24),
            fu_n = sum(fuftot), fu_d72 = sum(fudead72), fu_d24 = sum(fudead24),
            an_n = sum(anoftot), an_d72 = sum(anodead72), an_d24 = sum(anodead24), .groups = "drop")
long <- s %>% pivot_longer(c(ga_n:an_d24), names_to = c("sp", ".value"), names_sep = "_")
hit <- function(d, n) { if (n == 0) return(NA_character_); i <- which(abs(ch$x - d / n) < 1e-7); if (length(i)) paste(ch$row[i], collapse = "/") else NA_character_ }
long <- long %>% mutate(m72 = map2_chr(d72, n, hit), m24 = map2_chr(d24, n, hit))
options(width = 200)
print(long %>% filter(!is.na(m72) | !is.na(m24), nettype %in% c("interceptor", "std_interceptor")))
print(s %>% filter(nettype %in% c("interceptor","std_interceptor","interceptorG2")) %>% select(huttrialno, start, nettype, netage, an_n, an_d72, ga_n, ga_d72, fu_n, fu_d72) %>% arrange(huttrialno, nettype), n = 60)
