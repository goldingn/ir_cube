suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
r <- file.path(MINT_OUT, "results")
cv <- readRDS(file.path(r, "malariasimulation_v2/curves_f3a_splPDENL_v7.rds"))
print(names(cv)); print(cv$clamped); print(cv$levels, n=60)
cur <- cv$curves
cur %>% filter(round(k,2) %in% c(0,0.2,0.4,0.6,0.8,1)) %>% group_by(prevalence,k) %>%
  summarise(across(c(e,e_d,e_pbo_east,e_pbo_west), median), e_lo=quantile(e,.05), ed_lo=quantile(e_d,.05), .groups="drop") %>% print(n=50)
nd <- read_csv(file.path(r, "net_draws_f3a_splPDENL_v7.csv"), show_col_types=FALSE)
nd %>% filter(round(k,2) %in% c(0,0.2,0.5,0.8,1)) %>% group_by(k) %>%
  summarise(across(starts_with("m0"), median), across(starts_with("gamman"), ~median(.x*log(2)/365)), .groups="drop") %>% print(width=200)
# k* distribution
cv$k_star %>% group_by(prevalence) %>% summarise(p0=mean(k_star==0), q=list(quantile(k_star,c(.1,.25,.5,.75,.9)))) %>% unnest_wider(q) %>% print()
