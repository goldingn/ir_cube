# Exact pyrethroid-only counts: x (exact from the fit) is d / n, so n is an
# integer with x n whole; take the one nearest the Fig. S3B bar estimate
# (within a factor of 1.6 either way). Checked on the public trials
suppressMessages(library(tidyverse))
D <- Sys.getenv("D")
bars <- read_csv(file.path(D, "figS3_bars.csv"), show_col_types = FALSE)
data <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE)
exact_n <- function(x, estimate) {
  n <- seq(max(1, floor(estimate / 1.6)), ceiling(estimate * 1.6))
  whole <- n[abs(x * n - round(x * n)) < 1e-7]
  if (length(whole) == 0) return(NA_real_)
  whole[which.min(abs(log(whole / estimate)))]
}
check <- bars %>%
  filter(!is.na(n_pyr_known)) %>%
  mutate(n_exact = map2_dbl(x, n_pyr_bar, exact_n))
cat("public trials: known n vs exact-from-bar n\n")
print(check %>% transmute(row, x, n_pyr_known, n_pyr_bar = round(n_pyr_bar), n_exact))
final <- data %>%
  left_join(select(bars, row, n_pyr_bar), by = "row") %>%
  mutate(n_exact = map2_dbl(x, n_pyr_bar, exact_n),
         n_pyr = if_else(n_pyr_source == "public", n_pyr, n_exact),
         d_pyr = round(x * n_pyr),
         n_pyr_source = if_else(n_pyr_source == "public", "public",
                                "exact from x, chosen by Fig. S3B bar")) %>%
  select(-n_pyr_bar, -n_exact)
stopifnot(!anyNA(final$n_pyr), all(abs(final$d_pyr / final$n_pyr - final$x) < 1e-7))
cat("\ndigitised trials: bar estimate -> exact n_pyr (d_pyr)\n")
print(final %>% filter(n_pyr_source != "public") %>% left_join(select(bars, row, n_pyr_bar), by = "row") %>%
        transmute(row, x = round(x, 4), n_pyr_bar = round(n_pyr_bar), n_pyr, d_pyr), n = 30)
write_csv(final, file.path(D, "churcher2024_dual_ai_data_both_arms.csv"))
