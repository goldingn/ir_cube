# extra small fits of the 24-72 h deaths (see explore.R): eta per trial; eta for unused vs field-aged nets; eta linear
# in the trial's pooled bioassay mortality
src <- readLines("explore.R")
eval(parse(text = src[1:grep("^fit_late <- function", src) - 1]))
bio <- read_csv(file.path(V4, "bioassays.csv"), show_col_types = FALSE) %>% group_by(trial) %>%
  summarise(kb = sum(D) / sum(N), .groups = "drop")
x <- x %>% left_join(bio, by = "trial")
fit_eta <- function(name, eta_fun, n_par, data = x) {
  Jd <- max(data$j)
  nll <- function(par) {
    b <- exp(par[1:Jd])
    H <- b[data$j] + ifelse(data$treated, eta_fun(par[Jd + seq_len(n_par)], data), 0)
    if (any(H <= 0)) return(1e10)
    -sum(lbb(data$y, data$m, 1 - exp(-H)))
  }
  o <- optim(c(rep(log(0.03), Jd), rep(log(0.04), n_par)), nll, method = "BFGS", control = list(maxit = 5000))
  tibble(model = name, k = length(o$par), loglik = -o$value, aic = 2 * o$value + 2 * length(o$par),
         estimates = paste(signif(exp(o$par[-(1:Jd)])[seq_len(min(n_par, 3))], 2), collapse = "; "))
}
res <- bind_rows(
  fit_eta("eta common", function(p, d) exp(p[1]), 1),
  fit_eta("eta per trial", function(p, d) exp(p[d$j]), max(x$j)),
  fit_eta("eta unused, aged", function(p, d) exp(p[1 + d$aged]), 2),
  fit_eta("eta common (trials with bioassay)", function(p, d) exp(p[1]), 1,
          data = filter(x, !is.na(kb)) %>% mutate(j = match(trial, unique(trial)))),
  fit_eta("eta x (1 + b k) (trials with bioassay)", function(p, d) exp(p[1]) * (1 + (exp(p[2]) - 1) * d$kb), 2,
          data = filter(x, !is.na(kb)) %>% mutate(j = match(trial, unique(trial)))))
print(res %>% mutate(across(c(loglik, aic), ~ round(.x, 1))))
print(x %>% filter(treated) %>% group_by(trial) %>% summarise(kb = round(first(kb), 2), excess_late = round(median(excess_late), 3)) %>% arrange(kb))
