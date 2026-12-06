# New-trial (out-of-sample) blood-fed residuals of untreated arms, by trial (#75, 6 Dec 2026): z = Phi^-1(PIT) from
# pit_beh_<fit>.csv (pit_new: site and trial effects of the feeding baseline redrawn). Untreated arms carry no
# insecticide term, so these isolate the feeding baseline. One point per arm; trials ordered by mean z; the trials named
# on the command line highlighted. Dashed lines at +-1.96.
#   Rscript analysis/hut_model/feeding/R/resid_untreated_fed.R <fit> [<trial> ...]   writes FEED_OUT/figures/resid_untreated_fed_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
args <- commandArgs(TRUE); fit <- args[1]; hl <- args[-1]
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
x <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(quantity == "Blood-fed", type == "Untreated") %>% mutate(z = z(pit_new))
ord <- x %>% group_by(trial) %>% summarise(m = mean(z)) %>% arrange(m) %>% pull(trial)
x <- x %>% mutate(trial = factor(trial, ord), highlighted = if_else(trial %in% hl, "Failing trial test", "Other trials"))
g <- ggplot(x, aes(trial, z, colour = highlighted)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.6), linewidth = 0.3, linetype = "dashed") +
  geom_point(size = 1.6, alpha = 0.85) +
  scale_colour_manual(values = c(`Failing trial test` = "#C0703A", `Other trials` = grey(0.45)), name = NULL) +
  coord_cartesian(ylim = c(-3.4, 3.4)) + labs(x = NULL, y = "Untreated arms, blood-fed residual z (new trial)") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                                       axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5))
ggsave(file.path(FEED_OUT, "figures", paste0("resid_untreated_fed_", fit, ".png")), g, width = 10, height = 4.2, dpi = 200, bg = "white")
cat("untreated arms", nrow(x), "in", n_distinct(x$trial), "trials; |z| > 1.96:", sum(abs(x$z) > 1.96), "; mean z", round(mean(x$z), 2),
    "; SD z", round(sd(x$z), 2), "\n")
print(x %>% group_by(trial) %>% summarise(arms = n(), mean_z = round(mean(z), 2)) %>% arrange(mean_z) %>% head(8) %>% as.data.frame())
