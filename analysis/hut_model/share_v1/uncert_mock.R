# share_v1: mock-up of how to show uncertainty in the pyrethroid-only 24 h fit-to-data panel (f3a_spl): typical curve
# and 95% ribbon (as plot_net_types_cond.R), with the new pyrethroid-only arms reporting 24 h shown five ways:
# A points at posterior-mean k, raw d24/n (size: hut n); B + 95% interval of k; C + Jeffreys 95% interval of d24/n;
# D one ellipse per arm for the posterior joint of (the population's k, the arm's fitted 24 h mortality with all effects,
# plogis(lf) (1 - exp(-L72))): normal ellipse from the draws' mean and covariance on the plotting scale, coverage LEVEL;
# (level chosen by Nick's request for smaller ellipses; see NOTES); normal ellipses can cross 0 and 1 (clipped).
# E D without centre points + the raw value (pooled own-bioassay proportion for the net's pyrethroid if the population
# has own bioassays, else posterior-mean k; d24/n), joined by a line ending at the ellipse centre.
# F E + dashed line from the ellipse centre to the typical-trial mortality averaged over the population's k draws. Grey points; open: no own bioassay.
#   Rscript uncert_mock.R [level]      writes figures/uncert_mock_f3a_spl.png (level as given; default 0.3)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "pyr_hazard.R"))
LEVEL <- as.numeric(c(commandArgs(TRUE), 0.3)[1]); out <- if (length(commandArgs(TRUE)) > 1) commandArgs(TRUE)[2] else "uncert_mock_f3a_spl"
DATA <- file.path(D, "joint_v4/data_v6")
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
k_same <- bio %>% group_by(population, insecticide) %>% summarise(k_raw = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
sd <- readRDS(file.path(SV_OUT, "runpod/data/f3a_spl.rds"))
d <- readRDS(file.path(SV_OUT, "fits/f3a_spl.rds"))$draws
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
pts <- arms %>% mutate(a = row_number(), lat = sd$lat_a) %>%
  filter(type == "pyrethroid", age_years == 0, !is.na(d24)) %>%
  mutate(population = trials$population[match(trial, trials$trial)], has_bio = lat %in% sd$lat_b) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>% left_join(k_any, by = "population")
m24 <- plogis(d$lf) * -expm1(-d$L72)   # draws x arms: fitted 24 h mortality
pts <- pts %>% mutate(
  y = d24 / n, x = colMeans(d$k)[lat], xmin = apply(d$k, 2, quantile, 0.025)[lat], xmax = apply(d$k, 2, quantile, 0.975)[lat],
  ylo = qbeta(0.025, d24 + 0.5, n - d24 + 0.5), yhi = qbeta(0.975, d24 + 0.5, n - d24 + 0.5),
  x_raw = if_else(has_bio, coalesce(k_raw, k_any), x),
  ex = map_dbl(seq_along(a), ~ mean(d$k[, lat[.x]])), ey = colMeans(m24)[a])
ell <- map_dfr(seq_len(nrow(pts)), function(r) {
  xy <- cbind(d$k[, pts$lat[r]], m24[, pts$a[r]]); S <- cov(xy); mu <- colMeans(xy)
  th <- seq(0, 2 * pi, length.out = 80); u <- rbind(cos(th), sin(th)) * sqrt(qchisq(LEVEL, 2))
  e <- t(mu + t(chol(S)) %*% u)
  tibble(arm = r, ex = e[, 1], ey = e[, 2], has_bio = pts$has_bio[r])
})
# typical curve: new pyrethroid-only net, 24 h, typical trial, k 0 to 1
cur <- map_dfr(seq(0, 1, by = 0.01), function(k) {
  m <- plogis(d$beta_f[, 2]) * -expm1(-(exp(d$alpha) + exp(as.vector(d$c_spl %*% spline_basis(k, 12)[1, ]))))
  tibble(x = k, mean = mean(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975))
})
# F: typical-trial 24 h mortality at each draw's own k for the arm's population, averaged over draws (end of the
# dotted line from the ellipse centre); compared with the plotted mean curve at the centre's x
typ_at_k <- function(kv) plogis(d$beta_f[, 2]) * -expm1(-(exp(d$alpha) + exp(rowSums(d$c_spl * spline_basis(kv, 12)))))
pts <- pts %>% mutate(ty = map_dbl(lat, ~ mean(typ_at_k(d$k[, .x]))), ty_curve = approx(cur$x, cur$mean, ex)$y)
gap <- pts %>% mutate(diff = ty - ty_curve) %>% arrange(desc(abs(diff)))
print(gap %>% select(trial, ex, ty, ty_curve, diff) %>% head(8))
col <- "#56B1F7"
# A-C: ribbon drawn over the data, semi-transparent, coloured so that over white it renders as col at alpha 0.25:
# target t = 0.75 + 0.25 col per channel; fill c = (t - (1 - a)) / a (in [0, 1] for any a >= max(1 - t) = 0.166);
# a = A_TOP (environment, default 0.7) mutes the data under the ribbon
tgt <- 0.75 + 0.25 * col2rgb(col)[, 1] / 255; a_top <- as.numeric(Sys.getenv("A_TOP", "0.7")); col_top <- rgb(t((tgt - (1 - a_top)) / a_top))
cat("ribbon over data: fill", col_top, "alpha", round(a_top, 4), "\n")
top <- function(g, ...) g + list(...) + geom_ribbon(data = cur, aes(x, ymin = lo, ymax = hi), fill = col_top, alpha = a_top) +
  geom_line(data = cur, aes(x, mean), colour = col, linewidth = 0.7)
base0 <- function(title) ggplot(cur, aes(x)) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, name = "Hut mortality, 24 h") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") + scale_size_area(max_size = 2.5, guide = "none") +
  ggtitle(title) + theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 9))
base <- function(title) ggplot(cur, aes(x)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = col, alpha = 0.25) +
  geom_line(aes(y = mean), colour = col, linewidth = 0.7) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality") +
  scale_y_continuous(labels = scales::percent, name = "Hut mortality, 24 h") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +   # clip, not drop: ellipses cross 0 and 1
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") + scale_size_area(max_size = 2.5, guide = "none") +
  ggtitle(title) + theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 9))
pt <- geom_point(data = pts, aes(x, y, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4)
hl <- geom_linerange(data = pts, aes(y = y, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25)
vl <- geom_linerange(data = pts, aes(x = x, ymin = ylo, ymax = yhi), colour = grey(0.8), linewidth = 0.25)
el <- geom_polygon(data = ell, aes(ex, ey, group = arm), fill = scales::alpha(grey(0.45), 0.09),
                   colour = scales::alpha(grey(0.45), 0.45), linewidth = 0.15)

pA <- top(base0("A"), pt)
pB <- top(base0("B"), hl, pt)
pC <- top(base0("C"), hl, vl, pt)
pD <- base("D") + el
seg <- geom_segment(data = pts, aes(x = x_raw, y = y, xend = ex, yend = ey), colour = grey(0.6), linewidth = 0.25)
raw <- geom_point(data = pts, aes(x_raw, y, shape = has_bio), size = 0.7, colour = grey(0.55), fill = "white", stroke = 0.3)
pE <- base("E") + el + seg + raw

pF <- base("F") + el + seg +
  geom_segment(data = pts, aes(x = ex, y = ey, xend = ex, yend = ty), colour = grey(0.6), linewidth = 0.3, linetype = "22") + raw
# legend, drawn by hand
th <- seq(0, 2 * pi, length.out = 60)
leg <- ggplot() + xlim(0, 1) + ylim(0, 1) + theme_void() +
  geom_point(aes(0.1, 0.85), size = 1.2, colour = grey(0.55)) +
  geom_polygon(aes(0.1 + 0.07 * cos(th), 0.65 + 0.045 * sin(th)), fill = scales::alpha(grey(0.45), 0.09),
               colour = scales::alpha(grey(0.45), 0.45), linewidth = 0.15) +
  geom_segment(aes(x = 0.03, xend = 0.17, y = 0.45, yend = 0.45), colour = grey(0.6), linewidth = 0.3) +
  geom_segment(aes(x = 0.03, xend = 0.17, y = 0.25, yend = 0.25), colour = grey(0.6), linewidth = 0.35, linetype = "22") +
  annotate("text", x = 0.25, y = c(0.85, 0.65, 0.45, 0.25), hjust = 0, size = 3,
           label = c("Sample mean", "Population estimate", "Sample deviation", "Population deviation"))
g <- (pA | pB | pC | plot_spacer()) / (pD | pE | pF | leg) + plot_layout(widths = c(1, 1, 1, 0.6), axis_titles = "collect")
ggsave(file.path(SV_OUT, "figures", paste0(out, ".png")), g, width = 12, height = 7.4, dpi = 250, bg = "white")
cat("arms", nrow(pts), "; with own bioassays", sum(pts$has_bio), "; level", LEVEL, "\n")
