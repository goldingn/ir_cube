# Merge the duplicate circle fits (centres and radii within 0.6 SVG units)
# and convert to data units (axis ticks: x 0 at 57.954, 1.11651 per point;
# y 0 at 294.7447, 1.31695 per point); n from the radius, cex = sqrt(n) / 4
# in their figure script, calibrated on the trials with known counts
suppressMessages(library(tidyverse))
D <- Sys.getenv("D")
c0 <- read_csv(file.path(D, "fig1a_circles_svg.csv"), show_col_types = FALSE) %>%
  arrange(desc(arcs))
used <- rep(FALSE, nrow(c0))
out <- list()
for (i in seq_len(nrow(c0))) {
  if (used[i]) next
  near <- which(!used & abs(c0$cx - c0$cx[i]) < 0.6 &
                  abs(c0$cy - c0$cy[i]) < 0.6 & abs(c0$r - c0$r[i]) < 0.6)
  used[near] <- TRUE
  out[[length(out) + 1]] <- tibble(cx = c0$cx[i], cy = c0$cy[i], r = c0$r[i],
                                   arcs = sum(c0$arcs[near]),
                                   merged = length(near))
}
circ <- bind_rows(out) %>%
  mutate(x = (cx - 57.954) / 1.11651 / 100,
         y = (294.7447 - cy) / 1.31695 / 100,
         n_est = (r / 0.3025)^2) %>%
  filter(x > -0.02, x < 1.02, y > -0.02, y < 1.02) %>%
  arrange(x)
print(circ %>% mutate(across(c(x, y), ~ round(.x, 4)), r = round(r, 2),
                      n_est = round(n_est)), n = 60)
write_csv(circ, file.path(D, "fig1a_circles_merged.csv"))
