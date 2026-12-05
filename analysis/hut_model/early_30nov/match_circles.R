suppressMessages(library(tidyverse))
D <- Sys.getenv("D")
circles <- read_csv(file.path(D, "fig1a_circles_svg.csv"), show_col_types = FALSE) %>%
  mutate(x = (cx - 57.954) / 1.11651 / 100, y = (294.7447 - cy) / 1.31695 / 100) %>%
  filter(x > -0.02, x < 1.02, y > -0.02, y < 1.02)
rows <- read_csv(file.path(D, "churcher2024_dual_ai_rows.csv"), show_col_types = FALSE)
# the 2022 public rows' counts (72 h) for the two more matches
extra <- tribble(~x_known, ~n_k, ~d_k, ~site,
                 46/74, 106, 81, "Lower Moshi (2022 public file)",
                 13/80, 103, 55, "Muheza (2022 public file)")
cand <- cross_join(select(rows, row, x_fit = x, n, d, author), circles) %>%
  filter(abs(x - x_fit) < 0.008) %>%
  arrange(row, desc(arcs))
print(cand %>% select(row, x_fit, author, n, d, x, y, r, arcs), n = 100)
