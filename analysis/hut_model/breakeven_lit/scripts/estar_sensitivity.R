# Sensitivity of the break-even effectiveness ratio
#   e* = (P_pyr + D) / (P_dual + D)
# (ir_cube_epi_impact R/net_effectiveness.R break_even_effectiveness()) to the
# cost inputs that differ between our analysis and the literature.
# Our inputs: P_pyr 1.63, P_dual 2.35 USD/net (Global Fund PPM reference
# prices Q1/Q2 2026, FOB); D = 1.868 USD/net (Scates et al. 2020, 2026 USD),
# recovered from e* = 0.8293: D = (e* P_dual - P_pyr) / (1 - e*)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
e_star <- function(P_pyr, P_dual, D, markup = 0, life_ratio = 1) {
  # markup: proportional freight/insurance/procurement add-on on net price;
  # life_ratio: dual-AI net's useful life relative to pyrethroid-only net's
  (P_pyr * (1 + markup) + D) / ((P_dual * (1 + markup) + D) / life_ratio)
}
D_ours <- (0.8293 * 2.35 - 1.63) / (1 - 0.8293)
cat(sprintf("D recovered from e* = 0.8293: %.3f USD/net; e* check %.4f\n",
            D_ours, e_star(1.63, 2.35, D_ours)))
cat(sprintf("derivatives at our inputs: de*/dD = %.3f per USD; de*/dP_dual = %.3f per USD; de*/dP_pyr = %.3f per USD\n",
            (2.35 - 1.63) / (2.35 + D_ours)^2,
            -(1.63 + D_ours) / (2.35 + D_ours)^2,
            1 / (2.35 + D_ours)))
s <- rbind(
  data.frame(case = "ours", P_pyr = 1.63, P_dual = 2.35, D = D_ours, markup = 0, life = 1),
  data.frame(case = "D = 0 (net price only)", P_pyr = 1.63, P_dual = 2.35, D = 0, markup = 0, life = 1),
  data.frame(case = "D = 1.00", P_pyr = 1.63, P_dual = 2.35, D = 1.00, markup = 0, life = 1),
  data.frame(case = "D = 2.75 (MINT default, per net)", P_pyr = 1.63, P_dual = 2.35, D = 2.75, markup = 0, life = 1),
  data.frame(case = "D = 4.00", P_pyr = 1.63, P_dual = 2.35, D = 4.00, markup = 0, life = 1),
  data.frame(case = "freight/procurement +15% on price", P_pyr = 1.63, P_dual = 2.35, D = D_ours, markup = 0.15, life = 1),
  data.frame(case = "MINT default prices 2.00/3.00, D 2.75", P_pyr = 2.00, P_dual = 3.00, D = 2.75, markup = 0, life = 1),
  data.frame(case = "Churcher 2024 GF 2023 prices 1.93/2.75, D 2.75", P_pyr = 1.93, P_dual = 2.75, D = 2.75, markup = 0, life = 1),
  data.frame(case = "Churcher 2024 prices, our D", P_pyr = 1.93, P_dual = 2.75, D = D_ours, markup = 0, life = 1),
  data.frame(case = "our prices, dual-AI net life 0.8x", P_pyr = 1.63, P_dual = 2.35, D = D_ours, markup = 0, life = 0.8),
  data.frame(case = "our prices, dual-AI net life 1.2x", P_pyr = 1.63, P_dual = 2.35, D = D_ours, markup = 0, life = 1.2)
)
s$e_star <- with(s, e_star(P_pyr, P_dual, D, markup, life))
print(s, digits = 3, row.names = FALSE)
write.csv(s, file.path(HUT_OUT, "breakeven_lit/estar_sensitivity.csv"), row.names = FALSE)
