# Break-even cost of chlorfenapyr (dual-AI) nets vs pyrethroid-only nets: literature

5 December 2026. Literature check for the paper's discussion (#75). Nothing in
ir_cube_epi_impact changes. Public sources only.

Our break-even: pyrethroid-only nets are more cost-effective where
e_pyr > e* e_dual, with e* = (P_pyr + D) / (P_dual + D) = 0.8293
(P_pyr 1.63, P_dual 2.35 USD per net, Global Fund PPM reference prices
Q1/Q2 2026, FOB; D = 1.868 USD per net, delivery cost from Scates et al. 2020,
inflated to 2026 USD; recovered from e* in scripts/estar_sensitivity.R).

## Files

- scripts/fig4_breakeven.R: reads the break-even pyrrole prices off
  Churcher et al. 2024 Fig 4 (pixel positions of the box edges in gr4.jpg) and
  converts them to effectiveness ratios; output churcher2024_fig4_breakeven.csv
- scripts/mint_grid_breakeven.R: effectiveness ratio and break-even dual-AI
  price over the public MINT simulation grid (Zenodo 8344312, local read-only
  copy in ir_cube_epi_impact/data/raw); outputs mint_grid_ratios.csv,
  mint_grid_breakeven.csv
- scripts/estar_sensitivity.R: e* under other cost assumptions;
  output estar_sensitivity.csv
- scripts/probe_fig4.R: pixel probe used to calibrate the Fig 4 axes
- sources/: downloaded open-access full texts and supplements

(Findings: see the report in the chat of 5 Dec 2026; summary below.)

## Answer

No published source gives a break-even effectiveness ratio like e*. The
closest are:

- Churcher et al. 2024 (Lancet Glob Health 12:e1973, doi:10.1016/S2214-109X(24)00329-2),
  Fig 4: pyrrole-net prices at which its cost per case averted equals that of
  pyrethroid-only nets, in four settings. With MINT's costing these imply an
  effectiveness ratio (cases averted, pyrethroid-only / pyrrole, 80% use) of
  0.819 (PfPR 20%, 20% bioassay survival), 0.792 (20%, 80%), 0.756 (40%, 20%),
  0.721 (40%, 80%); identical across the three pyrethroid-only prices in each
  panel (scripts/fig4_breakeven.R). Example in the text: with PBO nets at
  US$2.90, pyrrole nets "would need to be less than $4·09" (pyrethroid-only
  US$2.00). The authors: "no simple thresholds".
- MINT's own cost formula (mrc-ide/mintr inst/json/table_cost_config.json;
  Churcher appendix 1 eq. S33) is cost = (price + delivery) x nets, so MINT's
  implied e* is (P_pyr + D)/(P_dual + D): 0.826 at its defaults (2.00, 3.00,
  2.75) and 0.851 at Churcher's GF 2023 prices (1.93, 2.75, 2.75). Ours 0.829.
- Mosha et al. 2022 (Lancet 399:1227, doi:10.1016/S0140-6736(21)02499-5),
  appendix p34: chlorfenapyr nets remain cost-effective at US$292/DALY up to
  US$10.13 per net (pyrethroid-only US$2.07; 2020 USD). This is a
  willingness-to-pay threshold vs pyrethroid-only nets, not equal cost per
  case, so far looser than e*.
- Pulkki-Brännström et al. 2012 (Cost Eff Resour Alloc 10:5): the same kind of
  premium threshold for LLINs vs conventional ITNs (US$1.5 per net).

## MINT grid (scripts/mint_grid_breakeven.R)

Public MINT tables (Zenodo 8344312): r = casesAverted(llin)/casesAverted(pyrrole-pbo),
56 settings x 6 resistance levels, historic net use 40%, no IRS, equal weights.
Check against Churcher Fig 4: data give 0.812/0.797/0.771/0.708 (high HBI) vs
figure 0.819/0.792/0.756/0.721, so the figure was made from these simulations
or a close version.

| net use (%) | mean r | median r | 10-90% r | pooled r | share of cells with r > 0.829 (%) | break-even dual-AI price at mean r, our costs (USD/net) | same, MINT defaults (USD/net) |
|---|---|---|---|---|---|---|---|
| 80 | 0.739 | 0.758 | 0.592-0.856 | 0.743 | 17.9 | 2.87 | 3.68 |
| 60 | 0.717 | 0.743 | 0.592-0.820 | 0.725 | 7.1 | 3.01 | 3.87 |

By bioassay survival (80% use): mean r 0.809 (0%), 0.790 (20%), 0.775 (40%),
0.750 (60%), 0.748 (80%), 0.561 (100%); share with r > 0.829: 39, 23, 21, 14,
7, 2%. By PfPR (80% use): 0.815 (5%), 0.780 (10%), 0.755 (20%), 0.715 (30%),
0.711 (40%), 0.705 (50%), 0.691 (60%); share with r > 0.829: 63, 35, 19, 4,
0, 2, 2%. MINT's pyrrole net averts about 20% more cases than a pyrethroid-only
net even against fully susceptible mosquitoes (r 0.81 at 0% survival).

## Costs compared (USD per net)

| source | price year | pyrethroid-only | dual-AI | premium | delivery D | delivered-cost ratio |
|---|---|---|---|---|---|---|
| ours (GF PPM Q1/Q2 2026 FOB; Scates 2020 D) | 2026 | 1.63 | 2.35 | 0.72 | 1.87 | 0.829 |
| MINT defaults | n/a | 2.00 | 3.00 | 1.00 | 2.75 | 0.826 |
| Churcher 2024 (GF 2023) | 2023 | 1.93 | 2.75 | 0.82 | 2.75 | 0.851 |
| Schmit 2025 Malar J 24:31, Table S1.5 | 2023 | 2.12 | 3.44 | 1.32 | 1.50 | 0.733 |
| Mosha 2022 appendix Table S19 | 2020 | 2.07 | 3.02 | 0.95 | excluded | 0.685 (nets only) |
| NNP (PATH 2023; Yukich 2026 preprint), delivered incl. co-pay | 2020 | 2.58-3.38 | 3.80-4.79 | | 0.70-0.92 | 0.62-0.78 |
| Shirima 2026 (Tanzania, OpenMalaria) | n/s | 2.05 | 3.76 | 1.71 | ~0.97 | 0.639 |
| GF Board GF/B53/05 slide 18, 180x190x150 | 2019 / 2022 / 2023-24 | 2.14 / 2.17 / 2.08 | 4.29 / 2.94 / 2.84 | | | |

Sensitivity of our e* (scripts/estar_sensitivity.R): de*/dD = +0.040 per USD,
de*/dP_dual = -0.197 per USD. D = 0, 1.00, 2.75, 4.00 give 0.694, 0.785,
0.859, 0.887. NNP measured D inflated to 2026 (x1.29 CPI) gives about
0.78-0.80. GF freight budgeting +16% on both prices gives 0.818. Dual-AI net
useful life 0.8x or 1.2x that of pyrethroid-only gives 0.663 or 0.995; all
the models above assume equal life and attrition.
