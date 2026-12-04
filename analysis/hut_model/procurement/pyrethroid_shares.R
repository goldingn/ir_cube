# Pyrethroid shares of Global Fund-funded ITNs, from the Global Fund Price &
# Quality Reporting (PQR) Transaction Summary, a public CSV export of
# https://insights.theglobalfund.org/t/Public/views/PriceQualityReportingTransactionSummary/TransactionSummary.csv
# downloaded 2026-12-03 into raw/.
#
# Quantity: "Pack quantity" (nets; "Nb of Suom in Pack" is 1 for every net
# row), summed by year of "Actual Delivery Date". Products are mapped to
# pyrethroid and net type from the WHO PQ list (checked 2026-12-03) and the
# GHSC-PSM FY23 eligible-LLIN list. BASF "Interceptor" rows are kept as their
# own net type because PRs appear to have recorded Interceptor G2 under this
# name (G2 shows up only once); the pyrethroid is alpha-cypermethrin either way.

source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
library(tidyverse)

here <- file.path(HUT, "procurement")

raw <- read_csv(file.path(here, "raw", "pqr_transaction_summary_2026-12-03.csv"),
                col_types = cols(.default = col_character()),
                name_repair = ~ str_squish(.x))

nets <- raw |>
  filter(`Product Category` == "Vector Control Products",
         !str_starts(Product, "IRS")) |>
  mutate(value = parse_number(`Measure Values`)) |>
  select(key = `Primary Key`, product = Product,
         manufacturer = Manufacturer,
         delivery_date = `Actual Delivery Date`,
         measure = `Measure Names`, value) |>
  pivot_wider(names_from = measure, values_from = value) |>
  mutate(year = year(mdy_hms(delivery_date)),
         nets = `Pack quantity`) |>
  filter(year >= 2019)

products <- tribble(
  ~product,           ~pyrethroid,           ~net_type,
  "Permanet 2.0",     "deltamethrin",        "pyrethroid-only",
  "Permanet 3.0",     "deltamethrin",        "PBO",
  "PermaNet Dual",    "deltamethrin",        "dual-AI CFP",
  "Yorkool LN",       "deltamethrin",        "pyrethroid-only",
  "Yahe LN",          "deltamethrin",        "pyrethroid-only",
  "Panda Net 2.0",    "deltamethrin",        "pyrethroid-only",
  "Tsara Soft",       "deltamethrin",        "pyrethroid-only",
  "Tsara Plus",       "deltamethrin",        "PBO",
  "Dawa-Plus 2.0",    "deltamethrin",        "pyrethroid-only",
  "Netprotect",       "deltamethrin",        "pyrethroid-only",
  "LifeNet",          "deltamethrin",        "pyrethroid-only",
  "Interceptor",      "alpha-cypermethrin",  "Interceptor LN or G2 (unresolved)",
  "Interceptor G2",   "alpha-cypermethrin",  "dual-AI CFP",
  "Royal Sentry",     "alpha-cypermethrin",  "pyrethroid-only",
  "Royal Sentry 2.0", "alpha-cypermethrin",  "pyrethroid-only",
  "Royal Guard",      "alpha-cypermethrin",  "dual-AI PPF",
  "SafeNet",          "alpha-cypermethrin",  "pyrethroid-only",
  "MAGNet",           "alpha-cypermethrin",  "pyrethroid-only",
  "Duranet",          "alpha-cypermethrin",  "pyrethroid-only",
  "MiraNet",          "alpha-cypermethrin",  "pyrethroid-only",
  "Veeralin LN",      "alpha-cypermethrin",  "PBO",
  "Olyset",           "permethrin",          "pyrethroid-only",
  "Olyset Plus",      "permethrin",          "PBO"
)

mapped <- nets |>
  left_join(products, by = "product") |>
  mutate(pyrethroid = replace_na(pyrethroid, "unmapped"),
         net_type = replace_na(net_type, "unmapped"))

mapped |>
  filter(pyrethroid == "unmapped") |>
  count(product, manufacturer, wt = nets, name = "nets") |>
  print()

shares <- mapped |>
  group_by(year, net_type) |>
  summarise(nets_m = sum(nets, na.rm = TRUE) / 1e6,
            deltamethrin = sum(nets[pyrethroid == "deltamethrin"], na.rm = TRUE),
            alpha_cypermethrin = sum(nets[pyrethroid == "alpha-cypermethrin"], na.rm = TRUE),
            permethrin = sum(nets[pyrethroid == "permethrin"], na.rm = TRUE),
            other = sum(nets[pyrethroid == "unmapped"], na.rm = TRUE),
            .groups = "drop") |>
  mutate(across(deltamethrin:other, ~ round(100 * .x / (nets_m * 1e6), 1)),
         nets_m = round(nets_m, 2))

write_csv(shares, file.path(here, "pyrethroid_shares.csv"))

# pooled 2022-2025
pooled <- mapped |>
  filter(between(year, 2022, 2025)) |>
  group_by(net_type) |>
  summarise(nets_m = round(sum(nets, na.rm = TRUE) / 1e6, 1),
            pct_deltamethrin = round(100 * sum(nets[pyrethroid == "deltamethrin"], na.rm = TRUE) /
                                       sum(nets, na.rm = TRUE), 1))
print(shares, n = Inf)
print(pooled)
