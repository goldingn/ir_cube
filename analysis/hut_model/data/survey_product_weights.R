# Net product weights within each net type, from the DHS/MIS household survey nets of 2017-2022 (the window and data
# of R/calculate_ingredient_fractions.R), pooled over countries and years. Writes data/survey_product_weights.csv.
#   Rscript analysis/hut_model/data/survey_product_weights.R   (from the repository root)
# Reads data/raw/nets_by_ingredients_20240625.csv (not in git) under the checkout that holds it: environment variable
# IRC_ROOT, default the repository root.
# Rules, in order:
#   1. brand -> family (regex on the brand name); unknown or generic brands are dropped (missing at random);
#   2. net type from the recorded active ingredient(s), unless the family has a single type (then that type);
#      an ingredient recorded as ambiguous ("A or A, B") or not recorded ("LLIN") gives no type;
#   3. family + type -> product (the hut data's product names, product_index.csv, where the product is in the hut
#      data; otherwise the family name);
#   4. nets of a family with no type are split over that family's products in proportion to its typed nets
#      (dropped if the family has none);
#   5. weights: each product's share of its net type's nets. Pyriproxyfen dual-AI nets (Royal Guard) are reported but
#      not part of the chlorfenapyr dual-AI type of the hut model.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
OUT <- file.path(HUT, "data")
IDX <- file.path(OUT, "product_index.csv")

nets <- read_csv(file.path(Sys.getenv("IRC_ROOT", "."), "data/raw/nets_by_ingredients_20240625.csv"), show_col_types = FALSE) %>%
  filter(between(year, 2017, 2022), net_type %in% c("ITN", "LLIN", "contradiction")) %>%
  group_by(brand = brand_reclass, ai = active_ingredient) %>% summarise(n = sum(count), .groups = "drop")

# 1. families (first match wins)
families <- c(
  "permanet" = "PermaNet", "olyset" = "Olyset", "dura ?net" = "DuraNet", "interceptor|basf" = "Interceptor",
  "dawa" = "DawaPlus", "yorkool" = "Yorkool", "magnet" = "MAGNet", "royal sentry" = "Royal Sentry",
  "royal guard" = "Royal Guard", "veeralin" = "Veeralin", "tsara" = "Tsara", "safenet" = "SafeNet",
  "net ?protect" = "Netprotect", "tana" = "Tana Net", "panda" = "Panda Net", "serena" = "Serena", "yahe" = "Yahe",
  "iconlife" = "Iconlife", "yamei" = "Yamei", "miranet" = "MiraNet", "royal security" = "Royal Security",
  "life ?net" = "Lifenet", "safi" = "Safi Net", "tuza" = "Tuza Net")
family_of <- function(b) {
  b <- str_to_lower(b)
  hit <- map_chr(b, \(x) { m <- names(families)[str_detect(x, names(families))]; if (length(m)) families[[m[1]]] else NA })
  hit
}
# 2. type from the ingredients
type_of <- function(ai) case_when(
  str_detect(ai, " or ") | ai %in% c("LLIN", "ITN") ~ NA_character_,
  str_detect(ai, "Chlorfenapyr") ~ "Dual-AI",
  str_detect(ai, "Pyriproxyfen") ~ "Dual-AI (pyriproxyfen)",
  str_detect(ai, "PBO") ~ "PBO",
  TRUE ~ "Pyrethroid-only")
single_type <- c(Veeralin = "PBO", `Royal Guard` = "Dual-AI (pyriproxyfen)")
# 3. family + type -> product; explicit versions in the brand name win
product_of <- function(family, type, brand) case_when(
  str_detect(brand, "2\\.0") & family == "Royal Sentry" ~ "Royal Sentry 2.0",
  family == "PermaNet" & type == "Pyrethroid-only" ~ "PermaNet 2.0",
  family == "PermaNet" & type == "PBO" ~ "PermaNet 3.0",
  family == "PermaNet" & type == "Dual-AI" ~ "PermaNet Dual",
  family == "Olyset" & type == "Pyrethroid-only" ~ "Olyset Net",
  family == "Olyset" & type == "PBO" ~ "Olyset Plus",
  family == "DuraNet" & type == "PBO" ~ "DuraNet Plus",
  family == "Interceptor" & type == "Dual-AI" ~ "Interceptor G2",
  family == "DawaPlus" & type == "Pyrethroid-only" ~ "DawaPlus 2.0",
  family == "DawaPlus" & type == "PBO" ~ "DawaPlus 3.0",
  family == "Tsara" & type == "PBO" ~ "Tsara Boost",
  family == "Lifenet" & type == "Pyrethroid-only" ~ "LifeNet",
  TRUE ~ family)

x <- nets %>% mutate(family = family_of(brand),
                     type = coalesce(single_type[family], type_of(ai)),
                     product = if_else(is.na(type), NA_character_, product_of(family, type, brand)))
typed <- x %>% filter(!is.na(family), !is.na(type)) %>% group_by(family, type, product) %>%
  summarise(n_typed = sum(n), .groups = "drop")
# 4. split the untyped nets of each family by its typed shares
untyped <- x %>% filter(!is.na(family), is.na(type)) %>% group_by(family) %>% summarise(n_untyped = sum(n), .groups = "drop")
w <- typed %>% left_join(untyped, by = "family") %>% group_by(family) %>%
  mutate(n = n_typed + coalesce(n_untyped, 0) * n_typed / sum(n_typed)) %>% ungroup() %>%
  group_by(type) %>% mutate(weight = n / sum(n)) %>% ungroup() %>%
  mutate(in_huts = product %in% read_csv(IDX, show_col_types = FALSE)$product) %>%
  arrange(type, -weight) %>% select(type, product, family, in_huts, n_typed, n, weight)

write_csv(w, file.path(OUT, "survey_product_weights.csv"))

cat("nets 2017-2022:", sum(nets$n), "; unknown brand (dropped):", sum(x$n[is.na(x$family)]),
    "; family with no typed nets (dropped):", sum(untyped$n_untyped[!untyped$family %in% typed$family]), "\n")
options(width = 150); print(w %>% mutate(weight = round(weight, 3), n = round(n)), n = 100)
