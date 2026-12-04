# Product key for the product random effect on the pyrethroid hazard (3 Dec 2026): each treated arm's product name in
# bioassay_audit/data_v7/arms.csv (joint_v4/data_v6 until 4 Dec 2026; data_v7 holds every data_v6 arm plus the arms added on
# 4 Dec) mapped to one product. Rules, in order: strip manufacturer and arm notes (text in brackets
# after the name, ", unwashed", " unwashed", ", new, ...", " alone (no IRS)", " LN", " LLIN"); "Interceptor (G1)" and "Interceptor
# (assumed)" are Interceptor; "Olyset" is Olyset Net; "Veeralin"/"VEERALIN" one product. Brand versions stay separate
# (PermaNet vs PermaNet 2.0, Royal Sentry vs Royal Sentry 2.0, DawaPlus 2.0 / 3.0 / 4.0): different formulations.
# Writes products/product_key.csv (arm_id, type, product_raw, product). Every treated arm must map.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT
arms <- read_csv(file.path(D, "bioassay_audit/data_v7/arms.csv"), show_col_types = FALSE)
key <- arms %>% filter(type != "untreated") %>%
  transmute(arm_id, type, product_raw = product,
            product = product_raw %>%
              str_replace("^Interceptor \\((G1|assumed)\\)$", "Interceptor") %>%
              str_replace("^Interceptor G2 \\(assumed\\)$", "Interceptor G2") %>%
              str_remove(" alone \\(no IRS\\)$") %>%
              str_remove(",.*$") %>%
              str_remove(" unwashed$") %>%
              str_remove(" \\(.*$") %>%
              str_remove(" (LN|LLIN)$") %>%
              str_replace("^VEERALIN$", "Veeralin") %>%
              str_replace("^Olyset$", "Olyset Net"))
stopifnot(!anyNA(key$product), all(nchar(key$product) > 2),
          key %>% distinct(product, type) %>% count(product) %>% pull(n) == 1)   # each product one net type
write_csv(key, file.path(D, "share_v1/products/product_key.csv"))
print(key %>% count(type, product) %>% as.data.frame())
