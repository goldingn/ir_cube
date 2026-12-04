# The design runs of one simulator, with each burn-in's prevalence: only
# burn-ins with every branch done (a partly finished malariasimulation run
# gives the burn-ins finished so far). Needs the tidyverse.

# the prevalence measures the emulator fits: PfPR2-10 at distribution (the
# year before it, the main measure; and the day before) and PfPR0-5 (MINT's
# measure, for the validation against MINT)
prevalence_columns <- c(pfpr_2_10_mean365 = "pfpr_2_10_mean365",
                        pfpr_2_10_point = "pfpr_2_10_point",
                        pfpr_0_5_mean365 = "pfpr_0_5_mean365")

load_runs <- function(simulator, design_file = file.path(
                        mint_sim_dir, "results", "design.csv")) {
  design <- read_csv(design_file, show_col_types = FALSE)
  dir <- results_dir(simulator)
  if (simulator == "malariasimple") {
    runs <- read_csv(file.path(dir, "runs.csv"), show_col_types = FALSE) %>%
      semi_join(design, by = "run")
  } else {
    files <- file.path(dir, "runs", paste0(design$run, ".rds"))
    runs <- map_dfr(files[file.exists(files)], readRDS) %>%
      select(all_of(names(design)), starts_with("cases"),
             starts_with("net_"), branch_seconds)
    burn_files <- file.path(dir, "burn_ins",
                            paste0(unique(runs$burn_in), ".rds"))
    burn <- map_dfr(burn_files[file.exists(burn_files)], readRDS) %>%
      select(burn_in, starts_with("pfpr"), burn_seconds)
    runs <- inner_join(runs, burn, by = "burn_in")
  }
  runs %>%
    group_by(burn_in) %>%
    filter(n() == sum(design$burn_in == burn_in[1])) %>%
    ungroup()
}

# the net branches, with y = log(cases with nets / cases without), the
# burn-in's no-net branch. Cases are floored at one case in 3 years in
# 100,000 people (malariasimulation's population), so that a branch that
# eliminates (no cases) keeps a finite y; reported when it happens
net_branches <- function(runs) {
  floor <- 1 / (100000 * post_years)
  if (any(runs$cases < floor)) {
    message(sum(runs$cases < floor), " runs with no cases: floored at ",
            signif(floor, 3), " per person per year")
  }
  runs %>%
    group_by(burn_in) %>%
    mutate(cases_none = cases[branch == 0]) %>%
    ungroup() %>%
    filter(branch > 0) %>%
    mutate(y = log(pmax(cases, floor) / cases_none))
}
