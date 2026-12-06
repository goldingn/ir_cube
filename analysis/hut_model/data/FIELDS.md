# Stan data fields

The fields of `HUT_OUT/stan_data/<fit>.rds`, for the final fit (`final`) and the four k-form fits (`KFORM_FITS`),
written by `build_stan_data.R`. Every fit has every field; the k-form fits have empty feeding and entering arrays
(`NF = ND = 0`, `NBK = NH = 0`). The data tables behind them are in `HUT_OUT/stan_data/tables/`: `trials.csv` (with
each trial's hut design and dominant species), `arms.csv` (with each arm's feeding and entering counts and experiment
block), `bioassays.csv`, `nearby.csv`, `product_key.csv`, `product_index.csv`, and `behaviour.csv` (one row per feeding
or entering observation of the final fit: quantity `feeding` or `deterrence`, arm `a`, block `b`, `y`, `n`, `off`).

## Trials, sites and populations
- `T` number of trials
- `S` number of sites
- `site_t[T]` site of each trial
- `era_t[T]` 1: trial before 2015 (early-era shift of exposure and 24 h share)
- `fun_t[T]` 1: An. funestus group dominant in the trial (resistance scaling); written for every fit, unused by
  the Churcher forms
- `east_s[S]` 1: East African site (East PBO share, resistance scaling)
- `P` number of populations (trials sharing a bioassay test)
- `year_p[P]` (year - 2015) / 10 of each population
- `site_p[P]` site of each population

## Bioassay mortality structure
- `I` number of pyrethroids (permethrin, deltamethrin, alpha-cypermethrin, lambda-cyhalothrin)
- `ref_i` reference pyrethroid (deltamethrin), whose pyrethroid offset is 0
- `R` number of bioassay regions
- `r_s[S]` region of each site (0: unlocated Churcher compilation site, the mean of the regions)
- `free_a[S]` 0: site level fixed at 0 (Ethiopia)
- `free_b[S]` 0: site slope fixed at 0 (Ethiopia; Churcher sites)
- `L` number of latent (population, pyrethroid) pairs
- `pop_l[L]`, `pyr_l[L]` population and pyrethroid of each pair
- `NB` number of trial bioassays
- `lat_b[NB]` pair of each bioassay
- `N_b[NB]` mosquitoes tested
- `X_b[NB]` survivors
- `rho_b[NB]` overdispersion of the bioassay's insecticide

## Nearby IR cube bioassays (25 km, within 3 years of a population at the site)
- `NN` number of nearby bioassays
- `NLOC` number of IR cube grid cells
- `NG` number of site groups (a site, or sites tied for nearest)
- `W_g[NG, S]` equal weights over each group's sites
- `grp_n[NN]`, `loc_n[NN]`, `pyr_n[NN]` group, cell and pyrethroid of each bioassay
- `t_n[NN]` (year - 2015) / 10
- `N_n[NN]` mosquitoes tested
- `X_n[NN]` survivors
- `rho_n[NN]` overdispersion of the bioassay's insecticide

## Hut arms
- `A` number of arms
- `type_a[A]` 0 untreated, 1 pyrethroid-only, 2 PBO, 3 dual-AI
- `trial_a[A]` trial of each arm
- `lat_a[A]` the arm's (population, net pyrethroid) pair (0: untreated)
- `age_a[A]` years of household use of the net
- `n_a[A]` mosquitoes collected
- `has24[A]`, `has72[A]` 1: 24 h / 72 h mortality reported
- `x24[A]`, `x72[A]` survivors at 24 h / 72 h (0 where not reported)
- `NP` number of products
- `prod_a[A]` product of each arm (0: untreated)

## k form and likelihood
- `k_form` 1 spline, 2 linear, 3 Churcher et al. fixed, 4 Churcher et al. refitted; the order of `KFORM_FITS`. The
  final fit is 1. The Churcher forms have no product effects and no resistance scaling.
- `NBS` number of spline basis functions (12)
- `knots_s[NBS + 4]` clamped knot vector on [0, 1]
- `c1_mean` prior mean of c_1, the log pyrethroid hazard at k = 0 of the spline (final -0.99 + 1.02 qnorm(0.1) =
  -2.297; k-form fits log 0.1; read only by the spline form)
- `chf_v[4]` Churcher et al.'s medians: a, b (pyrethroid-only log-logistic), alpha_1, alpha_2 (dual-AI)
- `temper_pbo` 1: PBO arms in the likelihood (final); 0: PBO arms carry no likelihood (k-form fits)
- `temper`: power on every hut-trial log-likelihood; 1 in fits, set per rung by the stepping stones

## Feeding and entering (final fit; empty in the k-form fits)
- `NBK` number of experiment blocks
- `NF` number of arms with blood-fed counts
- `a_f[NF]`, `blk_f[NF]` arm and block of each
- `n_f[NF]` denominator (mosquitoes collected)
- `y_f[NF]` blood-fed (alive + dead)
- `NH` number of hut designs for feeding (2: West African; East African with Ifakara)
- `hut_f[NF]` hut design of each feeding observation
- `ND` number of arms with entry counts and hut-nights
- `a_d[ND]`, `blk_d[ND]` arm and block of each
- `y_d[ND]` mosquitoes collected (entered)
- `off_d[ND]` log hut-nights

