# Related models of ITN entomological effectiveness by resistance, net age and product (4 Dec 2026)

(Written by a literature-review agent; open-access pages, abstracts and preprints only; no one contacted.)

Sources searched: Europe PMC (journals plus bioRxiv, medRxiv, Research Square, verixiv, Preprints.org), the bioRxiv
API (version histories), NIH RePORTER, UKRI Gateway to Research, Imperial/LSTM/LSHTM profiles and thesis repositories,
general web search, and the full texts already downloaded in `../../durability/lit/`. Not reachable: the Gates and
Wellcome grant databases (no API; web search only), ASTMH/MIM abstract books (not found online), Spiral thesis search.

Column codes in tables (a) and (b): **R** = models resistance, **A** = net age / insecticide decay / physical
durability, **P** = distinguishes individual products (brands), **T** = distinguishes net types (pyrethroid-only,
PBO, chlorfenapyr, pyriproxyfen), **D** = uses delayed mortality (72 h vs 24 h). A dash means not modelled.

## (a) Published studies

### a1. Bioassay-to-hut links and hut-trial meta-analyses

| Study | Data | R | A | P | T | D | Method | Findings relevant to product or durability | Link |
|---|---|---|---|---|---|---|---|---|---|
| Strode et al. 2014, PLoS Med | Hut and bioassay studies to 2013 | R | - | - | - | - | Random-effects meta-analysis of risk differences, by resistance category | Resistance associated with lower hut mortality; no product or age analysis | [doi](https://doi.org/10.1371/journal.pmed.1001619) |
| Churcher et al. 2016, eLife | Meta-analyses M1 (bioassay vs hut, 21 points), M2 (PBO in bioassays), M3 (PBO in huts) | R | A | - | T | - | Logistic bioassay-to-hut curve; PBO effect via synergist bioassays; decay from 20-wash hut arms | Basis of the Imperial net parameters; pyrethroid-only vs PBO class only; 24 h | [doi](https://doi.org/10.7554/eLife.16090) |
| Nash et al. 2021, Curr Res Parasitol Vector Borne Dis | 135 hut trials from 115 studies (ITN and IRS), Africa | R | - | - | T | - | Bayesian hierarchical models of mortality, feeding, deterrence vs bioassay mortality; hut design (West vs East African) | States explicitly that products within a class are not distinguished ("too few datapoints for trials using the same net brands"); unwashed nets only for the resistance curve | [doi](https://doi.org/10.1016/j.crpvbd.2021.100047) |
| Challenger et al. 2023, Curr Res Parasitol Vector Borne Dis | Nash 2021 database | - | - | - | - | - | Between-hut, between-night variability; power | Overdispersion large; motivates trial-level random effects | [doi](https://doi.org/10.1016/j.crpvbd.2023.100115) |
| Kont et al. 2023, Curr Res Parasitol Vector Borne Dis | Intensity bioassays, Burkina Faso, 7 years | R | - | - | - | - | Bayesian dose-response (flexible) for intensity assays | Resistance heterogeneity within populations; feeds Denz et al. (b1) | [doi](https://doi.org/10.1016/j.crpvbd.2023.100125) |
| Lissenden, Kont et al. 2021, Insects | Bioassay and hut data by pyrethroid | R | - | (AI) | - | - | Meta-analysis comparing deltamethrin, permethrin, alpha-cypermethrin | Differences between pyrethroid AIs, not brands | [doi](https://doi.org/10.3390/insects12090826) |
| Gleave et al. 2021, Cochrane | 10 hut trials, 4 village trials, 2 CRTs (PBO vs pyrethroid-only) | R | (washed) | by product subgroup | T | - | Risk ratios stratified by bioassay resistance level (high/moderate/low) | PBO benefit clear at high resistance, unclear at low; benefit not sustained after 20 washes | [doi](https://doi.org/10.1002/14651858.CD012776.pub3) |
| Barker et al. 2023, PLoS One | CRTs and hut trials of dual-AI nets (search Jul 2022) | - | - | - | T | - | Systematic review / meta-analysis | Class-level; no Cochrane dual-AI review found as of Dec 2026 | [doi](https://doi.org/10.1371/journal.pone.0289469) |
| Lissenden et al. 2025, Malar J | 9 hut trials, partially treated nets, several products, East/West sites | - | - | (several) | - | - | Mixed-effects logistic meta-analysis | Fully treated nets beat panel-restricted designs | [doi](https://doi.org/10.1186/s12936-025-05264-2) |
| Tungu et al. 2026, Parasit Vectors | 10 WHO hut trials at Muheza 2006-2017: Interceptor, DuraNet, PermaNet 2.0, Olyset; unwashed and 20-wash arms | R | (washed) | P (descriptive) | - | - | Random-effects meta-analysis of risk ratios, before vs after resistance | Same brands at one site: mortality RR susceptible/resistant 6.7 (An. gambiae, unwashed); brand-level trajectories reported, not modelled | [doi](https://doi.org/10.1186/s13071-026-07294-4) |
| Assenga et al. 2026, Malar J | 4 hut designs, one Tanzanian site | - | - | - | - | - | GLMMs | Hut design changes endpoints | [doi](https://doi.org/10.1186/s12936-026-06066-w) |
| Kibondo et al. 2022, Parasit Vectors | IG2 in cone, tunnel, I-ACT and huts | - | (washed) | - | - | D | Testing-modality comparison | 72 h needed for chlorfenapyr | [doi](https://doi.org/10.1186/s13071-022-05207-9) |
| Ngufor et al. 2022, Malar J (Churcher co-author) | Hut trial Olyset Plus vs PermaNet 3.0, Benin | R | (washed) | P | T | - | Head-to-head trial | Within-class product difference in one site | [doi](https://doi.org/10.1186/s12936-022-04041-9) |
| Riveron 2019 J Infect Dis; Menze 2020 Genes; Tazokong 2025 Malar J | Huts with genotyped An. funestus, Cameroon | R (genotype) | - | P | T | - | Survival by genotype in huts | Metabolic-resistance markers reduce PBO and pyrethroid net efficacy | [1](https://doi.org/10.1093/infdis/jiz139) [2](https://doi.org/10.3390/genes11020143) [3](https://doi.org/10.1186/s12936-025-05542-z) |

### a2. Transmission models parameterised from hut data

| Study | Data | R | A | P | T | D | Method | Findings relevant to product or durability | Link |
|---|---|---|---|---|---|---|---|---|---|
| Le Menach et al. 2007, Malar J; Killeen et al. 2007, PLoS Med; Killeen & Smith 2007, TRSTMH | Hut outcome definitions | - | - | - | - | - | Feeding-cycle models (deter, kill, feed) | Structural basis for later hut-to-transmission links | [1](https://doi.org/10.1186/1475-2875-6-10) [2](https://doi.org/10.1371/journal.pmed.0040229) [3](https://doi.org/10.1016/j.trstmh.2007.04.022) |
| Briët, Hardy & Smith 2012; Briët et al. 2013 (OpenMalaria), Malar J | Literature hut and durability values | R | A | - | - | - | Sensitivity of effective net lifetime; cost-effectiveness under resistance | Resistance and decay assumptions, not estimated per product | [1](https://doi.org/10.1186/1475-2875-11-20) [2](https://doi.org/10.1186/1475-2875-12-77) |
| Sherrard-Smith et al. 2022, Lancet Planet Health (MINT basis) | Churcher 2016 curves; hut trials of washed nets | R | A | - | T | - | Wash-decay rate logit(γ) = μ + ρ(l − 0.5), with l = hut mortality of the new net; μ, ρ pooled over pyrethroid-only and PBO; converted to years via a 2.64-year susceptible half-life | Decay class-pooled and tied to new-net mortality; supplement says "experimental hut trials with field-aged nets are urgently needed"; no products | [doi](https://doi.org/10.1016/S2542-5196(21)00296-5) |
| Sherrard-Smith et al. 2022, Nat Commun | Hut trials (Benin, Burkina Faso, others) and CRT outcomes | R | - | - | T | - | Hut-to-CRT validation | Hut data predict CRT effects | [doi](https://doi.org/10.1038/s41467-022-30700-1) |
| Churcher, Stopard, Hamlet et al. 2024, Lancet Glob Health | Review to Nov 2023: 26 pyrethroid-pyrrole vs pyrethroid-only comparisons, 41 PBO comparisons; IG2 and PermaNet Dual | R | A (assumed) | - (2 brands pooled) | T | D | Binomial curve of 72 h mortality vs pyrethroid-only net; individual-based model vs Benin/Tanzania CRTs | 14 of 25 studies outliers of a single trend (vs 5/18 for PBO); decay assumed equal to a pyrethroid-only net of matched mortality, "analysis needs repeating once data from field-aged ITNs are available" | [doi](https://doi.org/10.1016/S2214-109X(24)00329-2) |
| Unwin et al. 2023, Nat Commun | Churcher 2016 parameters, trials | R | A | - | - | - | Direct vs indirect protection | Uses class-level net parameters | [doi](https://doi.org/10.1038/s41467-023-36356-9) |
| Champagne, Lemant et al. 2025, Nat Commun (Swiss TPH, IHI) | 10 hut trials (7 East, 3 West Africa) of IG2 and Olyset Plus; RCT net-use surveys | (implicit in trial) | A | P (2 products) | T | D | Bayesian hut model (deterrence, pre/post-prandial killing) into vectorial capacity; Weibull functional survival; linear insecticidal decay between new and washed/aged estimates | Resistance not modelled ("implicitly included in the entomological efficacy"); functional survival dominated Olyset Plus decline; online dashboard | [doi](https://doi.org/10.1038/s41467-025-66130-y) |
| Golumbeanu et al. 2024, PLoS Comput Biol (AnophelesModel R package) | Briët 2020 hut-based logistic models; PMI durability data | - | A | - | - | - | Package interfacing bionomics and intervention effects | No resistance input, no brand parameters | [doi](https://doi.org/10.1371/journal.pcbi.1011609) |
| Selvaraj et al. 2020, PLoS Comput Biol (EMOD); Gervas et al. 2026, Parasit Vectors | Genotype-based resistance; Tanzania calibration | R (genotype) | A | (IG2, PBO brands named) | T | - | Agent-based model with resistance evolution | Net-type sequencing scenarios; efficacy inputs from literature | [1](https://doi.org/10.1371/journal.pcbi.1008121) [2](https://doi.org/10.1186/s13071-026-07611-x) |
| Tshiakuisha, Glover, ..., Churcher 2026, Curr Res Parasitol Vector Borne Dis | DRC discriminating-dose bioassays since 2009 | R | A | - | T | - | Temporal resistance estimate into transmission model | 8.6% of cases 2009-2024 attributed to resistance | [doi](https://doi.org/10.1016/j.crpvbd.2026.100439) |
| Hobbs & Hastings 2025, PLoS Comput Biol (and 2024 bioRxiv series) | Bioassay-to-hut regression (β0 = 0.48, β1 = 0.15) from their earlier model | R | A (decay) | - | - | - | Polygenic resistance-management simulations | Insecticide decay raises selection; not an efficacy estimate | [doi](https://doi.org/10.1371/journal.pcbi.1012944) |
| Larsen & Church 2021, AJTMH; Grossman et al. 2020, Parasit Vectors | DHS plus MAP resistance; alternative bioassays | R | - | - | - | - | Survey regression; bioassay variants | No association of resistance with ITN effectiveness in DHS; bioassay choice changes inferred impact | [1](https://doi.org/10.4269/ajtmh.20-0229) [2](https://doi.org/10.1186/s13071-020-04055-9) |

### a3. Durability (insecticide decay, physical integrity, attrition) with product comparisons

| Study | Data | R | A | P | T | D | Method | Findings relevant to product or durability | Link |
|---|---|---|---|---|---|---|---|---|---|
| Briët, Koenker, Norris et al. 2020, Malar J | Durability studies in 7 countries, 2009-2014, 8 brands; cone bioassays and HPLC content; Benin release-recapture hut data (Kisumu vs Akron) | R (susceptible vs resistant strain) | A | P | - | - | Bayesian (JAGS): per-brand scaling γ of content onto PermaNet 2.0 lethality (e.g. Olyset 0.35, Interceptor 0.68, NetProtect 0.83, DuraNet 1.04); logistic hut functions of content and holed area; vectorial capacity per cohort | Country variance in survival, use and integrity 1.8-4.6 times brand variance; brand content differences stable over time; no fitted half-lives; hut link from one Benin dataset | [doi](https://doi.org/10.1186/s12936-020-03383-6) |
| Lorenz et al. 2020, PLoS Med | RCT of Olyset, PermaNet 2.0, NetProtect; 10,571 nets, 3,393 households, Tanzania, 10/22/36 months | - | A | P | - | - | Survival analysis; bioefficacy and content by product | Median functional survival 2.0 / 2.5 / 2.6 years; products differ | [doi](https://doi.org/10.1371/journal.pmed.1003248) |
| Kilian et al. 2021 (two papers), Malar J; Kilian et al. 2015 | PMI/VectorWorks durability in 4 countries; Nigeria regions | - | A (physical) | P | - | - | Survival by product and environment; resistance-to-damage score | Physical durability varies by product and by use environment | [1](https://doi.org/10.1186/s12936-020-03549-2) [2](https://doi.org/10.1186/s12936-020-03570-5) [3](https://doi.org/10.1186/s12936-015-0640-4) |
| Mechan et al. 2022 (LLINEUP), Curr Res Parasitol Vector Borne Dis | Olyset Net, Olyset Plus, PermaNet 2.0, PermaNet 3.0; 2 years, Uganda | - | A | P | T | - | Content and cone bioefficacy over time | Steep PBO loss; bioefficacy of PBO nets declined | [doi](https://doi.org/10.1016/j.crpvbd.2022.100092) |
| Field-aged hut series: Agbevo et al. 2024 Malar J (Benin, 12/24/36 months); Martin et al. 2024 PLOS GPH and Curr Res Parasitol Vector Borne Dis (Tanzania); Syme et al. 2025 Parasit Vectors (washed vs field-aged) | Hut trials of IG2, Royal Guard, PermaNet 3.0, Olyset Plus and comparators after household use | R | A | P | T | D | Per-trial GLMMs | IG2 hut mortality 58% new to 36% (12 m) and 31% (24 m) in Covè; chlorfenapyr retention 15% at 36 m; washing overstates IG2 end-of-life mortality | [1](https://doi.org/10.1186/s12936-024-05199-0) [2](https://doi.org/10.1371/journal.pgph.0002586) [3](https://doi.org/10.1016/j.crpvbd.2024.100216) [4](https://doi.org/10.1186/s13071-025-06743-w) |
| Fagbohoun et al. 2026, PLOS GPH (New Nets Project, Mozambique) | Content and bioassays of IG2 and PBO nets to 24 months | R | A | P | T | D | Descriptive | IG2 alpha-cypermethrin 66%, chlorfenapyr 32%, PBO 8% of baseline at 24 months | [doi](https://doi.org/10.1371/journal.pgph.0005306) |
| Lukole et al. 2024, Malar J | Tanzania dual-AI CRT, fabric integrity | - | A (physical) | P | T | - | Secondary analysis of trial outcomes by net condition | Textile durability modifies dual-AI net impact | [doi](https://doi.org/10.1186/s12936-024-05020-y) |
| Vinit et al. 2020, Nat Commun; Bubun et al. 2022, 2024, Malar J; Koinari et al. 2023 | PNG: PermaNet 2.0 before/after a formulation change; Yahe | - | A | P | - | - | Bioefficacy by production lot/brand; XRF content | Product quality changes cut bioefficacy; brand-specific short duration | [1](https://doi.org/10.1038/s41467-020-17456-2) [2](https://doi.org/10.1186/s12936-022-04392-3) [3](https://doi.org/10.1186/s12936-024-05005-x) [4](https://doi.org/10.3389/fpara.2023.1258429) |
| Ochomo et al. 2013, Malar J; Randriamaherijaona et al. 2015, Malar J | Holed nets vs resistance, Kenya and lab/hut | R | A (holes) | - | - | - | Field/hut comparisons | Holes matter more against resistant mosquitoes | [1](https://doi.org/10.1186/1475-2875-12-368) [2](https://doi.org/10.1186/s12936-015-0836-7) |
| Green et al. 2021, AJTMH; Skovmand et al. 2021, 2025, Malar J | Surface vs total deltamethrin (Lao); bioavailable surface content | - | A | P | - | - | Exponential decay of surface content | Surface content predicts bioefficacy better than total | [1](https://doi.org/10.4269/ajtmh.21-0144) [2](https://doi.org/10.1186/s12936-021-03897-7) [3](https://doi.org/10.1186/s12936-025-05602-4) |
| Wills et al. 2013; Massue et al. 2016; Diouf et al. 2022; Mvungi et al. 2025; Smith et al. 2021 | Physical durability / attrition by brand | - | A (physical) | P | (T) | - | Survival analyses | Physical survival differs by brand and site; Diouf: 8 brands in Senegal | [1](https://doi.org/10.1186/1475-2875-12-242) [2](https://doi.org/10.1186/s12936-016-1225-6) [3](https://doi.org/10.1186/s12889-022-13051-w) [4](https://doi.org/10.1186/s12936-025-05704-z) [5](https://doi.org/10.1186/s12936-021-03978-7) |
| Bertozzi-Villa et al. 2021, Nat Commun | National net stock-and-flow, DHS/MIS | - | A (retention) | - | - | - | Bayesian stock-and-flow, retention half-lives by country | Net loss, not insecticide decay | [doi](https://doi.org/10.1038/s41467-021-23707-7) |
| Glover, Koenker, Niang, Kolaczinski, Churcher 2026, eLife | DHS/MIS, 6 countries, 146 subnational regions | - | A (use/retention) | - | T | - | Bayesian use/access/retention model into transmission model | Nets used for 21 months on average (12-38 by region) | [doi](https://doi.org/10.7554/eLife.108745) |

### a4. Delayed mortality

| Study | Data | R | A | P | T | D | Method | Findings | Link |
|---|---|---|---|---|---|---|---|---|---|
| Viana et al. 2016, PNAS | Lab exposures of resistant An. gambiae | R | - | - | - | D | Survival modelling | Delayed mortality cuts transmission potential | [doi](https://doi.org/10.1073/pnas.1603431113) |
| Hughes et al. 2020, Parasit Vectors | Burkina Faso populations after PermaNet 2.0 | R | - | - | - | D | Longitudinal survival | Minimal delayed mortality in 3 of 4 populations | [doi](https://doi.org/10.1186/s13071-019-3872-2) |
| Glunt et al. 2018, Evol Appl | Lab and theory | R | - | - | - | D | Empirical plus model | Sub-lethal effects partly offset resistance | [doi](https://doi.org/10.1111/eva.12574) |
| Odufuwa et al. 2024, Parasit Vectors | Exposure time and scoring time vs metabolic resistance | R | - | - | T | D | Lab bioassays | Holding time changes measured mortality for resistant strains | [doi](https://doi.org/10.1186/s13071-024-06190-z) |

### a5. Net type and coverage products that use resistance-adjusted efficacy

| Study | Data | R | A | P | T | D | Method | Findings | Link |
|---|---|---|---|---|---|---|---|---|---|
| Tan, van den Berg, Saddler et al. 2025, medRxiv (MITN model, MAP) | WHO distribution and manufacturer deliveries, DHS/MIS, 44 countries 2006-2024 | - | A (net age) | - | T | - | Multitype stock-and-flow, subnational | Net type and age shares; public-sector only | [doi](https://doi.org/10.1101/2025.11.25.25341025) |
| Tan, Jayaseelen, Saddler, ..., Golding, ..., Symons 2026, medRxiv | Golding et al. resistance model (IR Mapper, Malaria Threats Map); Nash 2021 two-part model; MITN shares | R | A | - | T | - | "Efficacy-adjusted use"; Weibull bioefficacy decay fitted to 24 h bioassay data (half-life 2.22 years) | Assumes the same decay for all net types; no products. Nick is a co-author | [doi](https://doi.org/10.64898/2026.08.13.26360347) |

## (b) In-progress work and people

Certainty that the work is current: **high** = preprint or version posted in the last 6 months or an active grant;
**medium** = posted 6-18 months ago or inferred from author lists; **low** = indirect evidence only.

| Item | People (affiliation) | What | Evidence | Certainty current |
|---|---|---|---|---|
| Denz et al., "Inferring a novel insecticide resistance metric and exposure variability in mosquito bioassays across Africa" | Adrian Denz (Nottingham), Mara Kont (Imperial), Antoine Sanou (CNRFP Burkina Faso), Tom Churcher (Imperial), Ben Lambert (Oxford Statistics) | Mechanistic model of insecticide-induced mortality separating exposure variability from tolerance; fitted jointly to discriminating-dose bioassays across Africa, intensity bioassays from Burkina Faso and concurrent hut trials of pyrethroid-only ITNs; predicts hut mortality from bioassays | bioRxiv 10.1101/2024.03.09.584248; six versions, v1 13 Mar 2024 to v6 28 Sep 2026; no published version yet (bioRxiv API) [link](https://www.biorxiv.org/content/10.1101/2024.03.09.584248) | high |
| Mara Kont PhD | Imperial, MRC studentship; supervisors Churcher, Lambert, Bhatt | "Public health impact of the spread of pyrethroid resistance in malaria vectors" (UKRI studentship 2277065, listed closed) | [profile](https://profiles.imperial.ac.uk/mara.kont17); [GtR](https://gtr.ukri.org/projects?ref=studentship-2277065) | medium (thesis not found on Spiral) |
| Fairbanks et al., hut design and vectorial capacity | Emma Fairbanks (Univ. Manchester), Alphonce Assenga, Olukayode Odufuwa, Jason Moore, Sarah Moore (IHI), Raphael N'Guessan | Bayesian hierarchical hut model: host-seeking model (deterrence, pre-prandial killing, night-to-night variation) and post-prandial mortality with hut and net effects as hazard ratios on a cloglog link; 4 hut designs x 8 ITNs new and 20-washed, one Tanzanian site | Research Square 17 Sep 2026 [link](https://doi.org/10.21203/rs.3.rs-10681634/v1); bioRxiv 25 Aug 2026 [link](https://doi.org/10.64898/2026.08.24.746696); BIOMATH 2025 abstract comparing I-ACT and huts [link](https://research.manchester.ac.uk/en/publications/comparing-methods-for-novel-insecticide-treated-net-evaluation-fo/) | high |
| Moore et al., "A functional durability framework for ITNs" | Sarah Moore (IHI/Swiss TPH), Dennis Massue (NIMR), Watson Ntabaliba (IHI), Olivier Briët (ECDC), Tom Smith (Swiss TPH) | I-ACT bioassays of field-aged Olyset, PermaNet 2.0, NetProtect from the Lorenz 2020 RCT; differential-equation model with hyperbolic holed-area and saturating insecticide-content terms | Research Square 1 Jul 2026 [link](https://doi.org/10.21203/rs.3.rs-10026662/v1). Finding: brand mortality differences "largely explained by linear scaling of insecticide concentration, with a shared parameter" for half-maximal effect; susceptible An. gambiae only | high |
| Reid et al., surface vs total AI content in PBO nets | Emma Reid, Gemma Harvey, David Weetman (LSTM), Frank Mechan (IVCC), Janet Hemingway, Kinshasa partners | Cone bioefficacy vs surface and total content (HPLC) of nets from 3 durability trials | Research Square 24 Nov 2026 [link](https://doi.org/10.21203/rs.3.rs-11693787/v1) | high |
| Martin et al., dual-AI hut trials in Tanzania | Jackline Martin, Jo Lines, Louisa Messenger, Mark Rowland (LSHTM), Tom Churcher, Dominic Dee (Imperial), Charles Wondji, Alphaxard Manjurano (NIMR) | Huts at 2 sites: MAGNet, Olyset Plus, Veeralin, PermaNet 3.0, IG2; 24 h and 72 h; An. funestus genotypes (4.3 kb SV, CYP9K1) | medRxiv 30 Jul 2026 [link](https://doi.org/10.64898/2026.07.27.26359071) | high (new data with product arms and 72 h) |
| Sanou et al., site-specific IG2 and Royal Guard efficacy | Antoine Sanou, Moussa Guelbeogo (CNRFP), Isaac Stopard, Dominic Dee, Tom Churcher (Imperial), Philip McCall, Geraldine Foster, Hilary Ranson (LSTM) | Huts in SW Burkina Faso vs highly resistant An. gambiae | Research Square 31 Mar 2026 [link](https://doi.org/10.21203/rs.3.rs-9258699/v1) | medium-high |
| Imperial vector-control modelling group | Tom Churcher, Isaac Stopard (postdoc), Dominic Dee, Andrew Glover (a.glover18@imperial, role not stated), Joseph Biggs, Joseph Challenger | churcher2024 follow-ups: field-aged IG2 data (Sanou, Martin, Sovegnon 2024), retention (Glover 2026), DRC resistance burden (Tshiakuisha 2026) | Author lists above; Sovegnon 2024 [doi](https://doi.org/10.1186/s13071-024-06372-9); Tapsoba 2025 [doi](https://doi.org/10.1186/s12936-025-05732-9) | medium (no paper yet re-estimating dual-AI decay from field-aged huts; churcher2024 says it is needed) |
| Ellie Sherrard-Smith | Moved to LSTM Oct 2024 (Senior Lecturer); UKRI Future Leaders Fellowship MR/T041986 "Next-generation vector control for malaria: product profiling to implementation"; IVCC modelling adviser | MINT parameters; current stated focus is emissions costs of vector control | [LSTM profile](https://lstmed.ac.uk/people/ellie-sherrard-smith/); [GtR](https://gtr.ukri.org/projects?ref=MR%2FT041986%2F2) | low for net-efficacy work |
| Swiss TPH / CHAI / MAP net-impact modelling | Clara Champagne, Jeanne Lemant, Monica Golumbeanu, Emilie Pothin (Swiss TPH); Justin Cohen, Tasmin Seethaler (CHAI) | Cascades dashboard (Champagne 2025); retention extension (Floyd et al. 2025 medRxiv); users vs non-users (Suboi et al. 2026 verixiv); hierarchical Bayesian bionomics (Lemant 2026) | [Floyd](https://doi.org/10.1101/2025.08.02.25332507); [Suboi](https://doi.org/10.12688/verixiv.3843.1); [Lemant](https://doi.org/10.1016/j.crpvbd.2026.100411) | medium |
| Physical-durability prediction | Frank Mechan (IVCC), Stephen Poyer, Albert Kilian (Tropical Health), Hannah Koenker, Christen Fornadel | Weighted resistance-to-damage score from 37 sites / 14 countries (~10,000 nets); site Risk Index from 44 sites / 15 countries / 14 products | bioRxiv Mar 2025 [link](https://doi.org/10.1101/2025.03.02.641027); medRxiv May 2026 [link](https://doi.org/10.64898/2026.05.21.26353786) | high |
| IHI non-inferiority programme | Olukayode Odufuwa, Jason Moore, Sarah Moore, Emmanuel Mbuba; IPR Côte d'Ivoire | Second-in-class PBO nets across huts and ambient chambers; multi-country PBO durability study (protocol Mbuba 2023) | Alou et al. Research Square 2026 [link](https://doi.org/10.21203/rs.3.rs-11627205/v1); protocol [doi](https://doi.org/10.1186/s12936-023-04465-x) | high (durability results not yet seen) |
| Portable experimental huts | Louisa Messenger, Richard Oxborough (UNLV) | NIH R21 AI188267 (to Jul 2027); review of fixed huts | [RePORTER](https://reporter.nih.gov/project-details/1R21AI188267-01A1); Oxborough 2026 [doi](https://doi.org/10.1186/s13071-026-07483-1) | high |
| Dual-AI durability monitoring | PMI Evolve, New Nets Project (IVCC), country programmes | Ongoing content/bioefficacy cohorts (Rwanda, Cameroon, Côte d'Ivoire, Nigeria, Mozambique) | Already extracted in `../../durability/data/` (Esch 2026, Cyubahiro 2026, Fagbohoun 2026, PMI Evolve reports) | high |
| Completed theses | Lukole (LSHTM 2025, durability vs epi outcomes); Martin (LSHTM 2024, field-aged huts); Tungu (LSHTM 2024); Mechan (LSTM 2022); Gleave (LSTM); Hellewell (Imperial, routine data vs pyrethroid control) | Data and methods, no pooled product-decay model | [Lukole](https://researchonline.lshtm.ac.uk/id/eprint/4675973); [Mechan](https://archive.lstmed.ac.uk/21469) | complete |

Searched without finding anything current: a Cochrane review of dual-AI nets; a WHO PQ/VCAG modelling analysis of
product differences; Gates or Wellcome grants specifically for hut meta-analysis or net-decay modelling (search
engines only); "Hamel" durability modelling (nothing found).

## (c) Closest overlaps and what is new in our model

1. **Imperial chain: Churcher 2016 -> Sherrard-Smith 2022 (MINT) -> Churcher 2024.** Same question (hut killing
   as a function of bioassay resistance, PBO, chlorfenapyr, decay). Differences: they use the observed local
   bioassay as a fixed covariate; the resistance curve and PBO effect are class-level; decay comes from 20-wash hut
   arms, pooled over pyrethroid-only and PBO nets and tied to new-net mortality; dual-AI decay is assumed equal to a
   matched pyrethroid net; products are pooled (IG2 and PermaNet Dual together); 72 h is used for chlorfenapyr
   comparisons only.
2. **Nash et al. 2021.** Bayesian hierarchical model over 135 hut trials with resistance and hut-design terms. It
   states that products are not distinguished and analyses unwashed nets only.
3. **Denz, Kont, Sanou, Churcher, Lambert (bioRxiv v6, Sep 2026; in progress).** Joint fit of bioassays and huts
   with a mechanistic exposure/tolerance model, closest to our latent-k link. Pyrethroid-only nets, Burkina Faso
   intensity data; no net age, no products, no PBO or chlorfenapyr.
4. **Briët et al. 2020.** The only multi-brand estimate of insecticidal activity effects (8 brands): brand
   lethality scaling factors from cone bioassays and content. The hut link comes from one Benin dataset. They found
   country variance exceeded brand variance.
5. **Fairbanks et al. 2026 (preprint).** Bayesian hut model with hazard ratios on a cloglog link, the same scale
   as our net hazards; 8 ITNs at one site; no resistance or age covariates.
6. **Champagne et al. 2025.** Product-specific (IG2, Olyset Plus) hut efficacy into a cascade. Resistance is
   implicit; decay is linear between new and washed or aged estimates.
7. **Moore et al. 2026 (preprint) and Lorenz et al. 2020.** Brand differences explained by scaling insecticide
   content with a shared dose-response, but tested with susceptible mosquitoes and 3 pyrethroid-only products.
8. **Tan et al. 2026 (Nick co-author).** Resistance-adjusted coverage using the Golding resistance model and Nash
   curves, with the same decay for all net types and no products. Our estimates could replace its efficacy inputs.

**What is new in ours, judged against everything found:**
- Population resistance k is a latent quantity shared with the resistance map, not a plugged-in site bioassay.
- Pyrethroid killing is a hazard spline in k, with PBO restoration and chlorfenapyr added as separate hazards.
  Others fit class-level logistic curves or pairwise risk ratios.
- Net-age decay half-lives are estimated per active ingredient from hut data. Elsewhere decay is pooled across
  classes (Sherrard-Smith 2022), assumed equal to pyrethroid (Churcher 2024), linear per product at one site
  (Champagne 2025), or estimated from bioassays rather than huts (Briët 2020, Moore 2026).
- A product random effect on the net hazard across 75 trials, then averaged with DHS/MIS product shares within
  net types. No study found does either; Nash 2021 and Churcher 2024 say there were too few same-brand trials.
- 24 h and 72 h counts fitted jointly, so delayed mortality is estimated across net types. Others use 72 h only for
  chlorfenapyr arms or study it in the lab.
- Trial/site exposure random effects. These are shared with Nash, Challenger and Fairbanks, so not new on their own.

## (d) Has anyone estimated per-product durability (insecticide decay by brand) from hut or bioassay data?

**From pooled hut data: no study found.** The field-aged hut series (Agbevo 2024 Benin; Martin 2024 Tanzania; Syme
2025; Sovegnon 2024; Martin 2026) report per-product mortality at 12, 24 and 36 months trial by trial. None fits a
decay model across trials. Churcher 2024 and Sherrard-Smith 2022 both say such data are needed.

**From bioassay and chemical data, per brand:**
- Briët et al. 2020: 8 brands in 7 countries over up to 5 years. They estimated per-brand content-to-lethality
  scaling and described content trajectories, but did not fit half-lives. Brand differences were stable over time
  and small next to country differences.
- Lorenz et al. 2020 and Moore et al. 2026: 3 products, 10,571 nets in one Tanzanian RCT. They estimated functional
  survival per product (median 2.0 to 2.6 years) and per-brand content scaling with a shared dose-response, using
  susceptible mosquitoes.
- Single-site cohorts with content and cone/tunnel data by product: Mechan 2022 (4 products, Uganda); Gichuki 2021;
  Chalageri 2025 (India: median functional survival about 8, 5.7 and 2.5 years for Veeralin, MAGNet and Olyset
  Plus); Fagbohoun 2026; Esch 2026; Cyubahiro 2026; PMI Evolve. All are descriptive or single-study GLMs.
- Champagne et al. 2025: product-specific (IG2 and Olyset Plus) linear insecticidal decay from new vs washed/aged
  hut estimates in Tanzania. This is the nearest hut-based per-product decay, from one setting and two products.

So a per-AI hut-based decay across 75 trials, with a product random effect, appears to be new. The largest
per-brand evidence (Briët 2020) suggests brand differences in insecticidal decay are smaller than site differences.
That is consistent with a modest product variance.
