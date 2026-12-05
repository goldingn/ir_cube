# Roots for the hut-model scripts. Run scripts from the repository root, as the rest of the repository, or set HUT_DIR.
#   HUT         this folder: code and input data, laid out as the working folder (share_v1/, joint_v4/, ...)
#   HUT_CHECKS  the working folder that holds the large outputs; environment variable HUT_OUT, default the original
#               location ~/ir_cube_checks/2026-11-30_epi_impact (not in git)
#   HUT_OUT     outputs of the hut-model folders (HUT_CHECKS/dual_ai): fits, jobs, Stan data, results, figures, draws
#   SV_OUT      outputs of the current model (HUT_OUT/share_v1)
#   FEED_OUT    outputs of the feeding, entering and exiting work (HUT_OUT/feeding): results, figures, logs
#   MINT_OUT    outputs of the transmission simulations (HUT_CHECKS/mint_sim)
#   HUT_DATA    the hut-model data (arms, trials, bioassays) the Stan data are built from: environment variable HUT_DATA, a
#               folder under HUT, default joint_v4/data_v6 (bioassay_audit/data_v7: share_v1/export_version.sh)
HUT <- normalizePath(Sys.getenv("HUT_DIR", "analysis/hut_model"), mustWork = TRUE)
HUT_CHECKS <- path.expand(Sys.getenv("HUT_OUT", "~/ir_cube_checks/2026-11-30_epi_impact"))
HUT_OUT <- file.path(HUT_CHECKS, "dual_ai")
SV_OUT <- file.path(HUT_OUT, "share_v1")
FEED_OUT <- file.path(HUT_OUT, "feeding")
MINT_OUT <- file.path(HUT_CHECKS, "mint_sim")
HUT_DATA <- normalizePath(file.path(HUT, Sys.getenv("HUT_DATA", "joint_v4/data_v6")), mustWork = TRUE)
