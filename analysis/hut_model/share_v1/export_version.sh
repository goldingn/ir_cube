#!/usr/bin/env bash
# Stan data of the current model variants from another version of the hut-model data, under new names, leaving the
# existing Stan data untouched: the export chain (nearby_v2/stage2/export_data.R -> share_v1/export_data.R ->
# export_cond.R -> add_options.R) runs on HUT_DATA in a temporary output folder (the nearby IR cube records linked
# from the real one), and only the variants below are copied to <SV_OUT>/runpod/data/<variant><suffix>.rds. Refuses
# to overwrite an existing file unless REPLACE=1 (for rebuilding the sets this script made).
#   systemd-run --user --scope -p MemoryMax=8G analysis/hut_model/share_v1/export_version.sh bioassay_audit/data_v7 _v7
# Run from the repository root. Arguments: the data folder under analysis/hut_model, the name suffix. DEST overrides the
# destination folder (e.g. to compare a rebuild of data_v6 with the Stan data in use).
set -euo pipefail
data="$1"; suffix="$2"
variants=(f3a_splP f3a_splPD f3a_splPE f3a_splPDE f3a_splPDEN)
hut="${HUT_DIR:-analysis/hut_model}"
real="${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}"
dest="${DEST:-$real/dual_ai/share_v1/runpod/data}"
for v in "${variants[@]}"; do
  if [[ -e "$dest/$v$suffix.rds" && "${REPLACE:-0}" != 1 ]]; then echo "exists, not overwritten: $dest/$v$suffix.rds" >&2; exit 1; fi
  if [[ -z "$suffix" && "${REPLACE:-0}" == 1 ]]; then echo "REPLACE needs a suffix" >&2; exit 1; fi
done
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/dual_ai/joint_v4_nearby/nearby" "$tmp/dual_ai/nearby_v2/stage2/runpod/data" "$tmp/dual_ai/share_v1/runpod/data"
ln -s "$real/dual_ai/joint_v4_nearby/nearby/records.csv" "$tmp/dual_ai/joint_v4_nearby/nearby/records.csv"
export HUT_OUT="$tmp" HUT_DATA="$data"
Rscript "$hut/nearby_v2/stage2/export_data.R"
Rscript "$hut/share_v1/export_data.R" > /dev/null
Rscript "$hut/share_v1/export_cond.R"
Rscript "$hut/share_v1/add_options.R"
mkdir -p "$dest"
for v in "${variants[@]}"; do
  cp -- "$tmp/dual_ai/share_v1/runpod/data/$v.rds" "$dest/$v$suffix.rds"
  echo "wrote $dest/$v$suffix.rds"
done
