#!/usr/bin/env bash
# Owner-local reproduction only. No protected raw download, upload or network
# requests containing selected species. Requires authenticated gh and the
# already held exact extracted source archive. Output outside any git checkout.
set -euo pipefail
umask 077
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
  echo "Owner review is not allowed in CI." >&2
  exit 2
fi
if [[ $# -ne 2 ]]; then
  echo "Usage: bash scripts/island_b_owner_sc_review.sh EXACT_EXTRACTED_ROOT NEW_PRIVATE_PACKET_DIR" >&2
  exit 2
fi
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
root="$1"
destination="$2"
cd "$repo"
export PYTHONPATH="$repo/src:$repo/scripts${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python - "$root" "$destination" <<'PY'
import sys
from pathlib import Path
from island_b_private_origin_review import ensure_private_destination
from run_island_b_native_status_budget import INPUTS
from run_island_b_atomic_sc_recovery import digest, REPO
root=Path(sys.argv[1]).resolve()
ensure_private_destination(Path(sys.argv[2]),REPO)
for p,h in INPUTS.items():
    if not (root/p).is_file() or digest(root/p)!=h:
        raise SystemExit("Exact owner-held input checkpoint missing or different.")
print("Owner-local destination and five frozen source inputs verified.")
PY
root="$(cd "$root" && pwd -P)"
# Normalize destination before any later directory changes; do not create it.
destination="$(python -c 'import sys; from pathlib import Path; print(Path(sys.argv[1]).absolute())' "$destination")"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/prior"
fetch_receipt() {
  local run="$1" name="$2" file="$3" hash="$4"
  gh run download "$run" --repo zuizui0223/island --name "$name" --dir "$tmp/prior"
  python - "$tmp/prior/$file" "$hash" <<'PY'
import sys,hashlib
from pathlib import Path
if hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()!=sys.argv[2]:
    raise SystemExit("Aggregate receipt identity mismatch.")
PY
}
fetch_receipt 47499753936 island-ab-common-carrier-bridge anonymous_ab_common_carrier.json fd6c51384836f3a4aad0705c48767571a7c36d98c5ed3a31a16cbe2681959cc8
fetch_receipt 47571124839 island-b-atomic-sc-recovery anonymous_atomic_sc_recovery.json 045efb250ac8f542c4dd191514a489ab5f7e12615aa7dfa444cdface4a006fe1
fetch_receipt 47574293893 island-b-primary-sc-screen anonymous_primary_sc_screen.json c9a688421dd897feaa831167273e1e9084c85bdec625126f7f243c09cb98d2ca
fetch_receipt 47579656855 island-b-target-sc-acquisition anonymous_target_sc_acquisition.json 3421ce7b80d96af0a3af2bb64b8b12e042910beb208527356c3e14e5e9acfeb8
fetch_receipt 47580109302 island-b-target-sc-source-feasibility anonymous_target_sc_source_feasibility.json 928052df19d6d88b1962b2d62889482a3deadb4e4324cb7fc36490fd6dd21912
curl --fail --location --connect-timeout 15 --max-time 75 --max-filesize 5000000 'https://zenodo.org/api/records/18208949/files/Pollination%20List%20Thru%202025.xlsx/content' -o "$tmp/orchid.xlsx"
curl --fail --location --connect-timeout 15 --max-time 75 --max-filesize 20000000 'https://raw.githubusercontent.com/elenacicada/interesting_flowers/3d57315fe77097fe582025b884917550139801e8/Input_Data_MS.xlsx' -o "$tmp/meyer.xlsx"
python scripts/run_island_b_target_sc_original_pointers.py --test-only
python scripts/run_island_b_target_sc_original_pointers.py \
  --root "$root" \
  --geo results/geography_20260924/corrected_geography_covariates.csv \
  --prior-bridge "$tmp/prior/anonymous_ab_common_carrier.json" \
  --prior-atomic "$tmp/prior/anonymous_atomic_sc_recovery.json" \
  --prior-primary "$tmp/prior/anonymous_primary_sc_screen.json" \
  --prior-target "$tmp/prior/anonymous_target_sc_acquisition.json" \
  --prior-source "$tmp/prior/anonymous_target_sc_source_feasibility.json" \
  --orchid "$tmp/orchid.xlsx" --ferrer "$tmp/ferrer.xlsx" --meyer "$tmp/meyer.xlsx" \
  --output "$tmp/anonymous.json" --private-dir "$destination"
test -s "$destination/MANIFEST.json"
echo "Owner-local unadjudicated packet created; do not publish or upload it."
