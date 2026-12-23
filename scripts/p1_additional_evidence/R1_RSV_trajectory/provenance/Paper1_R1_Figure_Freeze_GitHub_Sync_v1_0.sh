#!/usr/bin/env bash
# Freeze the visually inspected R1 PDF and companion exports, then sync only
# R1 code, aggregate evidence and provenance to the existing public repository.
set -euo pipefail
trap 'printf "\nR1_SYNC_STOPPED_AT_LINE=%s; inspect the error before retrying.\n" "$LINENO" >&2' ERR
if [[ $# != 3 || "$1" != "--root" || "$3" != "--approve" ]]; then
    echo "Usage: bash $0 --root /path/to/Influenza_RSV_Project --approve" >&2
    exit 2
fi
ROOT=$(realpath "$2")
BASE="$ROOT/results/p1_additional_evidence"
Q="$BASE/R1_RSV_recovery_qualification/R1_20261223T000748_065493Z"
R="$BASE/R1_RSV_final_QA/R1_20261223T002706_313212Z/R1_frozen_release"
RUN="$R/evidence/original_run"
FIGBASE="$BASE/figures/P1_R1_RSV_trajectory"
SRC="$FIGBASE/RUN_20261223T003030_269993Z"
FREEZE="$FIGBASE/P1_R1_FINAL_FREEZE_v1.0"
PDF="P1_R1_RSV_Trajectory_v1.0.pdf"
PDF_SHA="a3a05068d346205702ccbb73c153a00ef576cfae2216ed52124da6ee01e7be43"
REPO="$ROOT/results/public_repository_staging/Influenza_RSV_multilayer_analysis"
DL="/mnt/c/Users/tachowdh/Downloads"
REL="scripts/p1_additional_evidence/R1_RSV_trajectory"
DEST="$REPO/$REL"
PARENT="$REPO/scripts/p1_additional_evidence"

echo "=== VERIFY R1 RELEASE AND VISUALLY REVIEWED PDF ==="
(cd "$Q" && sha256sum --quiet -c QUALIFICATION_SHA256.txt)
(cd "$R" && sha256sum --quiet -c RELEASE_SHA256.txt)
(cd "$RUN" && sha256sum --quiet -c RUN_SHA256.txt)
(cd "$SRC" && sha256sum --quiet -c FIGURE_SHA256.txt && printf '%s  %s\n' "$PDF_SHA" "$PDF" | sha256sum -c -)
echo "ANALYSIS_AND_FIGURE_INPUT_CHECKSUMS=PASS"

echo "=== FREEZE FIGURE (NO REGENERATION) ==="
if [[ ! -e "$FREEZE" ]]; then
    FTMP=$(mktemp -d "$FIGBASE/.freeze.XXXXXXXX")
    trap '[[ -n "${FTMP:-}" && -d "$FTMP" ]] && rm -rf -- "$FTMP" || true' EXIT
    cp -a -- "$SRC/." "$FTMP/"
    printf 'VISUAL_QA=PASS\nFIGURE_STATUS=FROZEN\nVISUALLY_REVIEWED_PDF_SHA256=%s\n' "$PDF_SHA" > "$FTMP/VISUAL_QA_APPROVAL.txt"
    (
        cd "$FTMP"
        find . -type f ! -name FINAL_FREEZE_SHA256.txt -print0 | sort -z | xargs -0 sha256sum > FINAL_FREEZE_SHA256.txt
        sha256sum --quiet -c FINAL_FREEZE_SHA256.txt
    )
    mv -T -n -- "$FTMP" "$FREEZE"
    [[ ! -e "$FTMP" ]]
    FTMP=""
fi
(cd "$FREEZE" && sha256sum --quiet -c FINAL_FREEZE_SHA256.txt && printf '%s  %s\n' "$PDF_SHA" "$PDF" | sha256sum -c -)
[[ "$(grep -c '^VISUAL_QA=PASS$' "$FREEZE/VISUAL_QA_APPROVAL.txt")" -eq 1 ]]
[[ "$(sha256sum "$SRC/FIGURE_SHA256.txt" | awk '{print $1}')" == "$(sha256sum "$FREEZE/FIGURE_SHA256.txt" | awk '{print $1}')" ]]
echo "R1_FIGURE_FINAL_FREEZE=PASS"
echo "FROZEN_FIGURE=$FREEZE"

echo "=== VERIFY GITHUB DESTINATION AND FAST-FORWARD ONLY ==="
cd "$REPO"
[[ "$(git rev-parse --show-toplevel)" == "$REPO" ]]
[[ "$(git branch --show-current)" == "main" ]]
REMOTE=$(git remote get-url origin)
python - "$REMOTE" <<'PY'
from urllib.parse import urlsplit
import sys
url=sys.argv[1]
if url.startswith("git@github.com:"):
    host,path="github.com",url.split(":",1)[1]
else:
    p=urlsplit(url);host,path=p.hostname,p.path.lstrip("/")
if host!="github.com" or path.removesuffix(".git").rstrip("/").lower()!="shuvotanvir1988/influenza_rsv_multilayer_analysis":
    raise SystemExit("HOLD: incorrect GitHub origin")
print("GITHUB_DESTINATION=github.com/shuvotanvir1988/Influenza_RSV_multilayer_analysis")
PY
git diff --quiet
git diff --cached --quiet
git fetch origin main
if [[ "$(git rev-parse HEAD)" != "$(git rev-parse FETCH_HEAD)" ]]; then
    git merge-base --is-ancestor HEAD FETCH_HEAD || { echo "HOLD: local commits or divergent history; do not force push"; exit 2; }
    git merge --ff-only FETCH_HEAD
fi
[[ "$(git rev-parse HEAD)" == "$(git rev-parse FETCH_HEAD)" ]]
git diff --quiet
git diff --cached --quiet
[[ -d "$PARENT" && ! -e "$DEST" ]]
(cd "$PARENT" && sha256sum --quiet -c SHA256SUMS.txt)
echo "PRE_EXISTING_P1AB_CHECKSUMS=PASS"

echo "=== BUILD SCOPED R1 REPRODUCIBILITY SUBTREE ==="
TMP=$(mktemp -d "$REPO/.r1_sync.XXXXXXXX")
trap '[[ -n "${TMP:-}" && -d "$TMP" ]] && rm -rf -- "$TMP" || true' EXIT
mkdir -p "$TMP"/{analysis,figures,historical,evidence,provenance}
cp -- "$Q/Paper1_R1_RSV_Recovery_Qualification_v1_0.py" "$TMP/analysis/"
cp -- "$RUN/protocol_frozen/Paper1_R1_RSV_Paired_Trajectory_v1_3.py" "$TMP/analysis/"
cp -- "$R/provenance/Paper1_R1_G4_Final_Release_v1_0.py" "$TMP/analysis/"
cp -- "$FREEZE/Paper1_R1_RSV_Trajectory_Figure_v1_0.py" "$TMP/figures/"
# Retain superseded metadata parsers as historical records, never canonical producers.
for f in Paper1_R1_RSV_Paired_Trajectory_v1_0.py Paper1_R1_RSV_Paired_Trajectory_v1_1.py Paper1_R1_RSV_Paired_Trajectory_v1_2.py; do
    cp -- "$DL/$f" "$TMP/historical/"
done
(
    cd "$TMP/historical"
    printf '%s  %s\n' \
      7deed60f631353225b292532622f654b9242449114888e084d934719660d1c7d Paper1_R1_RSV_Paired_Trajectory_v1_0.py \
      7127c73273560bde566c46930b67df633d1b9ebea38dcb0eec7e44bd7c487b39 Paper1_R1_RSV_Paired_Trajectory_v1_1.py \
      817f8c48dc71c08274068a8c365a5bc67be8f2501422f9a9839164a85153f15d Paper1_R1_RSV_Paired_Trajectory_v1_2.py | sha256sum -c -
)
for f in R1_primary_secondary_paired_models.tsv R1_complete_triple_sensitivity.tsv R1_visit_descriptives.tsv R1_attrition_descriptive_audit.tsv; do
    cp -- "$RUN/$f" "$TMP/evidence/"
done
for f in independent_paired_model_verification.tsv baseline_arm_field_reconciliation.tsv PROVENANCE_CLARIFICATION.txt; do
    cp -- "$R/evidence/$f" "$TMP/evidence/"
done
cp -- "$R/EVIDENCE_SCOPE_AND_LIMITATIONS.json" "$FREEZE/Figure_P1_R1_legend.txt" "$TMP/evidence/"
cp -- "$RUN/protocol_frozen/R1_STATISTICAL_PROTOCOL_v1.3.txt" "$TMP/provenance/"
cp -- "$Q/QUALIFICATION_SHA256.txt" "$TMP/provenance/R1_QUALIFICATION_SOURCE_SHA256.txt"
cp -- "$RUN/RUN_SHA256.txt" "$TMP/provenance/R1_ORIGINAL_RUN_SHA256.txt"
cp -- "$R/RELEASE_SHA256.txt" "$TMP/provenance/R1_ORIGINAL_RELEASE_SHA256.txt"
cp -- "$FREEZE/FINAL_FREEZE_SHA256.txt" "$TMP/provenance/R1_FIGURE_FINAL_FREEZE_SHA256.txt"
cp -- "$FREEZE/FIGURE_INPUT_PROVENANCE.tsv" "$FREEZE/VISUAL_QA_APPROVAL.txt" "$TMP/provenance/"
# Save this exact scoped release driver as an extra reproducibility script.
cp -- "$0" "$TMP/provenance/Paper1_R1_Figure_Freeze_GitHub_Sync_v1_0.sh"

cat > "$TMP/README.md" <<'EOF'
# R1 — RSV longitudinal shared-core score
GSE188427 / GPL25336. Qualified, within-cohort paired trajectory analysis.
This is not independent external replication or clinical recovery inference.

Canonical producers, in execution order:
1. analysis/Paper1_R1_RSV_Recovery_Qualification_v1_0.py
2. analysis/Paper1_R1_RSV_Paired_Trajectory_v1_3.py
3. analysis/Paper1_R1_G4_Final_Release_v1_0.py
4. figures/Paper1_R1_RSV_Trajectory_Figure_v1_0.py

Two unmatched follow-ups were excluded using metadata before inspecting expression;
147 acute reference specimens, paired denominators 85/68/63, 51 healthy descriptive
controls, 124/130 measured genes. The two secondary contrasts are Holm-adjusted.
Historical parsers are archived for transparency; do not execute them as final methods.
The arm metadata clarification corrects a text-only distinction between patient ID
prefix counts (113/34) and clinical arm counts (110/37); no arm contrast was tested.
Possible cross-study participant overlap remains unresolved.

The reproducibility bundle contains scripts, aggregate model and descriptive tables,
the legend, scope statement and original release checksums. Raw expression matrices,
individual patient scores, individual trajectories, and figure exports are not included.
Original manifests point to complete local releases; they are retained as provenance
and do not describe the contents of this source-code subset. See SHA256SUMS.txt for
this subset. The original P1-A/B reproducibility subtree is unmodified.
EOF
python - "$TMP" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])
for f in p.rglob("*.py"):
    compile(f.read_bytes(),str(f),"exec")
assert len(list((p/"analysis").glob("*.py")))==3
assert len(list((p/"figures").glob("*.py")))==1
assert len(list((p/"historical").glob("*.py")))==3
# Explicitly exclude numerical patient-level files and raw matrices from the release.
assert not any("patient_visit_scores" in f.name or "patient_wide_scores" in f.name or f.suffix in {".gz",".png",".pdf",".svg"} for f in p.rglob("*") if f.is_file())
print("CANONICAL_PYTHON=4; HISTORICAL_PYTHON=3; SYNTAX_AND_SCOPE=PASS")
PY
bash -n "$TMP/provenance/Paper1_R1_Figure_Freeze_GitHub_Sync_v1_0.sh"
(
    cd "$TMP"
    find . -type f ! -name SHA256SUMS.txt -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS.txt
    sha256sum --quiet -c SHA256SUMS.txt
)
[[ ! -e "$DEST" ]]
mv -T -n -- "$TMP" "$DEST"
[[ ! -e "$TMP" ]]
TMP=""
(cd "$DEST" && sha256sum --quiet -c SHA256SUMS.txt)
(cd "$PARENT" && sha256sum --quiet -c SHA256SUMS.txt)

echo "=== COMMIT ONLY R1 SUBTREE ==="
git diff --cached --quiet
git add -- "$REL"
python - "$REL" <<'PY'
import subprocess,sys
prefix=sys.argv[1]+"/"
data=subprocess.check_output(["git","diff","--cached","--name-status","-z"]).decode()
parts=data.rstrip("\0").split("\0")
if not data or len(parts)%2 or any(parts[i]!="A" or not parts[i+1].startswith(prefix) for i in range(0,len(parts),2)):
    raise SystemExit("HOLD: unexpected staged changes")
print("SCOPED_STAGING=PASS")
PY
git diff --cached --stat
git commit -m "Add frozen RSV longitudinal R1 evidence and figure reproducibility"
git push origin HEAD:refs/heads/main
LOCAL_SHA=$(git rev-parse HEAD)
REMOTE_SHA=$(git ls-remote origin refs/heads/main | awk '{print $1}')
[[ "$LOCAL_SHA" == "$REMOTE_SHA" ]]
echo "FINAL_COMMIT=$LOCAL_SHA"
echo "R1_GITHUB_SYNCHRONIZATION=PASS"
