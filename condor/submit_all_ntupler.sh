#!/bin/bash
set -e
SCRIPT="$(dirname "$0")/submit_ntupler.py"
ALGO=4
PU=200
CAMPAIGN=mc23
DEST=grid
# Version of the mc23 ntuples: GEP ntuple version + ntupling pass. Grid files cannot be overwritten, so bump it for
# every new production. make_ntuple_file_lists.sh reads this line.
NT_VERSION=v47_1
JZ_ONLY=0
ONLY=()
EXTRA_ARGS=()

usage() {
    cat <<EOF
Usage: $(basename "$0") [--pu 140|200] [--local] [--campaign mc23|mc21] [--algo N] [extra submit_ntupler.py args...]

  --pu 140    Process the PU140 samples: reads the PU140 grid lists, writes PU140 outputs
              and passes --pu 140 to submit_ntupler.py (selects the PU140 reweighting
              constants in HERNTupler).
  --pu 200    Default: nominal PU200 lists and outputs.
  --campaign  mc23 (default, 13.6 TeV) or mc21 (previous 14 TeV samples, always local).
  --local     mc23: write to /data/larsonma/GEPHadronicEventReconstruction/ntuples_mc23[_PU140]/
              instead of uploading to MWT2_UC_LOCALGROUPDISK.

Inputs are the GEP-only grid ntuples (no DAOD), read over XRootD from the lists written
by make_gep_file_lists.sh (fileLists_mc23/ or fileLists/, PU<PU>/<label>.txt).
mc23 outputs hold 10 GEP files each (about 3 GB) in one grid dataset per sample,
user.mlarson.HERNTuple.<sample>_v<algo>.PU<PU>.$NT_VERSION (NT_VERSION in this script).
Run make_ntuple_file_lists.sh once they are done: the emulation and analysis read its lists.
  --algo N    Algorithm version (default: $ALGO).
  --jz-only   Submit only the QCD dijet JZ0-JZ9 slices, skipping the signals
              (e.g. the ntuples the GEP jet calibration LUTs are derived from).
  --only NAME Submit only this sample, named as in the ==> lines (repeatable).

Any other argument is forwarded verbatim to submit_ntupler.py, e.g.
  $(basename "$0") --pu 140 --dry-run
  $(basename "$0") --only ZvvHbb --max-jobs 1      # test one job
  $(basename "$0") --pu 140 --skip-existing        # resubmit whatever has no output yet
EOF
}

while [ $# -gt 0 ]; do
    case "$1" in
        --pu)     PU="$2";   shift 2 ;;
        --algo)   ALGO="$2"; shift 2 ;;
        --campaign) CAMPAIGN="$2"; shift 2 ;;
        --local)  DEST=local; shift ;;
        --jz-only) JZ_ONLY=1; shift ;;
        --only)   ONLY+=("$2"); shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *)        EXTRA_ARGS+=("$1"); shift ;;
    esac
done

# PU140 samples live in parallel *_PU140 directory trees.
case "$PU" in
    200) PU_SUFFIX="" ;;
    140) PU_SUFFIX="_PU140" ;;
    *)   echo "[error] --pu must be 140 or 200 (got: $PU)" >&2; exit 1 ;;
esac

case "$CAMPAIGN" in
    mc23) CAMPAIGN_SUFFIX="_mc23" ;;
    mc21) CAMPAIGN_SUFFIX=""; DEST=local ;;
    *)    echo "[error] --campaign must be mc23 or mc21 (got: $CAMPAIGN)" >&2; exit 1 ;;
esac

OUT_BASE=/data/larsonma/GEPHadronicEventReconstruction/ntuples${CAMPAIGN_SUFFIX}${PU_SUFFIX}
LIST_DIR="$(cd "$(dirname "$0")" && pwd)/fileLists${CAMPAIGN_SUFFIX}/PU${PU}"

# Grid file list of one sample (make_gep_file_lists.sh). Runs inside $(...), so a missing list
# prints nothing (an exit here would only leave the subshell) and submit() skips the sample.
gep_list() {
    local list="$LIST_DIR/$1.txt"
    if [ ! -s "$list" ]; then
        echo "[warn] no file list $list -- run make_gep_file_lists.sh --campaign $CAMPAIGN --pu $PU" >&2; return 0
    fi
    echo "$list"
}

submit() {
    local label="$1"; shift
    if [ "$JZ_ONLY" = 1 ] && [ "$1" = "--signal" ]; then
        echo "==> Skipping: $label  (--jz-only)"
        return 0
    fi
    if [ "${#ONLY[@]}" -gt 0 ] && [[ " ${ONLY[*]} " != *" $label "* ]]; then return 0; fi
    # Empty --gep-list = no grid file list for this sample (see gep_list)
    local a prev="" args=()
    for a in "$@"; do
        if [ "$prev" = "--gep-list" ] && [ -z "$a" ]; then
            echo "==> Skipping: $label  (no PU${PU} file list)"
            return 0
        fi
        # Grid outputs: the output directory name (<sample>_v<algo>) becomes the sample part of the dataset name
        if [ "$DEST" = grid ] && [ "$prev" = "--output-dir" ]; then
            args[-1]="--output-dataset"
            a="user.mlarson.HERNTuple.$(basename "$a").PU${PU}.${NT_VERSION}"
        fi
        args+=("$a")
        prev="$a"
    done
    echo "==> Submitting: $label  (${CAMPAIGN}, PU${PU}, algo v${ALGO}, ${DEST})"
    python3 "$SCRIPT" --campaign "$CAMPAIGN" --pu "$PU" "${args[@]}" "${EXTRA_ARGS[@]}"
}

# --- Signal: ggF HH->bbbb ---
submit ggF_HHbbbb \
    --signal ggF_hh_bbbb --algo $ALGO \
    --gep-list "$(gep_list ggF_HHbbbb)" \
    --output-dir $OUT_BASE/ggF_HHbbbb_v$ALGO

# --- Signal: ZvvHbb ---
submit ZvvHbb \
    --signal ZvvHbb --algo $ALGO \
    --gep-list "$(gep_list ZvvHbb)" \
    --output-dir $OUT_BASE/ZvvHbb_v$ALGO

# --- Signal: VBF HH->bbbb ---
submit VBF_HHbbbb \
    --signal VBF_HHbbbb --algo $ALGO \
    --gep-list "$(gep_list VBF_HHbbbb)" \
    --output-dir $OUT_BASE/VBF_HHbbbb_v$ALGO

# --- Signal: Z' -> ttbar (all-hadronic, flat pT) ---
submit Zprime_ttbar_allhad_flatpT \
    --signal Zprime_ttbar_allhad_flatpT --algo $ALGO \
    --gep-list "$(gep_list Zprime_ttbar_allhad_flatpT)" \
    --output-dir $OUT_BASE/Zprime_ttbar_allhad_flatpT_v$ALGO

# --- Signal: ttbar (all-hadronic) ---
submit ttbar_allhad \
    --signal ttbar_allhad --algo $ALGO \
    --gep-list "$(gep_list ttbar_allhad)" \
    --output-dir $OUT_BASE/ttbar_allhad_v$ALGO

# --- Signal: ttbar (semi-leptonic) ---
submit ttbar_semilep \
    --signal ttbar_semilep --algo $ALGO \
    --gep-list "$(gep_list ttbar_semilep)" \
    --output-dir $OUT_BASE/ttbar_semilep_v$ALGO

# --- Signal: ttbar (di-leptonic) ---
submit ttbar_dilep \
    --signal ttbar_dilep --algo $ALGO \
    --gep-list "$(gep_list ttbar_dilep)" \
    --output-dir $OUT_BASE/ttbar_dilep_v$ALGO

# --- Signal: Z -> mu mu ---
submit Zmumu \
    --signal Zmumu --algo $ALGO \
    --gep-list "$(gep_list Zmumu)" \
    --output-dir $OUT_BASE/Zmumu_v$ALGO

# --- Signal: VBF H -> ZZ -> 4nu ---
submit VBF_H_ZZ4nu \
    --signal VBF_H_ZZ4nu --algo $ALGO \
    --gep-list "$(gep_list VBF_H_ZZ4nu)" \
    --output-dir $OUT_BASE/VBF_H_ZZ4nu_v$ALGO

# --- Signal: Stau-Stau LLP (500 GeV, 10 ns) ---
submit StauStau \
    --signal StauStauLLP_500_0_10ns --algo $ALGO \
    --gep-list "$(gep_list StauStauLLP_500_0_10ns)" \
    --output-dir $OUT_BASE/StauStau_v$ALGO

# --- Signal: ggH -> SUEP (fully hadronic, m_D = T_D = 3 GeV) ---
submit SUEP_ggH_fullhad_125_3p00_3p00 \
    --signal SUEP_ggH_fullhad_125_3p00_3p00 --algo $ALGO \
    --gep-list "$(gep_list SUEP_ggH_fullhad_125_3p00_3p00)" \
    --output-dir $OUT_BASE/SUEPs_v$ALGO

# --- Background: QCD Dijet JZ0-JZ9 ---
for JZ in $(seq 0 9); do
    submit QCD_Dijet_JZ${JZ} \
        --background --jz $JZ --algo $ALGO \
        --gep-list "$(gep_list QCD_Dijet_JZ${JZ})" \
        --output-dir $OUT_BASE/QCD_Dijet_JZ${JZ}_v$ALGO
done
