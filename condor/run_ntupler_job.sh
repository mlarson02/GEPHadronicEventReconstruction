#!/bin/bash
# Condor job wrapper for HERNTupler.C single-file mode.
# Arguments (passed by the submit script via Condor Arguments):
#   $1  signalBool   (0 or 1)
#   $2  signalString (e.g. "ggF_hh_bbbb_resim", or "" for background)
#   $3  algoVersion  (2 or 3)
#   $4  jzSlice      (0-9; ignored for signal)
#   $5  specialJZ0   (0 or 1; only relevant for JZ0 background)
#   $6  outputDir    (absolute path, created if absent; with a grid $12, the dataset to upload to)
#   $7  gepFile      (GEP ntuple: absolute path or root:// URL; `;`-separated list = one merged output)
#   $8  fileSuffix   (string appended before .root in output name, e.g. _000001)
#   $9  pileup       (200 or 140; selects the reweighting constants. Default 200.)
#   $10 writeCells   (0 or 1; copy the GEP per-cell branches. Default 0.)
#   $11 campaign     (mc21 or mc23; output names and dijet normalization. Default mc21.)
#   $12 rse          (local = write to the $6 directory; otherwise rucio upload to dataset $6 on this RSE. Default local.)

SIGNAL_BOOL="$1"
SIGNAL_STRING="$2"
ALGO_VERSION="$3"
JZ_SLICE="$4"
SPECIAL_JZ0="$5"
OUTPUT_DIR="$6"
GEP_FILE="$7"
FILE_SUFFIX="$8"
PILEUP="${9:-200}"
WRITE_CELLS="${10:-0}"
CAMPAIGN="${11:-mc21}"
RSE="${12:-local}"

echo "=== HERNTupler Condor job ==="
echo "  SIGNAL_BOOL    = $SIGNAL_BOOL"
echo "  SIGNAL_STRING  = $SIGNAL_STRING"
echo "  ALGO_VERSION   = $ALGO_VERSION"
echo "  JZ_SLICE       = $JZ_SLICE"
echo "  SPECIAL_JZ0    = $SPECIAL_JZ0"
echo "  OUTPUT_DIR     = $OUTPUT_DIR"
echo "  GEP_FILE       = $GEP_FILE"
echo "  FILE_SUFFIX    = $FILE_SUFFIX"
echo "  PILEUP         = $PILEUP"
echo "  WRITE_CELLS    = $WRITE_CELLS"
echo "  CAMPAIGN       = $CAMPAIGN"
echo "  RSE            = $RSE"
echo ""

# --- ATLAS environment setup ---
# atlasLocalSetup.sh and asetup intentionally return non-zero at points during
# setup, so set -e must not be active while they run.
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir=$HOME/localConfig
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh --quiet
asetup AnalysisBase,25.2.29

set -e

# --- Grid proxy (pre-created and transferred via Condor) ---
if [ -f "$HOME/x509proxy" ]; then
    export X509_USER_PROXY=$HOME/x509proxy
fi

# --- Create output directory if needed ---
# mc23: write on worker scratch and move the finished ntuple, so a failed job leaves nothing at the destination
DEST="$OUTPUT_DIR"
if [ "$CAMPAIGN" = mc23 ]; then
    OUTPUT_DIR=$(mktemp -d "${_CONDOR_SCRATCH_DIR:-/tmp}/herntupler_XXXXXXXX")
    trap 'rm -rf "$OUTPUT_DIR"' EXIT
fi
mkdir -p "$OUTPUT_DIR"

# Several GEP files: hand them to HERNTupler as a .txt list
if [[ "$GEP_FILE" == *";"* ]]; then
    GEP_LIST=$(mktemp "${_CONDOR_SCRATCH_DIR:-/tmp}/gep_files_XXXXXXXX.txt")
    tr ';' '\n' <<< "$GEP_FILE" > "$GEP_LIST"
    GEP_FILE="$GEP_LIST"
fi

# --- Run the ntupler ---
ANALYSIS_DIR=/home/larsonma/GEPHadronicEventReconstruction/analysis
cd "$ANALYSIS_DIR"

root -b -q "HERNTupler.C(${SIGNAL_BOOL}, \"${SIGNAL_STRING}\", ${ALGO_VERSION}, ${JZ_SLICE}, ${SPECIAL_JZ0}, \"${OUTPUT_DIR}/\", \"\", \"${GEP_FILE}\", \"${FILE_SUFFIX}\", ${PILEUP}, ${WRITE_CELLS}, \"${CAMPAIGN}\")"

# --- Move the finished ntuple to its destination (mc23) ---
if [ "$CAMPAIGN" = mc23 ]; then
    NTUPLE=$(ls "$OUTPUT_DIR"/*.root)   # exactly one; set -e stops here if HERNTupler wrote none
    ls -l "$NTUPLE"
    if [ "$RSE" = local ]; then
        mkdir -p "$DEST"
        cp "$NTUPLE" "$DEST/$(basename "$NTUPLE").part"
        mv "$DEST/$(basename "$NTUPLE").part" "$DEST/$(basename "$NTUPLE")"
    else
        # Grid file name: user.mlarson.HERNTuple.<version>.<ntuple name>, version = last field of the dataset name
        LFN="user.mlarson.HERNTuple.${DEST##*.}.$(basename "$NTUPLE")"
        mv "$NTUPLE" "$OUTPUT_DIR/$LFN"
        set +e
        export RUCIO_ACCOUNT=mlarson
        lsetup "rucio -w"   # wrapper version: works next to the asetup release
        for ATTEMPT in 1 2 3; do
            # Registered only once the upload succeeded, so a retry overwrites leftovers of a failed attempt
            rucio upload --rse "$RSE" --scope user.mlarson --register-after-upload --transfer-timeout 3600 \
                "user.mlarson:$DEST" "$OUTPUT_DIR/$LFN" && break
            if [ "$ATTEMPT" = 3 ]; then echo "[error] rucio upload failed" >&2; exit 1; fi
            sleep 60
        done
    fi
fi

echo "=== Job complete ==="
