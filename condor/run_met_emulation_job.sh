#!/bin/bash
# Condor job wrapper for metEmulation.cc.
# Arguments (passed by submit_met_emulation.py via Condor):
#   $1   signal              (true or false)
#   $2   puSuppression       (true or false)
#   $3   signalString        (e.g. ZvvHbb, or BACKGROUND)
#   $4   jetEtThreshold      (e.g. 20.0)
#   $5   doJetTowerOR        (true or false)
#   $6   towerEtThreshold    (e.g. 1.0)
#   $7   useEtaSKObjects     (true or false)
#   $8   inputFilePath(s)    (single path, OR `;`-separated list to hadd on worker)
#   $9   fileIndex           (integer index appended to output name; for batched
#                             jobs this is the FIRST fidx in the chunk)
#   ${10} towerScaleFactor   (scalar weight on tower MET in totalMET sum, e.g. 1.0)
#   ${11} jetScaleFactor     (scalar weight on jet MET in totalMET sum, e.g. 0.4)
#   ${12} pileup             (200 or 140; tags the output name r16130 / r16129. Default 200.)
#   ${13} useGEPJwoJ         (true or false; writes the GEP JwoJ MET branches. Default false.)
#   ${14} jwojHardEtThreshold(block E_T [GeV] above which a tower block joins the JwoJ hard term.
#                             Default 10.0. Ignored unless ${13} is true. The JwoJ hard/soft
#                             coefficients are ${11}/${10} — jetScaleFactor and
#                             towerScaleFactor — not separate arguments.)
#   ${15} jwojBlockSize      (side of the JwoJ tower block, in towers: 1 or 2. Default 1.
#                             Only sizes that tile the 64x98 tower grid exactly are accepted.)
#   ${16} calibratedWTAConeJets (true or false; false = the uncalibrated WTACone jet trees, written to
#                             metEmulation.cc metOutputDir(false) — submit_met_emulation.py --uncalib.
#                             Default true.)
#
# Ordering: when $8 is a `;`-separated list, the wrapper hadds the inputs in
# the EXACT order given. The submit script provides them in sorted-fidx order,
# so the resulting merged input — and therefore the chunked output — preserves
# global event order across jobs.

SIGNAL="$1"
PUSUP="$2"
SIGSTR="$3"
JETET="$4"
JTOR="$5"
TOWERET="$6"
ETASK="$7"
INFILE="$8"
FIDX="$9"
TWRSF="${10}"
JETSF="${11}"
PILEUP="${12:-200}"
USEJWOJ="${13:-false}"
JWOJHARDET="${14:-10.0}"
JWOJBLOCK="${15:-1}"
CALIB="${16:-true}"

echo "=== MET Emulation Condor job ==="
echo "  signal=$SIGNAL  signalString=$SIGSTR  puSup=$PUSUP  etaSK=$ETASK  pileup=$PILEUP"
echo "  jetEtThreshold=$JETET  doJetTowerOR=$JTOR  towerEtThreshold=$TOWERET"
echo "  inputFile=$INFILE  fileIndex=$FIDX"
echo "  towerScaleFactor=$TWRSF  jetScaleFactor=$JETSF"
echo "  useGEPJwoJ=$USEJWOJ  jwojHardEtThreshold=$JWOJHARDET  jwojBlockSize=$JWOJBLOCK"
echo "  calibratedWTAConeJets=$CALIB"
echo ""

# --- ATLAS/ROOT environment setup ---
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir=$HOME/localConfig
# Grid proxy, for inputs read over XRootD (mc23)
if [ -f "$HOME/x509proxy" ]; then
    export X509_USER_PROXY=$HOME/x509proxy
fi
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh --quiet
asetup AnalysisBase,25.2.29

set -e

# --- Per-job temp directory on local worker scratch (avoids NFS concurrency) ---
EMUL_DIR=/home/larsonma/GEPHadronicEventReconstruction/algorithm/emulation
JOBDIR=$(mktemp -d /tmp/met_emulation_XXXXXXXX)
trap "rm -rf '$JOBDIR'" EXIT

cp "$EMUL_DIR/metEmulation.cc"                "$JOBDIR/"
cp "$EMUL_DIR/emulationHelperFunctions_MET.h" "$JOBDIR/"
cp "$EMUL_DIR/jetTOBEncoding.h"               "$JOBDIR/"
cp -r "$EMUL_DIR/metConstants"                "$JOBDIR/"

cd "$JOBDIR"

# --- Resolve the actual input to feed metEmulation ---
# Split INFILE on `;` (used since Condor's submit-file ItemData uses `,`).
# Order MUST be preserved end-to-end: we hadd in the order given, so the
# resulting metTree events appear in the same global order as a top-level
# hadd of the original inputs in sorted-fidx order.
IFS=';' read -r -a INPUT_LIST <<< "$INFILE"
NUM_INPUTS=${#INPUT_LIST[@]}
echo "Inputs in this chunk ($NUM_INPUTS):"
for i in "${!INPUT_LIST[@]}"; do
    echo "  [$i] ${INPUT_LIST[$i]}"
done

if [[ $NUM_INPUTS -le 1 ]]; then
    # Single-input case — identical to pre-batching behavior.
    EMU_INPUT="${INPUT_LIST[0]}"
else
    # Multi-input case — hadd locally on worker scratch, preserving order. Named after the first
    # input, since mc23 outputs take their sample name from the input file name.
    EMU_INPUT="$JOBDIR/chunk_$(basename "${INPUT_LIST[0]}")"
    echo "Merging $NUM_INPUTS inputs into $EMU_INPUT (preserving listed order)"
    hadd -f "$EMU_INPUT" "${INPUT_LIST[@]}"
    echo "Merged input ready ($(du -h "$EMU_INPUT" | cut -f1))"
fi

# --- Run emulation ---
echo "Running emulation in: $JOBDIR"
root -l -b -q "metEmulation.cc+(${SIGNAL}, ${PUSUP}, \"${SIGSTR}\", ${JETET}, ${JTOR}, ${TOWERET}, ${ETASK}, \"${EMU_INPUT}\", ${FIDX}, ${TWRSF}, ${JETSF}, ${PILEUP}, ${USEJWOJ}, ${JWOJHARDET}, ${JWOJBLOCK}, ${CALIB})" || {
    rc=$?   # the reason is in the redirected log, which is deleted with the job directory
    echo "[error] metEmulation failed (exit $rc); end of debuglog_MET.log:" >&2
    tail -n 20 debuglog_MET.log >&2 || true
    exit $rc
}

echo "=== Job complete ==="
