#!/bin/bash
# GEP-only workflow: per sample, compare the grid GEP ntuples with the HERNTupler outputs made
# from them, so you can see at a glance which ntupler jobs have landed and which failed.
#
#   GRID  files in fileLists/PU<PU>/<label>.txt, i.e. the replicas on MWT2_UC_LOCALGROUPDISK as
#         listed by make_gep_file_lists.sh (rerun that to refresh; it needs rucio, this does not)
#   NTUP  HERNTupler per-job outputs in ntuples[_PU140]/<sample>_v4/*_NNNNNN.root, one per grid file
#         (submit_all_ntupler.sh). A '+M' means M hadd'd (unindexed) files sit there as well.
#
# A row where GRID and NTUP differ is flagged with '*' -- use --diff to list exactly which
# grid file indices have no HERNTupler output (failed/held jobs) and vice versa.
#
# With --events it then opens the HERNTupler outputs and reports the event count (entries in
# "eventInfoTree") per sample, with a QCD dijet JZ0-JZ9 subtotal. The hadd'd file is used when
# present, otherwise the per-job files (never both). Set GEP_NTUPLE_VERSION to change v4.
#
# With --grid-events it counts the events stored on the grid instead: entries in the "ntuple" tree of
# every GEP ntuple in the grid list (root:// over XRootD, needs a valid grid proxy). These are the
# files the A-GHOST gFEX ntupler reads, so samples HERNTupler never ran on are covered too.
# --latex FILE also writes the signal rows plus QCD JZ0 as a LaTeX table: process, e/s/r tags, grid events.
#
# Usage: ./check_grid_download_counts.sh [options] [sample ...]
#
#   sample       only report these samples (default: all): the grid label (e.g. Zmumu,
#                StauStauLLP_500_0_10ns), the ntuple directory name (StauStau, SUEPs), a QCD
#                slice as JZ3, or "signals" for every non-QCD sample.
#   --pu 140|200 report only one pile-up (default: both)
#   --diff       for every flagged row, list the file indices present on one side only
#   --events     also print the per-sample event-count table. Needs PyROOT (lsetup root)
#                and opens every file, so it is off by default.
#   --grid-events  also print the per-sample events in the grid GEP ntuples. Needs PyROOT and
#                a grid proxy (voms-proxy-init -voms atlas); opens every grid file remotely.
#   --latex FILE write the signal + QCD JZ0 rows of the grid-event table to FILE (implies --grid-events;
#                the table needs the booktabs and caption packages)
#   --jobs N     files opened in parallel by --events/--grid-events (default: 8)
#
# Examples:
#   ./check_grid_download_counts.sh                  # full table
#   ./check_grid_download_counts.sh --pu 140         # PU140 only
#   ./check_grid_download_counts.sh --diff Zmumu JZ2 # chase two specific rows
#   ./check_grid_download_counts.sh --events JZ0 JZ1 # events for two slices only
#   ./check_grid_download_counts.sh --pu 200 --jobs 16 --latex signal_events_PU200.tex signals JZ0
#
# DAOD-era version (local rucio downloads, NTuple vs DAOD counts):
#   cachedScripts/check_grid_download_counts_DAOD_20261126.sh

set -e

# Parent of ntuples/ and ntuples_PU140/. Override to point at a copy.
DATA_BASE="${GEP_DATA_BASE:-/data/larsonma/GEPHadronicEventReconstruction}"
# HERNTupler output version: ntuples/<sample>_v<N>.
NTUPLE_VERSION="${GEP_NTUPLE_VERSION:-4}"
# Grid file lists written by make_gep_file_lists.sh.
LIST_DIR="${GEP_LIST_DIR:-$(cd "$(dirname "$0")" && pwd)/fileLists}"

SHOW_PU200=1
SHOW_PU140=1
SHOW_DIFF=0
COUNT_EVENTS=0
COUNT_GRID_EVENTS=0
LATEX_FILE=""
EVENT_JOBS=8
SELECT=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --pu)      case "$2" in
                       140) SHOW_PU200=0 ;;
                       200) SHOW_PU140=0 ;;
                       *)   echo "ERROR: unsupported --pu $2 (expected 140 or 200)" >&2; exit 2 ;;
                   esac
                   shift 2 ;;
        --diff)    SHOW_DIFF=1; shift ;;
        --events)  COUNT_EVENTS=1; shift ;;
        --grid-events) COUNT_GRID_EVENTS=1; shift ;;
        --latex)   [ -n "${2:-}" ] || { echo "ERROR: --latex needs a file name" >&2; exit 2; }
                   LATEX_FILE="$2"; COUNT_GRID_EVENTS=1; shift 2 ;;
        --jobs)    EVENT_JOBS="$2"; shift 2 ;;
        -h|--help) sed -n '2,45p' "$0"; exit 0 ;;
        -*)        echo "Unknown option: $1" >&2; exit 2 ;;
        *)         SELECT+=( "$1" ); shift ;;
    esac
done

# label:ntupleDir, in make_gep_file_lists.sh order. ntupleDir is the submit_all_ntupler.sh
# --output-dir name without _v<N>; samples it does not submit default to their label.
SAMPLES=(
    ggF_HHbbbb:ggF_HHbbbb
    VBF_HHbbbb:VBF_HHbbbb
    ZvvHbb:ZvvHbb
    ggH_yy:ggH_yy
    HH_bbyy:HH_bbyy
    HH_bbtt:HH_bbtt
    VBF_H_ZZ4nu:VBF_H_ZZ4nu
    SUEP_ggH_fullhad_125_3p00_3p00:SUEPs
    ttbar_allhad:ttbar_allhad
    ttbar_semilep:ttbar_semilep
    ttbar_dilep:ttbar_dilep
    Zprime_ttbar_allhad_flatpT:Zprime_ttbar_allhad_flatpT
    Zmumu:Zmumu
    Zee:Zee
    displaced_dark_photon:displaced_dark_photon
    emerging_jets:emerging_jets
    StauStauLLP_500_0_10ns:StauStau
    GG_rpv_UDB_200_squarks:GG_rpv_UDB_200_squarks
)
for JZ in $(seq 0 9); do SAMPLES+=( "QCD_Dijet_JZ${JZ}:QCD_Dijet_JZ${JZ}" ); done

nt_dir() {   # nt_dir <pu> <ntupleDir>
    if [ "$1" = 140 ]; then echo "${DATA_BASE}/ntuples_PU140/$2_v${NTUPLE_VERSION}"
    else                    echo "${DATA_BASE}/ntuples/$2_v${NTUPLE_VERSION}"; fi
}

# Lines in the grid list, or -1 if there is no list for this sample/pile-up.
count_grid() {
    local list="${LIST_DIR}/PU$1/$2.txt"
    [ -s "${list}" ] || { echo "-1"; return; }
    grep -cv '^\s*\(#\|$\)' "${list}" || true
}

# "<per-job outputs> <hadd'd files>", or "-1 0" if the output directory does not exist.
count_ntup() {
    local dir="$1"
    [ -d "${dir}" ] || { echo "-1 0"; return; }
    local all idx
    all=$(find "${dir}" -maxdepth 1 -type f -name '*.root' 2>/dev/null | wc -l)
    idx=$(find "${dir}" -maxdepth 1 -type f -regextype posix-extended -regex '.*_[0-9]{6}\.root' 2>/dev/null | wc -l)
    echo "${idx} $((all - idx))"
}

# Six-digit file index: grid names carry ._NNNNNN. after EXT0, HERNTupler outputs end in _NNNNNN.root
idx_grid() { grep -v '^\s*\(#\|$\)' "${LIST_DIR}/PU$1/$2.txt" 2>/dev/null | sed 's#.*/##' | grep -oE '_[0-9]{6}\.' | tr -d '_.' | sort -u; }
idx_ntup() { find "$1" -maxdepth 1 -type f -name '*.root' -printf '%f\n' 2>/dev/null | sed -nE 's/.*_([0-9]{6})\.root$/\1/p' | sort -u; }

fmt_ntup() {
    local n="$1" m="$2"
    if [ "${n}" -lt 0 ]; then printf -- "--"; return; fi
    if [ "${m}" -gt 0 ]; then printf "%d+%d" "${n}" "${m}"; else printf "%d" "${n}"; fi
}
fmt_grid() { if [ "$1" -lt 0 ]; then printf -- "--"; else printf "%d" "$1"; fi; }

# A row is selected if no filter was given, or if a filter term matches its label, its ntuple
# directory name, or (for QCD) its JZ leaf.
selected() {
    local label="$1" dir="$2" term
    [ ${#SELECT[@]} -eq 0 ] && return 0
    for term in "${SELECT[@]}"; do
        [[ "${label}" == "${term}" || "${dir}" == "${term}" || "${label}" == "QCD_Dijet_${term}" ]] && return 0
        [[ "${term}" == signals && "${label}" != QCD_Dijet_* ]] && return 0
    done
    return 1
}

ROWS=()
for S in "${SAMPLES[@]}"; do
    selected "${S%%:*}" "${S#*:}" && ROWS+=( "${S}" )
done
if [ ${#ROWS[@]} -eq 0 ]; then
    echo "No sample matched: ${SELECT[*]}" >&2
    exit 1
fi

WIDTH=34
HEADER=$(printf "%-${WIDTH}s" "SAMPLE")
[ "${SHOW_PU200}" -eq 1 ] && HEADER+=$(printf " %11s %11s" "PU200 GRID" "PU200 NTUP")
[ "${SHOW_PU140}" -eq 1 ] && HEADER+=$(printf " %11s %11s" "PU140 GRID" "PU140 NTUP")
echo ""
echo "lists:   ${LIST_DIR}"
echo "ntuples: ${DATA_BASE}/ntuples{,_PU140}/<sample>_v${NTUPLE_VERSION}"
echo ""
echo "${HEADER}"
printf '%*s\n' "${#HEADER}" '' | tr ' ' '-'

TOT_G200=0; TOT_N200=0; TOT_G140=0; TOT_N140=0
MISMATCHES=()

for S in "${ROWS[@]}"; do
    LABEL="${S%%:*}"; DIR="${S#*:}"
    ROW=""; FLAG=""
    for PU in 200 140; do
        if [ "${PU}" = 200 ] && [ "${SHOW_PU200}" -ne 1 ]; then continue; fi
        if [ "${PU}" = 140 ] && [ "${SHOW_PU140}" -ne 1 ]; then continue; fi
        G=$(count_grid "${PU}" "${LABEL}")
        read -r N M < <(count_ntup "$(nt_dir "${PU}" "${DIR}")")
        # Only compare when both sides exist: a sample not yet ntupled is absent, not mismatched
        if [ "${G}" -ge 0 ] && [ "${N}" -ge 0 ] && [ "${G}" -ne "${N}" ]; then
            FLAG="*"; MISMATCHES+=( "${PU} ${S}" )
        fi
        ROW+=$(printf " %11s %11s" "$(fmt_grid "${G}")" "$(fmt_ntup "${N}" "${M}")")
        if [ "${PU}" = 200 ]; then
            if [ "${G}" -gt 0 ]; then TOT_G200=$((TOT_G200 + G)); fi
            if [ "${N}" -gt 0 ]; then TOT_N200=$((TOT_N200 + N)); fi
        else
            if [ "${G}" -gt 0 ]; then TOT_G140=$((TOT_G140 + G)); fi
            if [ "${N}" -gt 0 ]; then TOT_N140=$((TOT_N140 + N)); fi
        fi
    done
    echo "$(printf "%-${WIDTH}s" "${LABEL}${FLAG}")${ROW}"
done

printf '%*s\n' "${#HEADER}" '' | tr ' ' '-'
TOTAL=$(printf "%-${WIDTH}s" "TOTAL")
[ "${SHOW_PU200}" -eq 1 ] && TOTAL+=$(printf " %11s %11s" "${TOT_G200}" "${TOT_N200}")
[ "${SHOW_PU140}" -eq 1 ] && TOTAL+=$(printf " %11s %11s" "${TOT_G140}" "${TOT_N140}")
echo "${TOTAL}"

echo ""
echo "  --    = no grid list (make_gep_file_lists.sh) / no ntuple directory yet"
echo "  N+M   = N per-job HERNTupler outputs, plus M hadd'd files"
echo "  *     = GRID and NTUP counts differ for this sample (--diff to list them)"

if [ "${SHOW_DIFF}" -eq 1 ] && [ ${#MISMATCHES[@]} -gt 0 ]; then
    for ENTRY in "${MISMATCHES[@]}"; do
        PU="${ENTRY%% *}"; S="${ENTRY#* }"
        LABEL="${S%%:*}"; DIR="${S#*:}"
        NTD="$(nt_dir "${PU}" "${DIR}")"
        echo ""
        echo "### PU${PU} ${LABEL}"
        ONLY_G=$(comm -23 <(idx_grid "${PU}" "${LABEL}") <(idx_ntup "${NTD}") | tr '\n' ' ')
        ONLY_N=$(comm -13 <(idx_grid "${PU}" "${LABEL}") <(idx_ntup "${NTD}") | tr '\n' ' ')
        # '|| true': an empty difference would otherwise trip set -e
        [ -n "${ONLY_G}" ] && echo "  no HERNTupler output (grid only): ${ONLY_G}" || true
        [ -n "${ONLY_N}" ] && echo "  not in grid list (ntuple only):   ${ONLY_N}" || true
    done
fi

# ---------------------------------------------------------------------------
# Event counts (--events, --grid-events)
# ---------------------------------------------------------------------------
if [ "${COUNT_EVENTS}" -eq 0 ] && [ "${COUNT_GRID_EVENTS}" -eq 0 ]; then
    exit 0
fi

PU_CSV=""
if [ "${SHOW_PU200}" -eq 1 ]; then PU_CSV="200"; fi
if [ "${SHOW_PU140}" -eq 1 ]; then PU_CSV="${PU_CSV:+${PU_CSV},}140"; fi

# ntup = HERNTupler outputs, grid = GEP ntuples in the grid lists
SOURCES=""
if [ "${COUNT_EVENTS}" -eq 1 ]; then SOURCES="ntup"; fi
if [ "${COUNT_GRID_EVENTS}" -eq 1 ]; then SOURCES="${SOURCES:+${SOURCES},}grid"; fi

# Grid reads fail file by file without a proxy, so warn once up front
if [ "${COUNT_GRID_EVENTS}" -eq 1 ]; then
    PROXY="${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}"
    if [ ! -s "${PROXY}" ] || ! openssl x509 -checkend 0 -noout -in "${PROXY}" >/dev/null 2>&1; then
        echo "" >&2
        echo "WARNING: no valid grid proxy at ${PROXY}; grid files will not open (voms-proxy-init -voms atlas)" >&2
    fi
fi

# PyROOT comes from the ATLAS release, so probe for an interpreter that can import ROOT
PYBIN=""
for CAND in python python3; do
    command -v "${CAND}" >/dev/null 2>&1 || continue
    if "${CAND}" -c "import ROOT" >/dev/null 2>&1; then PYBIN="${CAND}"; break; fi
done
if [ -z "${PYBIN}" ]; then
    echo ""
    echo "Event counts skipped: PyROOT is not importable. Set up ROOT first, e.g." >&2
    echo "  source \${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh && lsetup root" >&2
    exit 0
fi

"${PYBIN}" - "${DATA_BASE}" "${PU_CSV}" "${EVENT_JOBS}" "${NTUPLE_VERSION}" "${SOURCES}" "${LIST_DIR}" "${LATEX_FILE}" "${ROWS[@]}" <<'PYEOF'
"""Per-sample event counts, read from the HERNTupler outputs (ntup) and/or the grid GEP ntuples (grid)."""
import os
import re
import sys
import glob
from multiprocessing import Pool

import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

BASE, PU_CSV, NJOBS = sys.argv[1], sys.argv[2], max(1, int(sys.argv[3]))
PUS = [p for p in PU_CSV.split(",") if p]
VERSION = sys.argv[4]
SOURCES = [s for s in sys.argv[5].split(",") if s]   # ntup and/or grid
LIST_DIR, LATEX = sys.argv[6], sys.argv[7]           # LATEX = "" -> no LaTeX table
ROWS = [r.split(":", 1) for r in sys.argv[8:]]   # [label, ntupleDir]
LABELS = [r[0] for r in ROWS]

NT_DIR = {"200": "ntuples", "140": "ntuples_PU140"}
TREE = {"ntup": "eventInfoTree",   # filled once per processed event by HERNTupler
        "grid": "ntuple"}          # GepOutputReader tree, one entry per AOD event
TITLE = {"ntup": "HERNTupler outputs", "grid": "Grid GEP ntuples"}
COLUMN = {"ntup": "PU%s Events", "grid": "PU%s Grid Events"}
PER_JOB = re.compile(r"_\d{6}\.root$")

# label -> (group, LaTeX process, e-tag). e-tags from pathena_submit.sh, parameters from the job options.
PROCESS = {
    "ggF_HHbbbb": ("higgs", r"ggF $HH \to b\bar{b}b\bar{b}$", "e8564"),
    "VBF_HHbbbb": ("higgs", r"VBF $HH \to b\bar{b}b\bar{b}$", "e8557"),
    "ZvvHbb": ("higgs", r"$ZH \to \nu\bar{\nu}b\bar{b}$", "e8557"),
    "ggH_yy": ("higgs", r"ggF $H \to \gamma\gamma$", "e8557"),
    "HH_bbyy": ("higgs", r"ggF $HH \to b\bar{b}\gamma\gamma$", "e8564"),
    "HH_bbtt": ("higgs", r"ggF $HH \to b\bar{b}\tau^{+}\tau^{-}$", "e8564"),
    "VBF_H_ZZ4nu": ("higgs", r"VBF $H \to ZZ \to 4\nu$", "e8557"),
    "ttbar_allhad": ("top", r"$t\bar{t}$ (all-hadronic)", "e8557"),
    "ttbar_semilep": ("top", r"$t\bar{t}$ (single-lepton)", "e8514"),
    "ttbar_dilep": ("top", r"$t\bar{t}$ (dilepton)", "e8557"),
    "Zprime_ttbar_allhad_flatpT": ("top", r"$Z' \to t\bar{t}$ (all-hadronic, flat $p_{\mathrm{T}}$)", "e8557"),
    "Zmumu": ("z", r"$Z \to \mu^{+}\mu^{-}$", "e8557"),
    "Zee": ("z", r"$Z \to e^{+}e^{-}$", "e8557"),
    "SUEP_ggH_fullhad_125_3p00_3p00": ("bsm", r"ggF $H \to$ SUEP, fully hadronic ($m_{\phi} = T_{D} = 3$~GeV)", "e8582"),
    "displaced_dark_photon": ("bsm", r"ggF $H \to Z_{d}Z_{d} \to 4e$ ($m_{H} = 110$~GeV, $m_{Z_{d}} = 30$~GeV, $\tau_{Z_{d}} = 10$~ns)", "e8557"),
    "emerging_jets": ("bsm", r"$Z' \to q_{d}\bar{q}_{d}$, emerging jets ($m_{Z'} = 1.5$~TeV, $m_{\pi_{d}} = 10$~GeV, $c\tau_{\pi_{d}} = 50$~mm)", "e8532"),
    "StauStauLLP_500_0_10ns": ("bsm", r"$\tilde{\tau}\tilde{\tau}$, $\tilde{\tau} \to \tau\tilde{G}$ ($m_{\tilde{\tau}} = 500$~GeV, $\tau_{\tilde{\tau}} = 10$~ns)", "e8557"),
    "GG_rpv_UDB_200_squarks": ("bsm", r"$\tilde{g}\tilde{g}$, RPV $\tilde{g} \to udb$ ($m_{\tilde{g}} = 200$~GeV)", "e8557"),
    "QCD_Dijet_JZ0": ("qcd", r"QCD dijet JZ0", "e8557"),   # QCD slices without an entry stay out of the table
}
GROUPS = ["higgs", "top", "z", "bsm", "qcd"]   # LaTeX row order, \midrule between groups
STAG = "s4422"                                # simulation tag of every input AOD (pathena_submit.sh)
RTAG = {"200": "r16130", "140": "r16129"}     # reconstruction tag per pile-up


def count(job):
    """Entries in one file, or -1 if it could not be read (reported, never counted as zero)."""
    path, tree = job
    try:
        f = ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            return -1
        t = f.Get(tree)
        n = int(t.GetEntries()) if isinstance(t, ROOT.TTree) else -1
        f.Close()
        return n
    except Exception:
        return -1


def ntup_files(ntdir, pu):
    """hadd'd file(s) if present, else the per-job files: both would double count."""
    files = sorted(glob.glob(os.path.join(BASE, NT_DIR[pu], "%s_v%s" % (ntdir, VERSION), "*.root")))
    merged = [p for p in files if not PER_JOB.search(p)]
    return merged or files


def grid_files(label, pu):
    """root:// replicas in the make_gep_file_lists.sh list, [] if there is none."""
    path = os.path.join(LIST_DIR, "PU%s" % pu, label + ".txt")
    if not os.path.isfile(path):
        return []
    with open(path) as f:
        return [l.strip() for l in f if l.strip() and not l.lstrip().startswith("#")]


work = []   # (source, label, pu, path)
for src in SOURCES:
    for label, ntdir in ROWS:
        for pu in PUS:
            files = ntup_files(ntdir, pu) if src == "ntup" else grid_files(label, pu)
            work.extend((src, label, pu, p) for p in files)

# (source, label, pu) -> [events, files_read, files_bad]
tally = dict(((s, l, u), [0, 0, 0]) for s in SOURCES for l in LABELS for u in PUS)

if work:
    sys.stderr.write("\nCounting events in %d file(s) with %d worker(s)...\n" % (len(work), NJOBS))
    sys.stderr.flush()
    pool = Pool(NJOBS)
    try:
        counts = pool.imap(count, [(w[3], TREE[w[0]]) for w in work], chunksize=4)
        for i, ((src, label, pu, _), n) in enumerate(zip(work, counts), 1):
            rec = tally[(src, label, pu)]
            if n < 0:
                rec[2] += 1
            else:
                rec[0] += n
                rec[1] += 1
            if i % 250 == 0 or i == len(work):
                sys.stderr.write("\r  %d/%d files" % (i, len(work)))
                sys.stderr.flush()
        sys.stderr.write("\n")
    finally:
        pool.close()
        pool.join()

WIDTH = 34


def cell(src, label, pu):
    events, nfiles, nbad = tally[(src, label, pu)]
    if nfiles == 0 and nbad == 0:
        return "--"
    text = "{:,}".format(events)
    if nbad:
        text += " (%db)" % nbad
    return text


def print_table(src):
    header = "%-*s" % (WIDTH, "SAMPLE")
    for pu in PUS:
        header += " %18s" % (COLUMN[src] % pu)
    rule = "-" * len(header)

    print("")
    print("%s ('%s' entries)" % (TITLE[src], TREE[src]))
    print(header)
    print(rule)

    qcd = [l for l in LABELS if l.startswith("QCD_Dijet_JZ")]
    totals = dict((pu, [0, 0]) for pu in PUS)

    for label in LABELS:
        row = "%-*s" % (WIDTH, label)
        for pu in PUS:
            row += " %18s" % cell(src, label, pu)
            totals[pu][0] += tally[(src, label, pu)][0]
            totals[pu][1] += tally[(src, label, pu)][2]
        print(row)
        if qcd and label == qcd[-1]:
            sub = "%-*s" % (WIDTH, "  QCD dijet (JZ0-JZ9)")
            for pu in PUS:
                events = sum(tally[(src, q, pu)][0] for q in qcd)
                nfiles = sum(tally[(src, q, pu)][1] for q in qcd)
                sub += " %18s" % ("{:,}".format(events) if nfiles else "--")
            print(sub)

    print(rule)
    total = "%-*s" % (WIDTH, "TOTAL")
    for pu in PUS:
        total += " %18s" % "{:,}".format(totals[pu][0])
    print(total)

    nbad = sum(totals[pu][1] for pu in PUS)
    if nbad:
        print("")
        print("  (Nb) = N file(s) could not be opened or had no '%s' tree; their events "
              "are NOT in the totals." % TREE[src])
        if src == "grid":
            print("         Every file of a sample bad usually means an expired grid proxy.")


def write_latex(path):
    """Signal rows, plus the QCD slices that have a PROCESS entry, of the grid table as a booktabs LaTeX table."""
    group_of = lambda l: PROCESS[l][0] if l in PROCESS else None
    rows = [l for l in LABELS if not l.startswith("QCD_Dijet_") or l in PROCESS]
    # stable sort: list order is kept inside a group, unknown (signal) labels go just before QCD
    rows.sort(key=lambda l: GROUPS.index(group_of(l)) if group_of(l) else GROUPS.index("qcd") - 0.5)
    sig = [l for l in rows if group_of(l) != "qcd"]
    qcd = [l for l in rows if group_of(l) == "qcd"]

    pu_text = " and ".join("PU %s" % pu for pu in PUS)
    what = "Signal and QCD dijet background samples" if qcd else "Signal samples"
    # one r-tag per pile-up, in event-column order
    rtags = "/".join(RTAG[pu] for pu in PUS)
    rtag_note = "" if len(PUS) == 1 else " The r-tags are listed as %s." % "/".join("PU %s" % pu for pu in PUS)

    out = [
        "%% check_grid_download_counts.sh --latex: entries in the '%s' tree of the grid GEP ntuples" % TREE["grid"],
        "%% listed in %s" % os.path.join(os.path.basename(LIST_DIR.rstrip("/")), "PU<PU>", "<label>.txt"),
        r"% needs \usepackage{booktabs} and \usepackage{caption} (for the unnumbered \caption*)",
        r"\begin{table}[htbp]",
        r"  \centering",
        r"  \caption*{%s (mc21, $\sqrt{s} = 14$~TeV) and the number of events in their GEP ntuples at %s.%s}"
        % (what, pu_text, rtag_note),
        r"  \begin{tabular}{ll%s}" % ("r" * len(PUS)),
        r"    \toprule",
        "    Process & Tags & %s \\\\" % " & ".join("Events (PU %s)" % pu for pu in PUS),
        r"    \midrule",
    ]
    totals = dict((pu, 0) for pu in PUS)   # signal only
    nbad = [0]

    def row(label, count_in_total):
        proc, etag = PROCESS[label][1:] if label in PROCESS else (label.replace("_", r"\_"), None)
        tags = r"%s\_%s\_%s" % (etag, STAG, rtags) if etag else "--"
        cells, bad = [], 0
        for pu in PUS:
            events, nfiles, nb = tally[("grid", label, pu)]
            cells.append("{:,}".format(events) if nfiles else "--")
            if count_in_total:
                totals[pu] += events
            bad += nb
        line = "    %s & %s & %s \\\\" % (proc, tags, " & ".join(cells))
        if bad:
            line += "  %% %d unreadable file(s) not counted" % bad
            nbad[0] += bad
        return line

    group = None
    for label in sig:
        if group is not None and group_of(label) != group:
            out.append(r"    \midrule")
        group = group_of(label)
        out.append(row(label, True))
    if len(sig) > 1:
        out.append(r"    \midrule")
        out.append("    Signal total & & %s \\\\" % " & ".join("{:,}".format(totals[pu]) for pu in PUS))
    if qcd:
        if sig:
            out.append(r"    \midrule")
        out.extend(row(label, False) for label in qcd)
    out += [r"    \bottomrule", r"  \end{tabular}", r"\end{table}"]
    nbad = nbad[0]

    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    print("")
    print("LaTeX table (%d signal + %d QCD sample(s)) written to %s" % (len(sig), len(qcd), path))
    if nbad:
        print("  WARNING: %d grid file(s) could not be read; those rows are undercounts "
              "(marked with a %% comment in the file)." % nbad)


for src in SOURCES:
    print_table(src)

if LATEX:
    write_latex(LATEX)
PYEOF
