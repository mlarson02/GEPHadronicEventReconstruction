#!/usr/bin/env python3
"""
Generate and submit MET emulation Condor jobs.

Jobs are parallelized over both algorithm configurations AND individual input
ntuples — one Condor job per (algorithm config, input file).  The INPUT_DIRS
dict maps each sample name to the directory containing its HERNTupler output
files; all *.root files found there become separate jobs.

Usage:
  python3 submit_met_emulation.py [--dry-run] [--max-jobs N] [--label LABEL] [--pu 140] [--uncalib]
                                  [--campaign mc21] [--fidx N ...]

  --dry-run    print the .sub file without submitting
  --max-jobs N limit to first N jobs (useful for testing)
  --label STR  override the auto-generated label
  --pu N       pileup scenario (200 = default, 140 = the ntuples_PU140 mirrors)
  --uncalib    uncalibrated WTACone jets instead of the JES-calibrated ones; outputs go to
               outputNTuplesDev_METv4_UncalibJets (label gets "_uncalib")
  --campaign C mc23 (default): the ntuples listed by make_ntuple_file_lists.sh (label gets "_mc23");
               mc21: the local ntuples directories
  --fidx N ... only these _file<N> pieces, to redo what hadd_emulator_outputs.sh reports as missing
"""

import argparse
import itertools
import os
import subprocess
import sys
from pathlib import Path

WRAPPER = Path(__file__).parent / "run_met_emulation_job.sh"

# ---------------------------------------------------------------------------
# Parameter grid — edit these to match metEmulationConfigLocal.sh
# ---------------------------------------------------------------------------
#SIGNALS        = [True, False]
#SIGNAL_STRINGS = ["ZvvHbb", "ttbar_semilep", "ttbar_dilep", "Zmumu"]   # only used when signal=True
#PU_SUPPRESSION = [True, False]
#JET_ET_THRESHOLDS        = [0.0]
#DO_JET_TOWER_OR          = [False]
#TOWER_ET_THRESHOLDS      = [2.0]
#ETA_SK_OBJECTS           = [True, False]
# (towerScaleFactor, jetScaleFactor) pairs applied in the totalMET sum.
# Default (1.0, 1.0); test pair (0.4, 1.0) to down-weight tower contribution.
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0), (1.0, 0.5), (0.2, 0.5), (0.4, 1.0)]
#SCALE_FACTOR_PAIRS       = [(0.4, 1.0),(0.3, 1.0),(0.2, 1.0),(0.6, 1.0),(0.1, 1.0),(0.7, 1.0)]
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]

# --- 08282026: tower coefficient 0.4 with NO jet or tower E_T threshold, OR and NoOR ----------
# Isolates what the overlap removal and the down-weighted tower coefficient buy on their own,
# with no jet/tower threshold confounding the comparison. The existing J0/T0 grid only covers
# (NoOR, twrSF1) at both pileups and (OR, twrSF1) at PU200, so these two configurations are the
# missing corners of the OR x coefficient square:
#     jetEt0_towerEt0_EtaSK_OR_twrSF0p4_jetSF1
#     jetEt0_towerEt0_EtaSK_NoOR_twrSF0p4_jetSF1
# Zmumu is left out — the MET tables it feeds use the three truth-MET processes only. Add it back
# to SIGNAL_STRINGS if the dimuon-p_T turn-ons are wanted at this configuration too.
#SIGNALS        = [True, False]        # True -> the signal processes below, False -> JZ dijet background
#SIGNAL_STRINGS = ["ZvvHbb"]
#SIGNAL_STRINGS = ["ZvvHbb", "ttbar_allhad", "ttbar_semilep", "ttbar_dilep", "VBF_H_ZZ4nu"]
#SIGNAL_STRINGS = ["ttbar_semilep"]
# EtaSK is selected by ETA_SK_OBJECTS=True; PU_SUPPRESSION must be True alongside it, since the
# output tag is EtaSK either way and running both values would give two jobs writing the same
# filename.
#PU_SUPPRESSION           = [True, False]
#ETA_SK_OBJECTS           = [True, False]     # EtaSK
#JET_ET_THRESHOLDS        = [0.0, 60.0]      # no jet E_T threshold
#TOWER_ET_THRESHOLDS      = [0.0, 2.0]      # no tower E_T threshold
#DO_JET_TOWER_OR          = [True]   # OR and the corresponding NoOR
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]    # twrSF0p4_jetSF1
#SCALE_FACTOR_PAIRS       = [(0.3, 1.0), (1.0, 1.0)]
#SCALE_FACTOR_PAIRS       = [()(1.0, 1.0)] 
# --- GEP JwoJ MET ----------------------------------------------------------------------------
# The one switch that turns this submission into a GEP JwoJ production. When True every job
# additionally writes the GEPJwoJ* branches (see the algorithm block in metEmulation.cc) and its
# output filename gains a _GEPJwoJ_hardEt{X} tag, which is what metAnalysisAndRates.C keys its
# GEP JwoJ path on. When False nothing at all changes: the same jobs, the same output names, the
# same branches as before this option existed.
#
# The JwoJ hard and soft coefficients are NOT set here. In JwoJ mode the existing pair does the
# job — jetScaleFactor is the hard coefficient and towerScaleFactor the soft one — so scan them
# through SCALE_FACTOR_PAIRS above exactly as for the standard algorithm, and the _twrSF/_jetSF
# tags keep carrying them. The hard-term E_T threshold is the only genuinely new parameter, so it
# is the only one with its own grid and its own tag.
USE_GEP_JWOJ                 = False
# Tower E_T [GeV] above which a tower joins the hard term; everything else that survives the
# tower E_T threshold is the soft term. Iterated ONLY when USE_GEP_JWOJ is True, so a standard
# submission's job count is untouched no matter what is listed here.
#GEP_JWOJ_HARD_ET_THRESHOLDS  = [5.0, 7.5, 10.0, 12.5]
GEP_JWOJ_HARD_ET_THRESHOLDS  = [10.0, 12.5, 15.0, 17.5]
#GEP_JWOJ_HARD_ET_THRESHOLDS  = [15.0]
# Side of the square tower block the hard-term threshold is applied to, in towers:
#   1 -> 0.1 x 0.1 (single tower; the algorithm as it was before blocks existed)
#   2 -> 0.2 x 0.2
# Only these two are accepted. 3x3 is NOT supported: 3 divides neither axis of the tower grid
# (phi 64 = 21x3 + 1, eta 98 = 32x3 + 2), so it would leave a one-tower-wide block at the phi
# seam judged against the same threshold as its nine-tower neighbours -- a phi slice pushed
# systematically into the soft term, i.e. a preferred MET direction. Supporting it means first
# choosing how that seam is handled.
#
# Iterated ONLY when USE_GEP_JWOJ is True. A block size of 1 adds no filename tag, since that
# configuration is bit-identical to the pre-block algorithm.
GEP_JWOJ_BLOCK_SIZES         = [2]

# --- Produced 08192026: the single point missing from the Z->mumu OR comparison --------------
# EtaSK / jetEt15 / towerEt2 / NoOR / twrSF0p5 / jetSF1, for the Zmumu signal and the dijet
# background, at the default --pu 200. Both outputs exist and are merged, so this grid is done;
# kept for the record and to re-run from if either output ever has to be rebuilt.
#SIGNALS        = [True, False]        # True -> Zmumu signal, False -> BACKGROUND (JZ dijet)
#SIGNAL_STRINGS = ["Zmumu"]            # only used when signal=True
## EtaSK is selected by ETA_SK_OBJECTS=True; PU_SUPPRESSION must be True alongside it, since
## the output tag is EtaSK either way and running both values would give two jobs writing the
## same filename.
#PU_SUPPRESSION = [True]
#JET_ET_THRESHOLDS        = [15.0]
#DO_JET_TOWER_OR          = [False]    # NoOR
#TOWER_ET_THRESHOLDS      = [2.0]
#ETA_SK_OBJECTS           = [True]     # EtaSK
#SCALE_FACTOR_PAIRS       = [(0.5, 1.0)]

# --- SUEP SumET study: ggH -> SUEP signal only, against background already on disk ------------
# SumET (= SumTowerET + SumJetET) carries no tower/jet coefficient, so twrSF1_jetSF1 is the only
# pair needed. EtaSK/twrSF1 background exists for NoOR at jetEt0 and jetEt60 x every tower E_T
# below, jetEt40/50 x towerEt 0-2, and OR only at towerEt0 x jetEt 40/50/60; the remaining
# combinations come out signal-only (2 jobs each at 8 input files).
#SIGNALS        = [True, False]
#SIGNAL_STRINGS = ["SUEP_ggH_fullhad_125_3p00_3p00"]
#PU_SUPPRESSION           = [True]
#ETA_SK_OBJECTS           = [True]     # EtaSK
#JET_ET_THRESHOLDS        = [0.0, 40.0, 60.0]
#TOWER_ET_THRESHOLDS      = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
#DO_JET_TOWER_OR          = [False]
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]

# --- 12042026: Z' -> ttbar (all-hadronic, flat pT) SumET study, replaces the SUEP block above ---
# Same grid as SUEP. Signal only: the JZ background comes from the SUEP submission (same configs,
# same output names). Set SIGNALS = [True, False] if that background has to be rebuilt.
#SIGNALS        = [True]
#SIGNAL_STRINGS = ["ttbar_allhad"]
#PU_SUPPRESSION           = [False]
#ETA_SK_OBJECTS           = [False]     # EtaSK
#JET_ET_THRESHOLDS        = [0.0, 40.0, 60.0]
#TOWER_ET_THRESHOLDS      = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
#DO_JET_TOWER_OR          = [False]
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]

# --- 12082026: VBF H->ZZ->4nu calibrated jet E_T threshold scan, 5 GeV steps below 60 ------------
# Nominal otherwise (T2 EtaSK NoOR twrSF1 jetSF1). jetEt0/60 exist for both; JZ jetEt40 exists, so
# 40 is a second, signal-only submission: SIGNALS = [True], JET_ET_THRESHOLDS = [40.0]. Done.
#SIGNALS        = [True, False]
#SIGNAL_STRINGS = ["VBF_H_ZZ4nu"]
#PU_SUPPRESSION           = [True]
#ETA_SK_OBJECTS           = [True]     # EtaSK
#JET_ET_THRESHOLDS        = [40.0]
#TOWER_ET_THRESHOLDS      = [2.0]
#DO_JET_TOWER_OR          = [False]
#SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]

# --- 12162026: calibrated vs uncalibrated jets, Day-0 and derived thresholds: UNCALIBRATED arm -----
# Submit with --uncalib. Calibrated arm already on disk (J0 T0 NoSK NoOR, J60 T2 EtaSK NoOR).
# Two passes, the product grid cannot hold both points:
#   pass 1, Day-0:   NoSK  J0  T0 NoOR   python3 submit_met_emulation.py --uncalib --label met_emulation_day0
#   pass 2, derived: EtaSK J15 T2 NoOR   python3 submit_met_emulation.py --uncalib --label met_emulation_derived
SIGNALS        = [True, False]
SIGNAL_STRINGS = ["ZvvHbb", "ttbar_allhad", "ttbar_semilep", "ttbar_dilep", "VBF_H_ZZ4nu"]
PU_SUPPRESSION           = [False]    # pass 1: NoSK
ETA_SK_OBJECTS           = [False]
JET_ET_THRESHOLDS        = [0.0]
TOWER_ET_THRESHOLDS      = [0.0]
#PU_SUPPRESSION           = [True]     # pass 2: EtaSK
#ETA_SK_OBJECTS           = [True]
#JET_ET_THRESHOLDS        = [15.0]
#TOWER_ET_THRESHOLDS      = [2.0]
DO_JET_TOWER_OR          = [False]
SCALE_FACTOR_PAIRS       = [(1.0, 1.0)]

# Explicit CONFIGS list disabled 11262026 (product grid only); also uncomment its branch in enumerate_jobs()
# --- Explicit configuration list ------------------------------------------------------------
# Non-empty -> exactly these points replace the PU_SUPPRESSION x JET_ET x DO_JET_TOWER_OR x
# TOWER_ET x ETA_SK x SCALE_FACTOR product above (the GEP JwoJ grids still apply). Empty -> product.
# Entry: (SK mode, jet E_T threshold, tower E_T threshold, OR, (towerScaleFactor, jetScaleFactor)).
#SK_MODE_FLAGS = {"NoSK": (False, False), "SK": (True, False), "EtaSK": (True, True)}   # (puSuppression, useEtaSKObjects)

# --- 11112026: SUEP SumET study WITH jet-tower OR, signal + JZ background --------------------
# The six configs of the SUEP block in metAnalysisAndRates.C; none existed with OR.
#SIGNALS        = [True, False]
#SIGNAL_STRINGS = ["SUEP_ggH_fullhad_125_3p00_3p00"]
#CONFIGS = [
#    ("EtaSK",  0.0, 0.0, True, (1.0, 1.0)),
#    ("NoSK",   0.0, 0.0, True, (1.0, 1.0)),
#    ("NoSK",   0.0, 2.0, True, (1.0, 1.0)),
#    ("EtaSK",  0.0, 2.0, True, (1.0, 1.0)),
#    ("NoSK",  40.0, 2.0, True, (1.0, 1.0)),
#    ("EtaSK", 40.0, 2.0, True, (1.0, 1.0)),
#]

# Number of input HERNTupler ntuples processed per Condor job.
# Each job hadds its assigned inputs on the worker (preserving the sorted
# order) and runs metEmulation once on the merged input — this amortises
# the asetup/ROOT/ACLiC startup cost across many files.
#
# Ordering note: chunks are taken from the *sorted* input list, so chunk K
# always contains files with fidx [K*FILES_PER_JOB, (K+1)*FILES_PER_JOB).
# The output is named with the chunk's first fidx, so the global hadd of
# the chunk outputs preserves event order matching a global hadd of the
# original inputs in sorted order.
#
# Worker disk: with FILES_PER_JOB=10 and ~250 MB per input ntuple, the
# merged input on /scratch is ~2.5 GB — request_disk must cover that.
FILES_PER_JOB            = 5

# Directories containing HERNTupler output ntuples for each sample.
# All *.root files found there become separate parallel jobs.
# Key must match a signal string from SIGNAL_STRINGS, or "BACKGROUND".
_NTUPLE_BASE = "/data/larsonma/GEPHadronicEventReconstruction/ntuples"
# PU140 ntuples live in a parallel directory tree with identical sample
# subdirectory names (see submit_all_ntupler.sh --pu 140). Selected with --pu 140;
# every INPUT_DIRS path below is remapped onto this base by ntuple_dir().
_NTUPLE_BASE_BY_PU = {
    200: _NTUPLE_BASE,
    140: "/data/larsonma/GEPHadronicEventReconstruction/ntuples_PU140",
    0: "/data/larsonma/GEPHadronicEventReconstruction/ntuples_PU0",
}
# Pileup scenario for this submission; set from --pu in main().
PILEUP = 200
# "mc23" reads the ntuple lists of make_ntuple_file_lists.sh (ntuples on MWT2 or /data), "mc21" the local
# directories above. Set from --campaign in main(), whose default is mc23.
CAMPAIGN = "mc21"
_LIST_BASE_MC23 = Path(__file__).resolve().parent / "ntupleLists_mc23"
# JES-calibrated WTACone jets (*CalibJetsTree) by default; --uncalib sets this False (uncalibrated
# *JetsTree, written to metEmulation.cc metOutputDir(false)). Set from --uncalib in main().
CALIBRATED_WTACONE_JETS = True
INPUT_DIRS = {
    "ZvvHbb":        f"{_NTUPLE_BASE}/ZvvHbb_v4/",
    "ttbar_allhad":  f"{_NTUPLE_BASE}/ttbar_allhad_v4/",
    "ttbar_semilep": f"{_NTUPLE_BASE}/ttbar_semilep_v4/",
    "ttbar_dilep":   f"{_NTUPLE_BASE}/ttbar_dilep_v4/",
    "Zmumu":         f"{_NTUPLE_BASE}/Zmumu_v4/",
    "VBF_H_ZZ4nu":   f"{_NTUPLE_BASE}/VBF_H_ZZ4nu_v4/",
    "StauStauLLP_500_0_10ns": f"{_NTUPLE_BASE}/StauStau_v4/",
    "SUEP_ggH_fullhad_125_3p00_3p00": f"{_NTUPLE_BASE}/SUEPs_v4/",
    "Zprime_ttbar_allhad_flatpT": f"{_NTUPLE_BASE}/Zprime_ttbar_allhad_flatpT_v4/",
    "BACKGROUND": [
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ0_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ1_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ2_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ3_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ4_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ5_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ6_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ7_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ8_v4/",
        f"{_NTUPLE_BASE}/QCD_Dijet_JZ9_v4/",
    ],
}

# ---------------------------------------------------------------------------


def fmt_float(v: float) -> str:
    int_v = int(v)
    return str(int_v) if v == int_v else f"{v:.4g}"


def fmt_scale_factor_tag(v: float) -> str:
    """Filesystem-safe scale-factor tag, mirrors makeOutputMETFileName.
    1.0 -> "1", 0.4 -> "0p4", 1.2 -> "1p2", 0.25 -> "0p25". Uses :g (6 significant
    digits, same as the C++ stream default), not :.1f, which rounded 0.25 to "0p2"
    and collided with 0.2."""
    int_v = int(v)
    if v == int_v:
        return str(int_v)
    return f"{v:g}".replace(".", "p")


def bool_str(b: bool) -> str:
    return "true" if b else "false"


def ntuple_base() -> str:
    """Directory holding the per-sample directories for the selected campaign and pileup."""
    return f"{_LIST_BASE_MC23}/PU{PILEUP}" if CAMPAIGN == "mc23" else _NTUPLE_BASE_BY_PU[PILEUP]


def ntuple_dir(path: str) -> str:
    """Remap an INPUT_DIRS path (written for PU200) onto the selected pileup's
    ntuple base. PU140 mirrors the PU200 tree, so only the base differs."""
    base = ntuple_base()
    return path.replace(_NTUPLE_BASE, base, 1) if path.startswith(_NTUPLE_BASE) else path


def sample_dirs(sample: str) -> list[str]:
    """Directories to search for the given sample, for the selected pileup."""
    entry = INPUT_DIRS.get(sample)
    if not entry:
        return []
    dirs = [entry] if isinstance(entry, str) else entry
    return [ntuple_dir(d) for d in dirs]


def find_input_files(sample: str) -> list[str]:
    """Return sorted list of *.root files for the given sample.
    Accepts a single directory or a list of directories (used for JZ slices)."""
    dirs = sample_dirs(sample)
    if not dirs:
        print(f"[warn] No INPUT_DIRS entry for sample '{sample}', skipping file discovery")
        return []
    files = []
    for d in dirs:
        p = Path(d)
        if CAMPAIGN == "mc23":
            lists = list(p.glob("*_DAOD_NTUPLE_GEP.txt"))
            if len(lists) != 1:   # all or nothing: a missing slice would shift the _file<N> numbers of the others
                print(f"[warn] '{sample}': found {len(lists)} ntuple lists in {d}, need 1 "
                      f"(make_ntuple_file_lists.sh --pu {PILEUP})")
                return []
            files.extend(lists[0].read_text().split())   # list order = output number = _file<N>
            continue
        if not p.is_dir():
            print(f"[warn] Input directory not found for '{sample}': {d}")
            continue
        # Exclude merged ntuples (end in GEP.root rather than GEP_NNNNNN.root)
        files.extend(sorted(str(f) for f in p.glob("*.root") if not f.name.endswith("GEP.root")))
    if not files:
        print(f"[warn] No *.root files found for sample '{sample}'")
    return files


def print_file_index_map(samples: list[str]) -> None:
    """Print the fidx → input file mapping for each sample."""
    for sample in samples:
        dirs = sample_dirs(sample)
        print(f"\n=== Sample: {sample} (PU{PILEUP}) ===")
        if not dirs:
            print("  [no INPUT_DIRS entry]")
            continue
        print(f"  Source directories ({len(dirs)}):")
        for d in dirs:
            exists = "OK" if Path(d).is_dir() else "MISSING"
            print(f"    [{exists}] {d}")
        files = find_input_files(sample)
        if not files:
            print("  -> No files found; jobs will use fidx=0 infile='' (makeInputFileName fallback)")
            continue
        print(f"  fidx  basename                                   full path")
        print(f"  ----  -----------------------------------------  ---------")
        for fidx, fpath in enumerate(files):
            print(f"  {fidx:4d}  {Path(fpath).name:<41}  {fpath}")
        print(f"  -> {len(files)} file(s) total")


def make_submit_file(jobs: list[dict], wrapper: str, label: str,
                     itemdata_path: str) -> tuple[str, str]:
    log_dir = jobs[0]["log_dir"]

    submit_lines = [
        f"# Auto-generated by submit_met_emulation.py for: {label}",
        "",
        f"executable            = {wrapper}",
        "universe              = vanilla",
        "request_cpus          = 1",
        "request_memory        = 2048",
        # Disk in KB. Wrapper hadds FILES_PER_JOB inputs on /scratch before
        # running emulation; size with headroom for ~250 MB/input * 2 (original
        # + merged) plus ~200 MB for ROOT/asetup files.
        f"request_disk          = {max(4096, FILES_PER_JOB * 500_000 + 500_000)}",
        # Default queue (no 4 h wall-clock cap). Re-add `+queue = "short"` once
        # jobs reliably finish well under 4 h, to access the larger short-queue slot pool.
        "getenv                = false",
        # mc23 inputs are read over XRootD: needs the proxy, and a failed read is worth another try
        *(["use_x509userproxy     = true",
           "x509userproxy         = /home/larsonma/x509proxy",
           "max_retries           = 2"] if CAMPAIGN == "mc23" else []),
        "",
        # pileup and calibration are fixed for the whole submission, so they go in the header
        # rather than the per-job ItemData.
        f"arguments = $(SIG) $(PUSUP) $(SIGSTR) $(JETET) $(JTOR) $(TOWERET) $(ETASK) $(INFILE) $(FIDX) $(TWRSF) $(JETSF) {PILEUP} $(JWOJ) $(JWOJHARDET) $(JWOJBLOCK) {bool_str(CALIBRATED_WTACONE_JETS)}",
        "log       = $(LOG)",
        "output    = $(OUT)",
        "error     = $(ERR)",
        "",
        f"queue SIG, PUSUP, SIGSTR, JETET, JTOR, TOWERET, ETASK, INFILE, FIDX, TWRSF, JETSF, JWOJ, JWOJHARDET, JWOJBLOCK, LOG, OUT, ERR from {itemdata_path}",
    ]

    data_lines = []
    for j in jobs:
        data_lines.append(
            f"{j['signal']}, {j['pusup']}, {j['sigstr']}, {j['jetet']}, "
            f"{j['jtor']}, {j['toweret']}, {j['etask']}, "
            f"{j['infile']}, {j['fidx']}, "
            f"{j['twrsf']}, {j['jetsf']}, "
            f"{j['jwoj']}, {j['jwojhardet']}, {j['jwojblock']}, "
            f"{j['log']}, {j['stdout']}, {j['stderr']}"
        )

    return "\n".join(submit_lines), "\n".join(data_lines)


def enumerate_jobs(log_dir: str, label: str) -> list[dict]:
    jobs = []
    # With GEP JwoJ off the grid carries a single placeholder hard-threshold value that never
    # reaches a filename or a tag, so the job count and every output name are exactly what they
    # were before the option existed.
    jwoj_hard_ets = GEP_JWOJ_HARD_ET_THRESHOLDS if USE_GEP_JWOJ else [0.0]
    jwoj_blocks   = GEP_JWOJ_BLOCK_SIZES if USE_GEP_JWOJ else [1]
    # Explicit CONFIGS branch disabled 11262026 (see the CONFIGS block above)
    #if CONFIGS:
    #    grid = [(SK_MODE_FLAGS[sk][0], jetet, jtor, toweret, SK_MODE_FLAGS[sk][1], sfpair, hard, blk)
    #            for sk, jetet, toweret, jtor, sfpair in CONFIGS
    #            for hard in jwoj_hard_ets for blk in jwoj_blocks]
    #else:
    grid = itertools.product(
        PU_SUPPRESSION, JET_ET_THRESHOLDS, DO_JET_TOWER_OR,
        TOWER_ET_THRESHOLDS, ETA_SK_OBJECTS, SCALE_FACTOR_PAIRS, jwoj_hard_ets, jwoj_blocks)
    for pusup, jetet, jtor, toweret, etask, sfpair, jwojhardet, jwojblock in grid:
        twrsf, jetsf = sfpair
        for signal in SIGNALS:
            sig_list = SIGNAL_STRINGS if signal else ["BACKGROUND"]
            for sigstr in sig_list:
                algo_tag = (f"sig_{sigstr}" if signal else "bkg"
                            ) + (f"_{('EtaSK' if etask else 'SK' if pusup else 'NoSK')}"
                                 f"_jetEt{fmt_float(jetet)}"
                                 f"_towerEt{fmt_float(toweret)}"
                                 f"_{'OR' if jtor else 'NoOR'}"
                                 f"_twrSF{fmt_scale_factor_tag(twrsf)}"
                                 f"_jetSF{fmt_scale_factor_tag(jetsf)}")
                # Mirrors the tag makeOutputMETFileName appends, so a log file name and the
                # output ntuple it belongs to stay readable against each other.
                if USE_GEP_JWOJ:
                    algo_tag += f"_GEPJwoJ_hardEt{fmt_float(jwojhardet)}"
                    # Mirrors makeOutputMETFileName: no tag at 1x1, so that output keeps the
                    # name it had before the block option existed.
                    if jwojblock != 1:
                        algo_tag += f"_blk{jwojblock}x{jwojblock}"

                input_files = find_input_files(sigstr)
                if not input_files and CAMPAIGN == "mc23":
                    sys.exit(f"[error] no mc23 inputs for '{sigstr}' at PU{PILEUP}")
                if not input_files:
                    input_files = [""]

                # Chunk the sorted input list into groups of FILES_PER_JOB.
                # Each chunk becomes one Condor job; the wrapper hadds the
                # chunk's inputs on the worker (preserving this order) and
                # runs metEmulation once on the merged file. The chunk's
                # output is named with its first fidx so the global hadd
                # of all jobs' outputs preserves event order.
                step = max(1, FILES_PER_JOB)
                for chunk_start in range(0, len(input_files), step):
                    chunk_paths = input_files[chunk_start:chunk_start + step]
                    chunk_fidxs = list(range(chunk_start, chunk_start + len(chunk_paths)))
                    first_fidx  = chunk_fidxs[0]
                    last_fidx   = chunk_fidxs[-1]
                    # `;` chosen as separator since Condor's submit-file ItemData
                    # parses on `,`. The wrapper splits on `;` and hadds in order.
                    infile_csv = ";".join(chunk_paths)
                    fidx_csv   = ";".join(str(i) for i in chunk_fidxs)
                    chunk_tag  = (f"file{first_fidx}" if first_fidx == last_fidx
                                  else f"files{first_fidx}to{last_fidx}")
                    safe = f"{label}_{algo_tag}_{chunk_tag}"
                    jobs.append({
                        "signal":  bool_str(signal),
                        "pusup":   bool_str(pusup),
                        "sigstr":  sigstr,
                        "jetet":   fmt_float(jetet),
                        "jtor":    bool_str(jtor),
                        "toweret": fmt_float(toweret),
                        "etask":   bool_str(etask),
                        "infile":  infile_csv,
                        "fidx":    first_fidx,    # used by metEmulation to name the output
                        "fidx_list": fidx_csv,    # full list for the wrapper's log
                        "twrsf":   fmt_float(twrsf),
                        "jetsf":   fmt_float(jetsf),
                        "jwoj":       bool_str(USE_GEP_JWOJ),
                        "jwojhardet": fmt_float(jwojhardet),
                        "jwojblock":   str(jwojblock),
                        "log_dir": log_dir,
                        "log":     os.path.join(log_dir, f"{safe}.log"),
                        "stdout":  os.path.join(log_dir, f"{safe}.out"),
                        "stderr":  os.path.join(log_dir, f"{safe}.err"),
                    })
    return jobs


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dry-run", action="store_true",
                        help="Print the .sub file but do not submit")
    parser.add_argument("--max-jobs", type=int, default=0, metavar="N",
                        help="Limit to first N jobs (0 = no limit)")
    parser.add_argument("--label", default="met_emulation",
                        help="Label prefix for log files and submit file (default: met_emulation)")
    parser.add_argument("--debug-files", action="store_true",
                        help="Print the fidx→filename mapping for every sample and exit")
    parser.add_argument("--lookup-fidx", type=int, nargs="+", metavar="N",
                        help="Look up which input file(s) correspond to the given output _fileN number(s) and exit")
    parser.add_argument("--pu", type=int, default=200, choices=[0, 140, 200], metavar="PILEUP",
                        help="Pileup scenario (default: 200). 140 reads the ntuples_PU140 "
                             "mirror tree instead of ntuples.")
    parser.add_argument("--campaign", default="mc23", choices=["mc23", "mc21"],
                        help="mc23 (default): ntuple lists of make_ntuple_file_lists.sh. "
                             "mc21: the local ntuples[_PU140] directories.")
    parser.add_argument("--fidx", type=int, nargs="+", metavar="N",
                        help="Submit only these _file<N> indices, e.g. the ones "
                             "hadd_emulator_outputs.sh reports as missing")
    parser.add_argument("--uncalib", action="store_true",
                        help="Use the UNCALIBRATED WTACone jets (*JetsTree) instead of the "
                             "JES-calibrated *CalibJetsTree ones; outputs go to "
                             "outputNTuplesDev_METv4_UncalibJets.")
    args = parser.parse_args()

    global PILEUP, CALIBRATED_WTACONE_JETS, CAMPAIGN, FILES_PER_JOB
    PILEUP = args.pu
    CAMPAIGN = args.campaign
    if CAMPAIGN == "mc23":
        FILES_PER_JOB = 1   # an mc23 ntuple already holds 10 GEP files (25k events, 3 GB)
    CALIBRATED_WTACONE_JETS = not args.uncalib

    all_samples = list(SIGNAL_STRINGS) + ["BACKGROUND"]

    if args.debug_files:
        print("File index map (fidx = value passed as $(FIDX) to each job):")
        print_file_index_map(all_samples)
        return

    if args.lookup_fidx:
        targets = set(args.lookup_fidx)
        print(f"Looking up fidx values: {sorted(targets)}\n")
        for sample in all_samples:
            files = find_input_files(sample)
            hits = {i: f for i, f in enumerate(files) if i in targets}
            if hits:
                print(f"Sample: {sample}")
                for fidx in sorted(hits):
                    print(f"  fidx {fidx:5d}  ->  {hits[fidx]}")
        return

    if CAMPAIGN == "mc23":
        args.label += "_mc23"
        print(f"[campaign] mc23: reading the ntuple lists in {ntuple_base()}")
        print("[campaign] Outputs take their sample name (mc23_13p6TeV_..., r17880 = PU200, r17879 = PU140) "
              "from the input ntuple.")
    # Tag non-default pileup so PU140 logs/itemdata/sub files don't collide with PU200.
    if args.pu != 200:
        args.label += f"_PU{args.pu}"
    if args.pu != 200 and CAMPAIGN == "mc21":
        print(f"[pileup] PU{args.pu}: reading inputs from {_NTUPLE_BASE_BY_PU[args.pu]}")
        print(f"[pileup] Outputs are tagged r16129 (PU140) instead of r16130 (PU200), "
              "so they sit alongside the PU200 ones without overwriting them.")
    # Both productions write the same filenames (only the output directory differs), so the
    # label keeps the uncalibrated logs/itemdata/sub files off the calibrated ones.
    if args.uncalib:
        args.label += "_uncalib"
        print("[calibration] UNCALIBRATED WTACone jets: reading *JetsTree, writing to "
              "outputNTuplesDev_METv4_UncalibJets (metOutputDir in metEmulation.cc)")

    # Tag a GEP JwoJ submission so its logs / itemdata / sub file sit beside a standard
    # submission's rather than overwriting them — the outputs already separate on the
    # _GEPJwoJ_hardEt tag in the filename, so only the bookkeeping needs it.
    if USE_GEP_JWOJ:
        args.label += "_GEPJwoJ"
        print(f"[GEP JwoJ] enabled: hard-term E_T thresholds {GEP_JWOJ_HARD_ET_THRESHOLDS} GeV")
        print(f"[GEP JwoJ] block sizes {GEP_JWOJ_BLOCK_SIZES} "
              f"({', '.join(f'{b}x{b} = {0.1*b:.1f}x{0.1*b:.1f}' for b in GEP_JWOJ_BLOCK_SIZES)})")
        bad = [b for b in GEP_JWOJ_BLOCK_SIZES if b not in (1, 2)]
        if bad:
            print(f"[error] unsupported GEP JwoJ block size(s) {bad}: only 1 and 2 tile the "
                  "tower grid exactly (see GEP_JWOJ_BLOCK_SIZES)")
            sys.exit(1)
        print("[GEP JwoJ] hard coefficient = jetScaleFactor, soft coefficient = towerScaleFactor "
              "(from SCALE_FACTOR_PAIRS)")
        print("[GEP JwoJ] outputs gain a _GEPJwoJ_hardEt{X} tag and the GEPJwoJ* branches; the "
              "standard jet/tower/total MET branches are still written alongside them.")

    log_dir = str(Path.home() / "condor_logs" / args.label)
    os.makedirs(log_dir, exist_ok=True)

    jobs = enumerate_jobs(log_dir, args.label)
    print(f"Total jobs (algorithm configs × input files): {len(jobs)}")

    if args.fidx:
        jobs = [j for j in jobs if j["fidx"] in args.fidx]
        print(f"Limiting to input file index {args.fidx}: {len(jobs)} job(s) (--fidx)")
        if not jobs:
            sys.exit("[error] no job has these indices")

    if args.max_jobs > 0:
        jobs = jobs[:args.max_jobs]
        print(f"Limiting to first {args.max_jobs} job(s) (--max-jobs)")

    itemdata_path = os.path.join(log_dir, f"{args.label}.dat")
    sub_path      = os.path.join(log_dir, f"{args.label}.sub")

    submit_text, itemdata_text = make_submit_file(jobs, str(WRAPPER), args.label, itemdata_path)

    with open(sub_path, "w") as fh:
        fh.write(submit_text)
    with open(itemdata_path, "w") as fh:
        fh.write(itemdata_text)
    print(f"Wrote submit file ({len(jobs)} job(s)): {sub_path}")
    print(f"Log directory: {log_dir}")

    if args.dry_run:
        print("\n--- file index map (fidx → input file per sample) ---")
        print_file_index_map(all_samples)
        print("\n--- .sub file ---")
        print(submit_text)
        print("\n--- itemdata (first 3 lines) ---")
        for line in itemdata_text.splitlines()[:3]:
            print(line)
        print("--- end (dry run, not submitted) ---")
        return

    result = subprocess.run(["condor_submit", sub_path], capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print("[error] condor_submit failed:", result.stderr)
        sys.exit(result.returncode)


if __name__ == "__main__":
    main()
