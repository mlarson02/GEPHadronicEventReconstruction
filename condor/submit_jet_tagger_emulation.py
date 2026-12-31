#!/usr/bin/env python3
"""
Generate and submit JetTagger emulation Condor jobs.

Jobs are parallelized over both algorithm configurations AND individual input
ntuples — one Condor job per (algorithm config, input file).  The INPUT_DIRS
dict maps each sample name to the directory containing its HERNTupler output
files; all *.root files found there become separate jobs.

Usage:
  python3 submit_jet_tagger_emulation.py [--dry-run] [--max-jobs N] [--label LABEL] [--pu 140] [--uncalib]
                                         [--campaign mc21] [--fidx N ...]

  --dry-run    print the .sub file without submitting
  --max-jobs N limit to first N jobs (useful for testing)
  --label STR  override the auto-generated label
  --pu N       pileup scenario (200 = default, 140 = the ntuples_PU140 mirrors)
  --uncalib    uncalibrated WTACone jets instead of the JES-calibrated ones; outputs go to
               outputNTuplesDev_gjTowerSamples_towerEtCutFixed (label gets "_uncalib")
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

WRAPPER = Path(__file__).parent / "run_jet_tagger_emulation_job.sh"

# ---------------------------------------------------------------------------
# Parameter grid — edit these to match jetTaggerConfigLocal.sh
# ---------------------------------------------------------------------------
# --- v2 nominal, UNCALIBRATED WTA cone jets (2026-10-07) --------------------------------
# ACTIVE. Submit with  --uncalib . The "before" arm of the before/after-calibration comparison
# of the v2 PU200 nominal configuration: the calibrated arm is already on disk (outputs in
# outputNTuplesDev_CalibJets, state in largeRJetIntermediateState_CalibJets), and the
# uncalibrated one was lost with the old directory. --uncalib reads the *JetsTree trees and writes
# to outputNTuplesDev_gjTowerSamples_towerEtCutFixed, under the SAME basename as the calibrated arm:
#   ..._r16130_rMerge_0.001_IOs_8_Seeds_2_R2_1.21_IO_gepWTAConeCellsTowersJets_
#   Seed_gepWTAConeCellsTowersJets_EtaSK_T2_subjetEt25GeV_ewm0_mep1_mec20GeV_v2
# Changed for this: ALGO_VERSIONS [2], R_MERGE_CUTS [0.001], N_IOS [8], INPUT_OBJECTS WTA cone
# jets, and the WTA cone entry of SUBJET_ET_SCAN_BY_SEED commented out (so subjetEt 25 / mec 20).
# T2 / EtaSK / ewm0 / mep1 / ggF + ttbar already matched. Restore the commented values after.
ALGO_VERSIONS  = [2]
#ALGO_VERSIONS  = [3]
R_MERGE_CUTS   = [0.001]
#R_MERGE_CUTS   = [2]
R_SQUARED_CUTS = [1.21]
# --- PU140 EtaSK backfill (2026-08-25) ------------------------------------------------
# PU140 (r16129) has only the _SK_ configs; every PU200 EtaSK config is missing at PU140,
# so a like-for-like PU140-vs-PU200 EtaSK overlay is impossible until these are produced.
# The rest of the grid below ALREADY matches the PU200 EtaSK encoding (v3, rMerge 0.001+2,
# R2 1.21, IO gepCellsTowers, Seed gepWTAConeCellsTowersJets, EtaSK, ewm0, mep1,
# subjetEt25/mec20) — the one mismatch is the input-object count: the existing files are
# all IOs_128, this was set to 256. Submit with  --pu 140  to write the r16129 outputs.
# To also backfill the FEX-seeded EtaSK configs, add "gFEXSRJ" / "jFEXSRJ" to SEED_OBJECTS
# below (note their PU200 counterparts use a subjetEt scan, so match SUBJET_ET_SCAN_BY_SEED).
# 256 = the new standard working point — ACTIVE. No IOs_256 output exists at either
#       pileup yet, so this is a fresh production rather than a backfill.
# 128 = the PU140 EtaSK backfill described above (matches every config on disk today);
#       swap it back in when you want the like-for-like PU140-vs-PU200 EtaSK overlay.
#N_IOS          = [128]
#N_IOS          = [256]
N_IOS          = [256]
N_SEEDS        = [2]
SIGNALS        = [True, False]
SIGNAL_STRINGS = ["ggF_hh_bbbb", "ttbar_allhad"]   # only used when signal=True
#INPUT_OBJECTS  = ["gepCellsTowers"]
INPUT_OBJECTS  = ["gepWTAConeCellsTowersJets"]
# --- gFEX EtaSK T2 backfill (2026-09-22) ------------------------------------------------
# ACTIVE. The seeding comparison (gFEX 25 / WTA cone 25 / jFEX 40 GeV, EtaSK, rMerge 2,
# IOs 256, v3, PU200) is missing exactly one arm in this production: gFEXSRJ exists ONLY as
# _EtaSK_T0_subjetEt25GeV. WTA cone and jFEX already have their _T2_ outputs, so this
# submission is narrowed to the single missing configuration —
#   SEED_OBJECTS        = ["gFEXSRJ"]        (subjetEt 25 / mec 20 come from the tables below)
#   INPUT_TOWER_ET_CUTS = [2.0]              T0 already on disk; do not remake it
#   PU_SUPPRESSION      = [True]             with ETA_SK_OBJECTS = [True] this is EtaSK alone
#   ETA_SK_OBJECTS      = [True]
# Everything else (v3, rMerge 2, R2 1.21, IOs 256, Seeds 2, IO gepCellsTowers, ewm0, mep1)
# already matches the other two arms, so the output basename comes out as
#   ..._rMerge_2_IOs_256_Seeds_2_R2_1.21_IO_gepCellsTowers_Seed_gFEXSRJ_EtaSK_T2_
#   subjetEt25GeV_ewm0_mep1_mec20GeV_v3
# SIGNAL_STRINGS is left at ggF + ttbar for parity with the existing gFEX _T0_ output (the
# plot only needs ggF; dropping "ttbar_allhad" saves 200 of ~2400 jobs).
# Restore the commented settings below once this backfill is done.
#SEED_OBJECTS   = ["jFEXSRJ"]
#SEED_OBJECTS   = ["gFEXSRJ"]
#SEED_OBJECTS   = ["gepWTAConeCellsTowersJets", "jFEXSRJ", "gFEXSRJ"]
SEED_OBJECTS   = ["gepWTAConeCellsTowersJets"]

# --- SK / NoSK at T0 (no 2 GeV input-tower cut), 2026-08-28 -----------------------------
# The T0 production so far is EtaSK ONLY, so a 1-1 EtaSK vs SK vs NoSK comparison is not
# possible without these. EtaSK already exists at both IO counts, so it is deliberately NOT
# regenerated: etask=False with pusup True/False yields exactly the two missing settings,
#   pusup=True  -> SK      (SoftKiller PU suppression)
#   pusup=False -> NoSK    (no PU suppression; never produced for LRJ before)
# Set ETA_SK_OBJECTS = [True, False] to rebuild all three in one go -- safe now that the
# degenerate (pusup=False, etask=True) corner is skipped in enumerate_jobs.
# --- Input-tower E_T cut [GeV] --------------------------------------------------------
# Was a compile-time constant (apply_input_tower_et_cut_) in jetTaggerEmulation.cc, so the
# cut and uncut productions could only be made one after the other by editing the source.
# It is a per-job parameter now, tagged _T<n> in the output name, so both can come out of a
# single submission: [0.0, 2.0] gives the _T0_ and _T2_ arms of the input-object study.
# NOTE _T2_ changed meaning: the EtaSK branch used to cut on a digitized literal that was
# 2 GeV under the old energy encoding and 4 GeV under the current one, while SK/NoSK cut at
# a true 2 GeV. The threshold is digitized consistently now, so new _T2_ EtaSK output is NOT
# comparable with the _T2_ EtaSK files already on disk. _T0_ is unaffected either way.
# gFEX EtaSK T2 backfill: T0 is already on disk, so only the 2 GeV arm is remade.
INPUT_TOWER_ET_CUTS = [0.0]
#INPUT_TOWER_ET_CUTS = [0.0, 2.0]

# gFEX EtaSK T2 backfill: [True] + ETA_SK_OBJECTS [True] is EtaSK alone (SK/NoSK exist).
PU_SUPPRESSION = [True, False]
#PU_SUPPRESSION = [True, False]
ETA_SK_OBJECTS = [True, False]  # True = use EtaSK PU-suppressed towers+jets (gepCellsTowers and WTAConeJets only)
#ETA_SK_OBJECTS = [True, False]
ET_WEIGHTED_MIDPOINTS      = [False]
MIN_ET_SEED_POS_OPT        = [True]

SUBJET_ET_BY_SEED = {
    "gFEXSRJ":                   25,
    "jFEXSRJ":                   40,
    "gepWTAConeCellsTowersJets":  25,
}

MIN_ET_SEED_POS_OPT_CUT_BY_SEED = {
    "gFEXSRJ":                   20.0,
    "jFEXSRJ":                   30.0,
    "gepWTAConeCellsTowersJets":  20.0,
}

# Optional subjet E_T scan [GeV], per seed object. A seed listed here is submitted
# once per scan point instead of once at its SUBJET_ET_BY_SEED default; seeds left
# out (or set to an empty list) keep that single default. The min-E_T seed-position
# optimization cut follows each scan point, holding the seed's default
# (subjet E_T - cut) offset fixed -- currently 5 GeV for every seed, so scanning
# jFEX over 25/30/35/40 GeV pairs with mec 20/25/30/35 GeV.
SUBJET_ET_SCAN_BY_SEED = {
    "jFEXSRJ":                   [45],
    #"gFEXSRJ":                   [25, 30, 35, 40],
    #"gepWTAConeCellsTowersJets": [40, 45, 50, 55, 60],
}

# Directories containing HERNTupler output ntuples for each sample.
# All *.root files found are submitted as separate parallel jobs.
# Key must match a signal string from SIGNAL_STRINGS, or "BACKGROUND".
# Values may be a single path string or a list of paths (used for the
# 10 JZ dijet slices, which are pooled together under "BACKGROUND").
_NTUPLE_BASE = "/data/larsonma/GEPHadronicEventReconstruction/ntuples"
# PU140 ntuples live in a parallel directory tree with identical sample
# subdirectory names (see submit_all_ntupler.sh --pu 140). Selected with --pu 140;
# every INPUT_DIRS path below is remapped onto this base by ntuple_dir().
_NTUPLE_BASE_BY_PU = {
    200: _NTUPLE_BASE,
    140: "/data/larsonma/GEPHadronicEventReconstruction/ntuples_PU140",
}
# Pileup scenario for this submission; set from --pu in main().
PILEUP = 200
# "mc23" reads the ntuple lists of make_ntuple_file_lists.sh (ntuples on MWT2 or /data), "mc21" the local
# directories above. Set from --campaign in main(), whose default is mc23.
CAMPAIGN = "mc21"
_LIST_BASE_MC23 = Path(__file__).resolve().parent / "ntupleLists_mc23"
# Seed / input with the JES-calibrated WTACone jets (*CalibJetsTree) — the default production.
# --uncalib sets this False: the uncalibrated *JetsTree trees, written to the uncalibrated
# production's directory (jetTaggerEmulation.cc outputNTupleDir). Set from --uncalib in main().
CALIBRATED_WTACONE_JETS = True
INPUT_DIRS = {
    "ggF_hh_bbbb":                f"{_NTUPLE_BASE}/ggF_HHbbbb_v4/",
    "VBF_hh_bbbb":                f"{_NTUPLE_BASE}/VBF_HHbbbb_v4/",
    "ZvvHbb":                     f"{_NTUPLE_BASE}/ZvvHbb_v4/",
    "Zprime_ttbar_allhad_flatpT": f"{_NTUPLE_BASE}/Zprime_ttbar_allhad_flatpT_v4/",
    "ttbar_allhad":               f"{_NTUPLE_BASE}/ttbar_allhad_v4/",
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


def subjet_et(seed_obj: str) -> int:
    return SUBJET_ET_BY_SEED.get(seed_obj, 25)


def min_et_seed_pos_opt_cut(seed_obj: str) -> float:
    return MIN_ET_SEED_POS_OPT_CUT_BY_SEED.get(seed_obj, 20.0)


def subjet_et_points(seed_obj: str) -> list[int]:
    """Subjet E_T thresholds [GeV] to submit for this seed: the configured scan
    points, or the single SUBJET_ET_BY_SEED default when no scan is set."""
    return list(SUBJET_ET_SCAN_BY_SEED.get(seed_obj) or [subjet_et(seed_obj)])


def seed_subjet_et_points() -> list[tuple[str, int]]:
    """(seed object, subjet E_T) pairs covering SEED_OBJECTS -- one entry per seed,
    or one per scan point for seeds listed in SUBJET_ET_SCAN_BY_SEED."""
    return [(seed_obj, sjett)
            for seed_obj in SEED_OBJECTS
            for sjett in subjet_et_points(seed_obj)]


def min_et_seed_pos_opt_cut_for(seed_obj: str, sjett: int) -> float:
    """min-E_T seed-position-optimization cut paired with a scanned subjet E_T,
    preserving the seed's default (subjet E_T - cut) offset."""
    offset = subjet_et(seed_obj) - min_et_seed_pos_opt_cut(seed_obj)
    return sjett - offset


def fmt_rmerge(v: float) -> str:
    return f"{v:.4g}"


def fmt_r2(v: float) -> str:
    return f"{v:.3g}"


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
    """Print the fidx → input file mapping for each sample.

    This is the authoritative index that jobs receive as $(FIDX) and $(INFILE).
    Use it to verify alignment between input ntuple numbering and output numbering.
    """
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
        f"# Auto-generated by submit_jet_tagger_emulation.py for: {label}",
        "",
        f"executable            = {wrapper}",
        "universe              = vanilla",
        "request_cpus          = 1",
        "request_memory        = 4096",
        "request_disk          = 4096",
        '+queue                = "short"',
        "getenv                = false",
        # mc23 inputs are read over XRootD: needs the proxy, and a failed read is worth another try
        *(["use_x509userproxy     = true",
           "x509userproxy         = /home/larsonma/x509proxy",
           "max_retries           = 2"] if CAMPAIGN == "mc23" else []),
        "",
        # pileup and calibration are fixed for the whole submission, so they go in the header
        # rather than the per-job ItemData.
        f"arguments = $(RMRG) $(R2) $(NIOS) $(NSEEDS) $(ALGOV) $(SIG) $(SIGSTR) $(PUSUP) $(INOBJ) $(SEEDOBJ) $(SJETT) $(ETWM) $(MINETO) $(MINETC) $(INFILE) $(FIDX) $(ETASK) {PILEUP} $(TOWERET) {bool_str(CALIBRATED_WTACONE_JETS)}",
        "log       = $(LOG)",
        "output    = $(OUT)",
        "error     = $(ERR)",
        "",
        f"queue RMRG, R2, NIOS, NSEEDS, ALGOV, SIG, SIGSTR, PUSUP, INOBJ, SEEDOBJ, SJETT, ETWM, MINETO, MINETC, INFILE, FIDX, ETASK, TOWERET, LOG, OUT, ERR from {itemdata_path}",
    ]

    data_lines = []
    for j in jobs:
        data_lines.append(
            f"{j['rmrg']}, {j['r2']}, {j['nios']}, {j['nseeds']}, {j['algov']}, "
            f"{j['signal']}, {j['sigstr']}, {j['pusup']}, {j['inobj']}, {j['seedobj']}, "
            f"{j['sjett']}, {j['etwm']}, {j['mineto']}, {j['minetc']}, "
            f"{j['infile']}, {j['fidx']}, {j['etask']}, {j['towercut']}, "
            f"{j['log']}, {j['stdout']}, {j['stderr']}"
        )

    return "\n".join(submit_lines), "\n".join(data_lines)


def enumerate_jobs(log_dir: str, label: str) -> list[dict]:
    jobs = []
    for algov, rmrg, r2, nios, nseeds in itertools.product(
            ALGO_VERSIONS, R_MERGE_CUTS, R_SQUARED_CUTS, N_IOS, N_SEEDS):
        if algov == 2 and rmrg != 0.001:
            continue
        for inobj, (seedobj, sjett) in itertools.product(INPUT_OBJECTS, seed_subjet_et_points()):
            minetc = min_et_seed_pos_opt_cut_for(seedobj, sjett)
            for etwm, mineto in itertools.product(
                    ET_WEIGHTED_MIDPOINTS, MIN_ET_SEED_POS_OPT):
                for signal in SIGNALS:
                    sig_list = SIGNAL_STRINGS if signal else ["BACKGROUND"]
                    for sigstr in sig_list:
                        for pusup in PU_SUPPRESSION:
                            for etask, towercut in itertools.product(ETA_SK_OBJECTS, INPUT_TOWER_ET_CUTS):
                                # EtaSK selects the PU-suppressed *input objects* (towers), so it
                                # only constrains inobj. The seed collection is independent:
                                # jetTaggerEmulation.cc branches on seedObjectType first, and the
                                # FEX seeds come from their own resim trees, so EtaSK towers can
                                # be seeded by jFEX/gFEX SRJ just as well as by WTA cone jets.
                                if etask and inobj not in ("gepCellsTowers", "gepWTAConeCellsTowersJets"):
                                    continue
                                # The tag below is EtaSK whenever etask is set, whatever pusup
                                # is, so (pusup=False, etask=True) would write the SAME output
                                # filename as (pusup=True, etask=True) -- two jobs racing on one
                                # file. Skip the degenerate corner so PU_SUPPRESSION and
                                # ETA_SK_OBJECTS can both be [True, False] and yield exactly the
                                # three distinct settings: EtaSK, SK, NoSK.
                                if etask and not pusup:
                                    continue
                                if etask:
                                    pu_tag = "EtaSK"
                                elif pusup:
                                    pu_tag = "SK"
                                else:
                                    pu_tag = "NoSK"
                                algo_tag = (f"rM{fmt_rmerge(rmrg)}_R2{fmt_r2(r2)}_IOs{nios}"
                                            f"_Sd{nseeds}_v{algov}"
                                            f"_{'sig' if signal else 'bkg'}"
                                            f"_{sigstr if signal else 'bkg'}"
                                            f"_{pu_tag}"
                                            f"_T{int(towercut)}"
                                            f"_sjet{sjett}"
                                            f"_etwm{int(etwm)}_mep{int(mineto)}"
                                            f"_mec{minetc:.4g}")

                                # Discover per-file parallelism
                                input_files = find_input_files(sigstr)
                                if not input_files and CAMPAIGN == "mc23":
                                    sys.exit(f"[error] no mc23 inputs for '{sigstr}' at PU{PILEUP}")
                                if not input_files:
                                    # Fall back: single job with empty path (uses makeInputFileName)
                                    input_files = [""]

                                for fidx, infile_path in enumerate(input_files):
                                    safe = f"{label}_{algo_tag}_file{fidx}"
                                    jobs.append({
                                        "rmrg":    fmt_rmerge(rmrg),
                                        "r2":      fmt_r2(r2),
                                        "nios":    nios,
                                        "nseeds":  nseeds,
                                        "algov":   algov,
                                        "signal":  bool_str(signal),
                                        "sigstr":  sigstr,
                                        "pusup":   bool_str(pusup),
                                        "inobj":   inobj,
                                        "seedobj": seedobj,
                                        "sjett":   sjett,
                                        "etwm":    bool_str(etwm),
                                        "mineto":  bool_str(mineto),
                                        "minetc":  minetc,
                                        "infile":  infile_path,
                                        "fidx":    fidx,
                                        "etask":   bool_str(etask),
                                        "towercut": fmt_r2(towercut),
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
    parser.add_argument("--label", default="jet_tagger_emulation",
                        help="Label prefix for log files and submit file (default: jet_tagger_emulation)")
    parser.add_argument("--debug-files", action="store_true",
                        help="Print the fidx→filename mapping for every sample and exit")
    parser.add_argument("--lookup-fidx", type=int, nargs="+", metavar="N",
                        help="Look up which input file(s) correspond to the given output _fileN number(s) and exit")
    parser.add_argument("--pu", type=int, default=200, choices=[140, 200], metavar="PILEUP",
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
                             "JES-calibrated *CalibJetsTree ones; outputs go to the uncalibrated "
                             "production directory.")
    args = parser.parse_args()

    global PILEUP, CALIBRATED_WTACONE_JETS, CAMPAIGN
    PILEUP = args.pu
    CAMPAIGN = args.campaign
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
    # label is what keeps the uncalibrated logs/itemdata/sub files off the calibrated ones.
    if args.uncalib:
        args.label += "_uncalib"
        print("[calibration] UNCALIBRATED WTACone jets: reading *JetsTree, writing to "
              "outputNTuplesDev_gjTowerSamples_towerEtCutFixed (set in jetTaggerEmulation.cc)")

    log_dir = str(Path.home() / "condor_logs" / args.label)
    os.makedirs(log_dir, exist_ok=True)

    jobs = enumerate_jobs(log_dir, args.label)
    print(f"Total jobs (algorithm configs × input files): {len(jobs)}")

    if not jobs:
        print("[error] No jobs generated. Every (input object, seed object, ...) combination "
              "was filtered out — check that ETA_SK_OBJECTS is compatible with INPUT_OBJECTS.")
        sys.exit(1)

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
