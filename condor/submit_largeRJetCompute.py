#!/usr/bin/env python3
"""
Discover, submit, and select largeRJet compute/plot configurations.

DISCOVERY instead of a hand-typed grid: every merged background jet-tagger output in
TAGGER_DIR is one algorithm configuration (the filename encodes it — the same tags
analysisHelperFunctions.h ParseFileName decodes). Each configuration is paired with
every SIGNAL_STRINGS sample whose matching signal tagger output exists. Compute
therefore covers "everything reasonable that exists on disk" and never needs editing
when new emulation outputs appear; plotting later is a --select away.

State files are keyed by the background tagger basename and their contents carry no
pair indices, so:
  * compute jobs are submitted ONCE per distinct background configuration (all signal
    samples share it — signal loops run in the plot stage anyway);
  * any plot-time subset/order of pairs works against previously computed state.

Usage:
  python3 submit_largeRJetCompute.py [--dry-run] [--pairs-only] [--pu 140] [--campaign mc21]
                                     [--select SUBSTR ...] [--n-jobs N] [--label STR]

  --campaign C  mc23 (default) or mc21. mc23 ntuples are the file lists of make_ntuple_file_lists.sh and
                the tagger outputs are looked up by the sample names of those lists; jobs get more memory,
                the grid proxy and no 4 h limit (5.7x the mc21 background). "_mc23" is appended to the label.
  --select S    keep only pairs whose description or filename contains S. Repeatable;
                entries are AND-ed, and '|' inside ONE entry gives OR-ed alternatives
                (e.g. --select "_IOs_128_|_IOs_256_"). Same rule as lrj_plot_select_
                in the plot macro. Applies to the written pair list and, without
                --pairs-only, to what is submitted.
  --pairs-only  write ../analysis/largeRJetFilePairs.txt for a plot run, submit
                nothing; warns for selected pairs whose state file is missing.
  --dry-run     print everything, write and submit nothing
  --pu N        200 (mc21 r16130 / mc23 r17880, default), 140 (r16129 / r17879), or "both" = one list holding
                BOTH pileups, which is what a PU140-vs-PU200 overlay needs
  --n-jobs N    background slices per config (default 1; >1 unproven, see splitPlan 5b)
  --label STR   study label: condor log dir + overlay output dir name
  --production P  named tagger production (TAGGER_DIRS). Repeatable: one pair list then holds
                several productions, each pair tagged JES=calib / JES=uncalib, e.g. the
                before/after-calibration overlay:
                    --production calibJets --production towerEtCutFixed

Typical flows:
  compute everything available:   python3 submit_largeRJetCompute.py
  plot a subset later:            python3 submit_largeRJetCompute.py --pairs-only \
                                      --select ggF --select rMerge_0.001 --select IOs_128 \
                                      --label seededConeOnly
                                  cd ../analysis && root -b -l -q 'largeRJetPlot.C'
"""

import argparse
import glob
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

WRAPPER   = Path(__file__).parent / "run_largeRJetCompute_job.sh"
PAIRS_TXT = Path(__file__).parent.parent / "analysis" / "largeRJetFilePairs.txt"

# ---------------------------------------------------------------------------
# What to look at — these rarely change.
# ---------------------------------------------------------------------------
# Jet-tagger outputs. ONE directory holds every production: the 2 GeV input-tower E_T cut
# (jetTaggerEmulation.cc `apply_input_tower_et_cut_`) is recorded in the FILENAME as _T2_
# (cut applied) or _T0_ (no cut), not in the path, so both are discovered together and can
# be overlaid. Select one with --select _T0_ / --select _T2_. Override the directory
# per-invocation with --tagger-dir, or by name with --production.
# Each production writes the SAME filenames for the same configuration, so a production is
# only identified by its directory — and state files are keyed on the tagger BASENAME alone.
# Every entry therefore needs its own state directory in STATE_DIRS below, and the two are
# switched together via --production.
TAGGER_DIRS = {
    # Current: seeded / fed with the JES-calibrated WTACone CellsTowers jets
    # (use_calibrated_wtacone_jets_ in jetTaggerEmulation.cc and largeRJetAnalysisCore.h).
    "calibJets": "/data/larsonma/LargeRadiusJets/outputNTuplesDev_CalibJets",
    # Uncalibrated WTACone jets. The input-tower E_T cut is a per-job parameter and is applied consistently at
    # every PU-suppression branch (see default_input_tower_et_cut_gev_ in jetTaggerEmulation.cc).
    "towerEtCutFixed": "/data/larsonma/LargeRadiusJets/outputNTuplesDev_gjTowerSamples_towerEtCutFixed",
    # Previous: _T2_ meant a 4 GeV cut on the EtaSK arm and 2 GeV on SK/NoSK. Kept so the old
    # plots remain reproducible; do not mix its files with the ones above in a single study.
    "all": "/data/larsonma/LargeRadiusJets/outputNTuplesDev_gjTowerSamples",
}
STATE_DIRS = {
    "calibJets":       "/data/larsonma/LargeRadiusJets/largeRJetIntermediateState_CalibJets_OverlapStudies",
    "towerEtCutFixed": "/data/larsonma/LargeRadiusJets/largeRJetIntermediateState_towerEtCutFixed",
    "all":             "/data/larsonma/LargeRadiusJets/largeRJetIntermediateState",
}
# The compute/plot jobs pick each pair's state directory from its tagger directory
# (lrjProductions() in largeRJetAnalysisCore.h mirrors the two dicts above), so --production can
# be repeated to put several productions in ONE pair list. This default must still match
# largeRJetStateRegistry.h's default stateDir, used for directories missing from that table.
DEFAULT_PRODUCTION = "calibJets"
TAGGER_DIR = TAGGER_DIRS[DEFAULT_PRODUCTION]
STATE_DIR  = Path(STATE_DIRS[DEFAULT_PRODUCTION])
# JES calibration of each production's WTA cone jets, appended to every pair description so
# --select / kPlotSelect can pick one arm of a before/after-calibration overlay. The "JES="
# prefix is what keeps the tokens disjoint: a bare "calib" is a substring of "uncalib".
JES_TOKENS = {"calibJets": "JES=calib", "towerEtCutFixed": "JES=uncalib", "all": "JES=uncalib"}

# Signal samples to pair with each discovered configuration (only pairs whose signal
# tagger output exists are kept, so listing a sample here is free).
SIGNAL_STRINGS = ["ggF_hh_bbbb", "ttbar_allhad", "Zprime_ttbar_allhad_flatpT"]
# Signals every configuration should have: a missing one gets a [WARNING] per selected config
# (its emulation was never run), not the one-line [info] the optional samples get.
NOMINAL_SIGNALS = ["ggF_hh_bbbb", "ttbar_allhad"]

# Discovered configurations matching any of these substrings are dropped entirely
# (e.g. one-off debug encodings). Checked against the config suffix.
EXCLUDE_CONFIGS = []

NTUPLE_BASE_BY_PU = {
    200: "/data/larsonma/GEPHadronicEventReconstruction/ntuples",
    140: "/data/larsonma/GEPHadronicEventReconstruction/ntuples_PU140",
}
RTAG_BY_PU = {200: "r16130", 140: "r16129"}

# signal string -> (ntuple subdirectory, mc tag up to and excluding the r-tag)
SAMPLES = {
    "ggF_hh_bbbb":                ("ggF_HHbbbb_v4",                "mc21_14TeV_HHbbbb_HLLHC_e8564_s4422"),
    "VBF_hh_bbbb":                ("VBF_HHbbbb_v4",                "mc21_14TeV_HHbbbb_HLLHC_VBF_e8557_s4422"),
    "ZvvHbb":                     ("ZvvHbb_v4",                    "mc21_14TeV_ZvvH125_bb_e8557_s4422"),
    "ttbar_allhad":               ("ttbar_allhad_v4",              "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422"),
    "Zprime_ttbar_allhad_flatpT": ("Zprime_ttbar_allhad_flatpT_v4","mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422"),
}
BACKGROUND_TAG = "mc21_14TeV_jj_JZ_e8557_s4422"

# "mc23" (command-line default) or "mc21", set by --campaign. mc23 names are never written down here: they
# come from the ntuple lists, PU<PU>/<SAMPLES subdirectory>/mc23_13p6TeV_<...>_DAOD_NTUPLE_GEP.txt.
CAMPAIGN = "mc23"
LIST_BASE_MC23 = Path(__file__).resolve().parent / "ntupleLists_mc23"

# ---------------------------------------------------------------------------


def sample_files(sample: str, pu: int):
    """(tag, ntuple) of a SAMPLES entry or "background": tag = start of its tagger output names, up to and
    including the r-tag; ntuple = path or glob for the pair list. None if an mc23 ntuple list is missing."""
    if CAMPAIGN == "mc21":
        base, rtag = NTUPLE_BASE_BY_PU[pu], RTAG_BY_PU[pu]
        if sample == "background":
            return (f"{BACKGROUND_TAG}_{rtag}",
                    f"{base}/QCD_Dijet_JZ*_v4/mc21_14TeV_jj_JZ*_e8557_s4422_{rtag}_DAOD_NTUPLE_GEP.root")
        subdir, mc_tag = SAMPLES[sample]
        return f"{mc_tag}_{rtag}", f"{base}/{subdir}/{mc_tag}_{rtag}_DAOD_NTUPLE_GEP.root"
    subdirs = [f"QCD_Dijet_JZ{i}_v4" for i in range(10)] if sample == "background" else [SAMPLES[sample][0]]
    lists = [sorted((LIST_BASE_MC23 / f"PU{pu}" / d).glob("mc23_13p6TeV_*_DAOD_NTUPLE_GEP.txt")) for d in subdirs]
    if any(len(l) != 1 for l in lists):
        return None
    tag, ntuple = lists[0][0].name.split("_DAOD_NTUPLE_GEP")[0], str(lists[0][0])
    if sample == "background":   # tagger outputs pool the slices (_JZ_); the macro takes the ten lists as one glob
        tag, ntuple = tag.replace("_JZ0_", "_JZ_"), ntuple.replace("_JZ0_", "_JZ*_")
    return tag, ntuple


def discover_configs(bkg_tag: str, tagger_dir: str) -> list[str]:
    """Config suffixes (everything after '<bkg_tag>_', .root included)
    of every merged background tagger output at this pileup."""
    prefix = f"{bkg_tag}_"
    suffixes = []
    for f in sorted(glob.glob(f"{tagger_dir}/{prefix}*.root")):
        name = Path(f).name
        if re.search(r"_file\d+\.root$", name):
            continue                      # per-file emulation chunk, not a merged output
        suffix = name[len(prefix):]
        if any(x in suffix for x in EXCLUDE_CONFIGS):
            continue
        suffixes.append(suffix)
    return suffixes


def describe(suffix: str) -> str:
    """Compact human/select-friendly description parsed from the config suffix."""
    fields = []
    for pat, label in [(r"rMerge_([\d.]+)", "rMerge={}"), (r"IOs_(\d+)", "IOs={}"),
                       (r"_IO_([A-Za-z]+)_Seed", "IO={}"), (r"_Seed_([A-Za-z]+)_", "Seed={}"),
                       (r"_(EtaSK|SK|NoSK)_", "{}"), (r"_T(\d+)_subjetEt", "T{}"),
                       (r"subjetEt(\d+)GeV", "subjetEt={}"),
                       (r"_ewm(\d)_", "ewm{}"), (r"_mep(\d)_", "mep{}"),
                       (r"_mec(\d+)GeV", "mec={}"), (r"_v(\d)\.root", "v{}")]:
        m = re.search(pat, suffix)
        if m:
            fields.append(label.format(m.group(1)))
    return " ".join(fields) if fields else suffix


def build_pairs(pu: int, tagger_dir: str, jes_token: str = ""):
    """(desc, sigNtuple, sigTagger, bkgNtuple, bkgTagger) per (config, signal) with an
    existing signal tagger; deterministic order: config suffix, then SIGNAL_STRINGS.
    jes_token (JES_TOKENS) is appended to each description when given."""
    files = {s: sample_files(s, pu) for s in ["background", *SIGNAL_STRINGS]}
    for s in [s for s, f in files.items() if f is None]:
        print(f"[{'error' if s == 'background' else 'WARNING'}] {s}: ntuple list(s) missing in {LIST_BASE_MC23}/PU{pu}"
              f" (make_ntuple_file_lists.sh --pu {pu}, or --campaign mc21)")
    if files["background"] is None:
        sys.exit(1)
    bkg_tag, bkg_ntuple = files["background"]
    pairs, missing_sig = [], []
    for suffix in discover_configs(bkg_tag, tagger_dir):
        bkg_tagger = f"{tagger_dir}/{bkg_tag}_{suffix}"
        for sig in [s for s in SIGNAL_STRINGS if files[s]]:
            sig_tag, sig_ntuple = files[sig]
            sig_tagger = f"{tagger_dir}/{sig_tag}_{suffix}"
            desc = f"sample={sig} PU{pu} {describe(suffix)}" + (f" {jes_token}" if jes_token else "")
            if not Path(sig_tagger).exists():
                missing_sig.append((sig, desc, sig_tagger, bkg_tagger))
                continue
            pairs.append((desc, sig_ntuple, sig_tagger, bkg_ntuple, bkg_tagger))
    return pairs, missing_sig


def state_dir_for(bkg_tagger: str) -> Path:
    """State directory of the production a background tagger output belongs to — the same
    directory rule as lrjProductions() in largeRJetAnalysisCore.h. STATE_DIR otherwise."""
    for name, d in TAGGER_DIRS.items():
        if Path(bkg_tagger).parent == Path(d):
            return Path(STATE_DIRS[name])
    return STATE_DIR


def select_pairs(pairs, selects):
    """Entries are AND-ed; alternatives within one entry are OR-ed on '|'. Same rule as
    lrj_plot_select_ in largeRJetAnalysisCore.h — the two selectors must agree, since a
    study is normally carved here and then mirrored in largeRJetPlot.C."""
    if not selects:
        return pairs
    return [p for p in pairs if matches_select(p[0] + " " + p[2] + " " + p[4], selects)]


def matches_select(haystack, selects):
    """--select rule on one string: entries AND-ed, '|' alternatives OR-ed."""
    return all(any(alt and alt in haystack for alt in s.split("|")) for s in selects)


def write_pairs_file(pairs, pu, label, dry_run, dest: Path = None):
    lines = [
        f"# Generated by submit_largeRJetCompute.py on {datetime.now():%Y-%m-%d %H:%M:%S}",
        f"# --pu {pu}  label: {label}" + (f"  campaign: {CAMPAIGN}" if CAMPAIGN != "mc21" else ""),
        "# Read by largeRJetCompute.C / largeRJetPlot.C. Regenerate (with --pairs-only",
        "# and --select filters) rather than hand-editing.",
        f"overlaydir overlayMultipleFiles/largeRJet_{label}/",
    ]
    for i, (desc, sn, st, bn, bt) in enumerate(pairs):
        lines.append(f"# pair {i}: {desc}")
        lines.append(f"pair {sn} {st} {bn} {bt}")
    text = "\n".join(lines) + "\n"
    out = dest or PAIRS_TXT
    if dry_run:
        print(f"--- {out} (dry run, not written) ---\n{text}")
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text)
        print(f"Wrote {len(pairs)} pair(s) to {out}")


def make_submit_file(compute_jobs, n_jobs, label, log_dir, pairs_path):
    lines = [
        f"# Auto-generated by submit_largeRJetCompute.py for: {label}",
        "",
        f"executable            = {WRAPPER}",
        "universe              = vanilla",
        "request_cpus          = 1",
        *(["request_memory        = 8192",
           "request_disk          = 2048",
           '+queue                = "short"'] if CAMPAIGN == "mc21" else
          # mc21 jobs: 1.1M background events, 38-54 min, 2.3-2.7 GB. mc23 has 6.3M: ~3.6-5 h, up to ~13 GB
          # if all of that memory is per event. Lower the request once the first job's log shows the real use.
          ["request_memory        = 16384",
           "request_disk          = 2048",
           "use_x509userproxy     = true",
           "x509userproxy         = /home/larsonma/x509proxy"]),
        "getenv                = false",
        "",
        # Per-submission SNAPSHOT, not the shared analysis/largeRJetFilePairs.txt: jobs read
        # this path when they START, so a second submission (or a --pairs-only plot
        # selection) overwriting the shared file would silently repoint jobs already in the
        # queue at a different pair list — which is exactly what happened on 2026-08-21.
        f"arguments = $(PAIR_INDEX) $(JOB_INDEX) {n_jobs} {pairs_path}",
        f"log       = {log_dir}/job_$(PAIR_INDEX)_$(JOB_INDEX).log",
        f"output    = {log_dir}/job_$(PAIR_INDEX)_$(JOB_INDEX).out",
        f"error     = {log_dir}/job_$(PAIR_INDEX)_$(JOB_INDEX).err",
        "",
        "queue PAIR_INDEX, JOB_INDEX from (",
    ]
    for pair_index in compute_jobs:
        for j in range(n_jobs):
            lines.append(f"  {pair_index}, {j}")
    lines.append(")")
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run",    action="store_true")
    ap.add_argument("--pairs-only", action="store_true")
    ap.add_argument("--campaign", default="mc23", choices=("mc23", "mc21"))
    ap.add_argument("--select", action="append", default=[], metavar="SUBSTR")
    # "both" puts PU140 AND PU200 pairs in ONE list, which is what a cross-pileup
    # overlay needs: the plot stage labels mixed runs "<PU> = 140, 200" and appends
    # "<PU> = 140"/"= 200" to each legend entry (see overlayMixesPileup in the core).
    ap.add_argument("--pu", default="200", choices=("200", "140", "both"))
    # Default 1 = one job per configuration, over the full background. Chunking
    # (--n-jobs > 1) was originally suspected of causing the 2026-08-21 bad_alloc
    # failures; that was wrong (the pair-skip UB was — see splitPlan 5b, now fixed).
    # Chunking is simply unvalidated: leave at 1 until a clean run is diffed against
    # the monolith.
    ap.add_argument("--n-jobs", type=int, default=1,
                    help="background slices per config; >1 is UNSAFE, see splitPlan 5b")
    ap.add_argument("--label",  default=None)
    # Which jet-tagger production to discover configurations from. --production names one of
    # the known ones; --tagger-dir takes an arbitrary path and wins if both are given.
    # Repeatable: each --production adds its tagger directory to the SAME pair list, e.g.
    #   --production calibJets --production towerEtCutFixed
    # for the before/after-calibration overlay. Descriptions carry JES=calib / JES=uncalib.
    ap.add_argument("--production", choices=sorted(TAGGER_DIRS), action="append", default=None,
                    help="named tagger production (default: the TAGGER_DIR set in this file);"
                         " repeat to put several productions in one pair list")
    ap.add_argument("--tagger-dir", default=None, metavar="DIR",
                    help="explicit tagger output directory; overrides --production")
    args = ap.parse_args()

    global TAGGER_DIR, STATE_DIR, CAMPAIGN
    CAMPAIGN = args.campaign
    # (tagger directory, description token) for every production discovered into this list
    if args.tagger_dir:
        TAGGER_DIR = args.tagger_dir.rstrip("/")
        sources = [(TAGGER_DIR, "")]
        print(f"[state] --tagger-dir given; state directory stays {STATE_DIR}."
              " Pass --production instead if this is a separate production, or its chunks will"
              " land on top of that one's.")
    elif args.production:
        productions = list(dict.fromkeys(args.production))   # de-duplicated, order kept
        sources = [(TAGGER_DIRS[p], JES_TOKENS.get(p, "")) for p in productions]
        # State is keyed on the tagger basename, which is identical across productions, so the
        # state directory has to follow or this production would read the other one's results.
        # Per pair via state_dir_for(); the jobs do the same in the core.
        for p in productions:
            print(f"[state] {p}: {STATE_DIRS[p]}")
    else:
        sources = [(TAGGER_DIR, JES_TOKENS.get(DEFAULT_PRODUCTION, ""))]
    for tagger_dir, _tok in sources:
        if not Path(tagger_dir).is_dir():
            print(f"[error] tagger directory does not exist: {tagger_dir}")
            sys.exit(1)
        print(f"[tagger] discovering configurations from {tagger_dir}")

    label = (args.label or f"{datetime.now():%Y%m%d_%H%M%S}") + ("_mc23" if CAMPAIGN == "mc23" else "")
    pu_list = [140, 200] if args.pu == "both" else [int(args.pu)]
    pairs, missing_sig = [], []
    for tagger_dir, jes_token in sources:
        for _pu in pu_list:
            _p, _m = build_pairs(_pu, tagger_dir, jes_token)
            pairs += _p; missing_sig += _m
    # missing_sig: (signal, description, expected signal tagger, background tagger)
    optional = [m for m in missing_sig if m[0] not in NOMINAL_SIGNALS]
    if optional:
        print(f"[info] {len(optional)} optional (config, signal) combination(s) skipped —"
              " no signal tagger output on disk. First few:")
        for sig, _desc, sig_tagger, _bkg in optional[:5]:
            print(f"       {sig}: {Path(sig_tagger).name}")
    # Nominal signals: every missing one inside the --select, so a study never drops one silently
    for sig, desc, sig_tagger, bkg_tagger in missing_sig:
        if sig not in NOMINAL_SIGNALS:
            continue
        if args.select and not matches_select(desc + " " + sig_tagger + " " + bkg_tagger, args.select):
            continue
        print(f"[WARNING] nominal signal missing, no pair: {desc}\n"
              f"          expected {sig_tagger}\n"
              f"          run its jet-tagger emulation (signal only; the background exists)")
    n_before = len(pairs)
    pairs = select_pairs(pairs, args.select)
    if args.select:
        print(f"--select {args.select} kept {len(pairs)} of {n_before} pair(s)")
    if not pairs:
        print("No pairs survive discovery + --select filters."); sys.exit(1)

    print(f"=== {len(pairs)} pair(s) discovered, {CAMPAIGN} PU{args.pu} ===")
    for i, (desc, *_r) in enumerate(pairs):
        print(f"  pair {i}: {desc}")

    write_pairs_file(pairs, args.pu, label, args.dry_run)

    if args.pairs_only:
        # Plot-run generation: check the state each selected pair needs is in place.
        missing = []
        for desc, _sn, _st, _bn, bt in pairs:
            state = state_dir_for(bt) / (Path(bt).name[:-5] + "__state.root")
            if not state.exists():
                missing.append(str(state))
        if missing:
            print(f"\n[WARN] {len(missing)} selected pair(s) have NO merged state file yet"
                  " — run compute (+ hadd) for them first:")
            for m in sorted(set(missing)):
                print(f"       {m}")
        else:
            print("All selected pairs have merged state files.")
        print("Plot with: cd ../analysis && root -b -l -q 'largeRJetPlot.C'")
        return

    # Compute submission: one job set per DISTINCT background tagger (state files are
    # shared across the signal samples of a configuration).
    seen, compute_jobs = set(), []
    for i, (_d, _sn, _st, _bn, bt) in enumerate(pairs):
        if bt not in seen:
            seen.add(bt)
            compute_jobs.append(i)
    print(f"\n{len(compute_jobs)} distinct background configuration(s) to compute"
          f" ({len(pairs)} pairs share them); {args.n_jobs} slice(s) each"
          f" = {len(compute_jobs) * args.n_jobs} jobs")
    if args.n_jobs > 1:
        print("[WARN] --n-jobs > 1 splits the background across jobs; each job then runs"
              " the rate-vs-eff\n       derivations on a partial background. Unvalidated —"
              " see ../analysis/largeRJetSplitPlan.md 5b.")

    log_dir = Path.home() / "condor_logs" / f"largeRJetCompute_{label}"
    # Snapshot the pair list beside the submit file and point the jobs at THAT copy, so a
    # later submission or plot selection cannot repoint queued jobs (see make_submit_file).
    pairs_snapshot = log_dir / f"largeRJetFilePairs_{label}.txt"
    sub_text = make_submit_file(compute_jobs, args.n_jobs, label, log_dir, pairs_snapshot)
    if args.dry_run:
        print(f"--- pairs snapshot would go to {pairs_snapshot} ---")
        print(f"--- submit file (dry run) ---\n{sub_text}")
        return
    log_dir.mkdir(parents=True, exist_ok=True)
    write_pairs_file(pairs, args.pu, label, False, dest=pairs_snapshot)
    sub_path = log_dir / f"largeRJetCompute_{label}.sub"
    sub_path.write_text(sub_text)
    subprocess.run(["condor_submit", str(sub_path)], check=True)
    # hadd_largeRJetState.sh merges one state directory per run (LRJ_STATE_DIR, default CalibJets)
    hadd_cmds = [f"LRJ_STATE_DIR={d} ./hadd_largeRJetState.sh --skip-existing"
                 for d in sorted({str(state_dir_for(pairs[i][4])) for i in compute_jobs})]
    print("\nMonitor: condor_watch_q\nThen:    " + "\n         ".join(hadd_cmds) +
          "\nThen:    python3 submit_largeRJetCompute.py --pairs-only --select ..."
          " && cd ../analysis && root -b -l -q 'largeRJetPlot.C'")


if __name__ == "__main__":
    main()
