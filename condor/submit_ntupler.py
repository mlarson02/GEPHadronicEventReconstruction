#!/usr/bin/env python3
"""
Generate and submit HERNTupler Condor jobs from GEP ntuple files (GEP-only inputs, no DAOD).

mc23 (13.6 TeV): --files-per-job GEP files (default 10, about 25k events) go into one output ntuple of
about 3 GB, so the per-job files are used directly downstream and never hadd'd. Bundle N holds grid job
numbers 10(N-1)+1 .. 10N, which does not change when a file list is remade.
mc21 (14 TeV): one job per GEP file, as before.

Outputs go to a local directory (--output-dir) or straight to the grid (--output-dataset, uploaded to
--rse by the job). A registered grid file cannot be overwritten: rerun failed jobs with --skip-existing,
and use a new dataset version for a new production.

Inputs come either from --gep-list, a text file of GEP-ntuple paths or root:// URLs (one per
line, written by make_gep_file_lists.sh from the grid replicas), or from --gep-dir, a local
directory of GEP ntuple *.root files. The 5-6 digit job number in each filename (_NNNNNN) is the
output file suffix. --daod-dir is accepted for old wrapper scripts but ignored.

Condor job event logs are written under ~/condor_logs/<label>/ (local filesystem,
required by the UChicago AF policy — Ceph /data is not allowed for log files).
Job stdout/stderr go to the same directory unless --log-dir is specified.

Usage examples:

  # Signal sample from its grid file list:
  python3 submit_ntupler.py --signal ggF_hh_bbbb --algo 4 \\
      --gep-list fileLists/PU200/ggF_HHbbbb.txt \\
      --output-dir /data/larsonma/GEPHadronicEventReconstruction/ntuples/ggF_HHbbbb_v4/

  # PU140 background JZ3 — PU140 list and --pu 140:
  python3 submit_ntupler.py \\
      --background --jz 3 --algo 4 --pu 140 \\
      --gep-list fileLists/PU140/QCD_Dijet_JZ3.txt \\
      --output-dir /data/larsonma/GEPHadronicEventReconstruction/ntuples_PU140/QCD_Dijet_JZ3_v4/

  # mc23 sample, ntuples uploaded to MWT2_UC_LOCALGROUPDISK (submit_all_ntupler.sh does this for all samples):
  python3 submit_ntupler.py --signal ZvvHbb --algo 4 \\
      --gep-list fileLists_mc23/PU200/ZvvHbb.txt \\
      --output-dataset user.mlarson.HERNTuple.ZvvHbb_v4.PU200.v47_1

  # Dry run — prints the .sub file without submitting:
  python3 submit_ntupler.py ... --dry-run
"""
from __future__ import annotations   # str | None on the system python 3.9

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

WRAPPER = Path(__file__).parent / "run_ntupler_job.sh"

SIGNAL_STRINGS = {
    "ggF_hh_bbbb",
    "ZvvHbb",
    "VBF_HHbbbb",
    "ttbar_allhad",
    "ttbar_semilep",
    "ttbar_dilep",
    "Zprime_ttbar_allhad_flatpT",
    # Displaced dark photon: mc21_14TeV.543785.MGPy8EG_A14NN23LO_HAHM_ZdZd4e_110_30_10ns.recon.AOD.e8557_s4422_r16130
    #"displaced_dark_photon",
    # Emerging jets: mc21_14TeV.801966.Py8EG_Zprime2EJs_Ld20_rho40_pi10_Zp1500_l50.recon.AOD.e8532_s4422_r16130
    #"emerging_jets",
    # Z -> mu mu: mc21_14TeV.601190.PhPy8EG_AZNLO_Zmumu.recon.AOD.e8557_s4422_r16130
    "Zmumu",
    # Stau-Stau LLP (10 ns): mc21_14TeV.516672.MGPy8EG_A14NNPDF23LO_StauStauLLP_500_0_10ns.recon.AOD.e8557_s4422_r16130
    "StauStauLLP_500_0_10ns",
    # VBF H -> ZZ -> 4nu: mc21_14TeV.602765.PhPy8EG_A14NN23LO_13p6_VBFH_m125_ZZ4nu_Filt_MET75.recon.AOD.e8557_s4422_r16130
    "VBF_H_ZZ4nu",
    # ggH -> SUEP (fully hadronic, m_D = T_D = 3 GeV): mc21_14TeV.802552.Py8_HtoSUEP_ggH_fullhad_125_3p00_3p00_noFilter.recon.AOD.e8582_s4422_r16130
    "SUEP_ggH_fullhad_125_3p00_3p00",
}
# mc23 only: inputs are listed in mc23_dataset() of pathena_submit.sh, output names in HERNTupler.C makeOutputFileNameMC23
MC23_SIGNAL_STRINGS = SIGNAL_STRINGS | {
    "ggH_yy", "HH_bbyy", "HH_bbtt", "Zee", "Wenu_jets",
    "displaced_dark_photon", "GG_rpv_UDB_200_squarks",
    "emerging_jets", "emerging_jets_Ld20_Zp600_l50", "emerging_jets_Ld10_Zp600_l5",
    "ggH250_tautau_hadhad", "SVJ_leptonic_rinv3_750", "SVJ_leptonic_rinv7_750",
}

# GEP files per job and disk request [KiB] per campaign (mc23: ~3 GB output on worker scratch before the upload)
FILES_PER_JOB = {"mc21": 1, "mc23": 10}
REQUEST_DISK  = {"mc21": 2048, "mc23": 8 * 1024 * 1024}

DID_SCOPE = "user.mlarson"

_JOB_NUM_RE = re.compile(r'\.?_([\d]{5,6})\.')


def extract_job_num(path: str) -> str | None:
    m = _JOB_NUM_RE.search(Path(path).name)
    return m.group(1) if m else None


def read_gep_list(list_path: str) -> list[str]:
    """Return the GEP ntuple paths / root:// URLs in a list file (blank lines and # comments skipped)."""
    with open(list_path) as fh:
        return [ln.strip() for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]


def find_gep_files(gep_dir: str) -> dict[str, str]:
    """Return {job_num: filepath} for ntuple *.root files in gep_dir.
    Files without a job number are stored under key ''.
    """
    result: dict[str, str] = {}
    for p in Path(gep_dir).iterdir():
        if not p.is_file():
            continue
        if not p.name.endswith(".root"):
            continue
        num = extract_job_num(str(p))
        key = num if num is not None else ""
        result[key] = str(p)
    return result


def bundle_gep_files(gep_files: list[str], files_per_job: int) -> dict[str, list[str]]:
    """{output number: [GEP files]}, by grid job number (position in the list for files without one)."""
    numbered: dict[str, str] = {}
    for idx, gep_path in enumerate(gep_files):
        num = extract_job_num(gep_path) or f"{idx:06d}"
        if num in numbered:
            sys.exit(f"[error] duplicate job number _{num} ({Path(gep_path).name}): mixed productions in one list?")
        numbered[num] = gep_path
    if files_per_job == 1:
        return {num: [path] for num, path in numbered.items()}
    bundles: dict[str, list[str]] = {}
    for num in sorted(numbered, key=int):
        bundles.setdefault(f"{(int(num) - 1) // files_per_job + 1:06d}", []).append(numbered[num])
    return bundles


def existing_numbers(args: argparse.Namespace) -> set[str]:
    """Output numbers already produced: files in --output-dir, or registered in --output-dataset."""
    if args.output_dir:
        names = [p.name for p in Path(args.output_dir).glob("*.root")]
    else:
        did = f"{DID_SCOPE}:{args.output_dataset}"
        res = subprocess.run(["rucio", "list-files", "--csv", did], capture_output=True, text=True)
        if res.returncode != 0 and "not found" not in (res.stdout + res.stderr).lower():
            sys.exit(f"[error] rucio list-files {did} failed (rucio set up, proxy valid?):\n{res.stderr}")
        names = [line.split(",")[0] for line in res.stdout.splitlines()]
    return {m.group(1) for n in names if (m := re.search(r"_(\d{6})\.root$", n))}


def make_submit_file(jobs: list[dict], wrapper: str, label: str,
                     itemdata_path: str) -> tuple[str, str]:
    """Return (submit_text, itemdata_text).

    Fixed arguments (same for all jobs) go in the submit header.
    Only the per-file parts (GEP, SUFFIX, LOG, OUT, ERR) go in the
    comma-separated itemdata file — none of those values contain spaces or
    commas, so Condor parses them correctly.

    Background jobs pass "BACKGROUND" as signal_string since the empty-string
    token would shift all positional bash arguments.
    """
    j0 = jobs[0]
    sig_str = j0['signal_string'] if j0['signal_string'] else "BACKGROUND"
    fixed_args = (f"{j0['signal_bool']} {sig_str} {j0['algo_version']} "
                  f"{j0['jz_slice']} {j0['special_jz0']} {j0['output_dir']}")
    # pileup is fixed for the whole submission; it is the trailing ($10) argument.
    pileup = j0['pileup']
    write_cells = j0['write_cells']
    campaign = j0['campaign']
    # "local" = output_dir is a directory; otherwise it is the grid dataset uploaded to this RSE
    rse = j0['rse']

    submit_lines = [
        f"# Auto-generated by submit_ntupler.py for: {label}",
        "",
        f"executable            = {wrapper}",
        "universe              = vanilla",
        "request_cpus          = 1",
        "request_memory        = 4096",
        f"request_disk          = {REQUEST_DISK[campaign]}",
        '+queue                = "short"',
        "use_x509userproxy     = true",
        "x509userproxy         = /home/larsonma/x509proxy",
        *(["max_retries           = 2"] if campaign == "mc23" else []),   # failed reads and uploads are worth another try
        "getenv                = false",
        "",
        f"arguments = {fixed_args} $(GEP) $(SUFFIX) {pileup} {write_cells} {campaign} {rse}",
        "log       = $(LOG)",
        "output    = $(OUT)",
        "error     = $(ERR)",
        "",
        f"queue GEP, SUFFIX, LOG, OUT, ERR from {itemdata_path}",
    ]

    data_lines = []
    for j in jobs:
        data_lines.append(
            f"{j['gep_file']}, {j['file_suffix']}, "
            f"{j['log']}, {j['stdout']}, {j['stderr']}"
        )

    return "\n".join(submit_lines), "\n".join(data_lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--signal", metavar="STR",
                       help="Signal sample key (e.g. ggF_hh_bbbb_resim)")
    group.add_argument("--background", action="store_true",
                       help="Process as QCD dijet background")

    parser.add_argument("--jz", type=int, default=3, metavar="N",
                        help="JZ slice (0-9) when using --background (default: 3)")
    parser.add_argument("--special-jz0", action="store_true",
                        help="specialJZ0=true: the noHSTP JZ0 background variant")
    parser.add_argument("--algo", type=int, required=True, choices=[2, 3, 4], metavar="VERSION",
                        help="Algorithm version (2 or 3)")
    parser.add_argument("--pu", type=int, default=200, choices=[0, 140, 200], metavar="PILEUP",
                        help="Pileup scenario; selects the reweighting constants in HERNTupler "
                             "(default: 200). Point --gep-list/--gep-dir/--output-dir at the "
                             "PU140 inputs when using --pu 140. --pu 0 (submit_ttbar_semilep_only.sh) "
                             "only tags the label; HERNTupler falls back to the PU200 constants/name.")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--gep-list", metavar="FILE",
                        help="Text file of GEP ntuple paths or root:// URLs, one per line "
                             "(make_gep_file_lists.sh)")
    inputs.add_argument("--gep-dir", metavar="DIR",
                        help="Local directory containing GEP ntuple *.root files")
    parser.add_argument("--daod-dir", metavar="DIR",
                        help="Ignored (GEP-only inputs); kept so old wrapper scripts still run")
    outputs = parser.add_mutually_exclusive_group(required=True)
    outputs.add_argument("--output-dir", metavar="DIR",
                         help="Local output directory for per-job ntuple ROOT files")
    outputs.add_argument("--output-dataset", metavar="DATASET",
                         help="Grid dataset (user.mlarson.<...>.<version>) each job uploads its ntuple to")
    parser.add_argument("--rse", default="MWT2_UC_LOCALGROUPDISK",
                        help="Destination of --output-dataset (default: MWT2_UC_LOCALGROUPDISK)")
    parser.add_argument("--campaign", choices=["mc21", "mc23"],
                        help="Output names and dijet normalization in HERNTupler "
                             "(default: mc23 if the input path contains 'mc23', else mc21)")
    parser.add_argument("--files-per-job", type=int, default=0, metavar="N",
                        help="GEP files merged into one output ntuple (default: 10 for mc23, 1 for mc21)")
    parser.add_argument("--skip-existing", action="store_true",
                        help="Only submit outputs that are not in --output-dir / --output-dataset yet "
                             "(the dataset check needs rucio set up in this shell)")
    parser.add_argument("--log-dir", metavar="DIR",
                        help="Condor log/out/err directory (default: ~/condor_logs/<label>)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print the .sub file but do not submit")
    parser.add_argument("--max-jobs", type=int, default=0, metavar="N",
                        help="Limit to first N jobs (0 = no limit, useful for testing)")
    parser.add_argument("--write-cells", action="store_true",
                        help="Copy the GEP ntuple per-cell branches (GEPCells, OfflineCells) into "
                             "gepCellsTree/offlineCellsTree. Needs a GEP ntuple made with --cellsInfo 1.")
    args = parser.parse_args()

    # mc23 inputs are recognized by their list directory (fileLists_mc23/) unless --campaign says otherwise
    campaign = args.campaign or ("mc23" if "mc23" in (args.gep_list or args.gep_dir) else "mc21")
    files_per_job = args.files_per_job or FILES_PER_JOB[campaign]

    if args.output_dataset and (campaign != "mc23" or not args.output_dataset.startswith(f"{DID_SCOPE}.")):
        parser.error(f"--output-dataset needs mc23 inputs and a name starting with '{DID_SCOPE}.'")

    valid_signals = MC23_SIGNAL_STRINGS if campaign == "mc23" else SIGNAL_STRINGS
    if args.signal and args.signal not in valid_signals:
        parser.error(f"unknown {campaign} signal string '{args.signal}'\n  valid: {sorted(valid_signals)}")

    signal_bool   = 0 if args.background else 1
    signal_string = "" if args.background else args.signal
    jz_slice      = args.jz
    special_jz0   = 1 if args.special_jz0 else 0

    if args.output_dataset:
        output_dir, rse = args.output_dataset, args.rse
    else:
        output_dir, rse = os.path.abspath(args.output_dir), "local"
        os.makedirs(output_dir, exist_ok=True)

    if args.background:
        label = f"background_JZ{jz_slice}_v{args.algo}"
        if args.special_jz0:
            label += "_noHSTP"
    else:
        label = f"{args.signal}_v{args.algo}"
    if campaign == "mc23":
        label += "_mc23"
    # Tag non-default pileup so PU140 logs/itemdata/sub files don't collide with PU200.
    if args.pu != 200:
        label += f"_PU{args.pu}"
    if args.write_cells:
        label += "_cells"

    # Condor job event logs MUST be on a local filesystem (not Ceph /data).
    if args.log_dir:
        log_dir = os.path.abspath(args.log_dir)
    else:
        log_dir = str(Path.home() / "condor_logs" / label)
    os.makedirs(log_dir, exist_ok=True)

    if args.daod_dir:
        print(f"[note] --daod-dir ignored (GEP-only inputs): {args.daod_dir}")

    # GEP ntuple inputs: one job per file
    if args.gep_list is not None and not args.gep_list:
        sys.exit("[error] --gep-list is empty (missing file list?)")
    if args.gep_list:
        gep_files = read_gep_list(args.gep_list)
        if not gep_files:
            sys.exit(f"[error] no GEP files listed in: {args.gep_list}")
    else:
        gep_files = sorted(find_gep_files(args.gep_dir).values())
        if not gep_files:
            sys.exit(f"[error] no GEP*.root files found in: {args.gep_dir}")
    bundles = bundle_gep_files(gep_files, files_per_job)
    print(f"Found {len(gep_files)} GEP file(s) -> {len(bundles)} {campaign} output(s) in {output_dir}")
    if args.skip_existing:
        done = existing_numbers(args) & bundles.keys()
        bundles = {num: paths for num, paths in bundles.items() if num not in done}
        print(f"Skipping {len(done)} existing output(s), {len(bundles)} left")
        if not bundles:
            return

    jobs: list[dict] = []
    for num, gep_paths in bundles.items():
        safe = f"{label}_{num}"
        jobs.append({
            "signal_bool":   signal_bool,
            "signal_string": signal_string,
            "algo_version":  args.algo,
            "jz_slice":      jz_slice,
            "special_jz0":   special_jz0,
            "output_dir":    output_dir,
            "pileup":        args.pu,
            "write_cells":   1 if args.write_cells else 0,
            "campaign":      campaign,
            "rse":           rse,
            "gep_file":      ";".join(gep_paths),   # split again by the wrapper
            "file_suffix":   f"_{num}",
            "log":    os.path.join(log_dir, f"{safe}.log"),
            "stdout": os.path.join(log_dir, f"{safe}.out"),
            "stderr": os.path.join(log_dir, f"{safe}.err"),
        })

    if not jobs:
        sys.exit("[error] no jobs to submit")

    if args.max_jobs > 0:
        jobs = jobs[:args.max_jobs]
        print(f"Limiting to first {args.max_jobs} job(s) (--max-jobs)")

    # Write submit file + itemdata file
    itemdata_path = os.path.join(log_dir, f"ntupler_{label}.dat")
    submit_text, itemdata_text = make_submit_file(jobs, str(WRAPPER), label, itemdata_path)

    sub_path = os.path.join(log_dir, f"ntupler_{label}.sub")
    with open(sub_path, "w") as fh:
        fh.write(submit_text)
    with open(itemdata_path, "w") as fh:
        fh.write(itemdata_text)
    print(f"\nWrote submit file ({len(jobs)} job(s)): {sub_path}")
    print(f"Log directory: {log_dir}")

    if args.dry_run:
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
