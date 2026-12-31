"""Sum of event weights per JZ slice for the QCD_Dijet GEP ntuples (GEP-only workflow).

Python twin of getSumOfWeights.C (which is much faster): reads the grid file lists written by
condor/make_gep_file_lists.sh, fileLists/PU<pileup>/QCD_Dijet_JZ<n>.txt.
    python getSumOfWeights.py [200|140]
DAOD-era version (local glob over any version): cachedScripts/getSumOfWeights_DAODera_20261126.py
"""
import sys

import ROOT

pileup = int(sys.argv[1]) if len(sys.argv) > 1 else 200
listDir = "/home/larsonma/GEPHadronicEventReconstruction/condor/fileLists"

with open(f"sumOfWeights_PU{pileup}.txt", "w") as out:
    for jz in range(10):
        listPath = f"{listDir}/PU{pileup}/QCD_Dijet_JZ{jz}.txt"
        try:
            with open(listPath) as fh:
                files = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
        except FileNotFoundError:
            files = []

        if not files:
            print(f"JZ{jz}: no files in {listPath}")
            out.write(f"JZ{jz} 0.0 0\n")
            continue

        tree = ROOT.TChain("ntuple")
        for file in files:
            tree.Add(file)

        this_sum = 0.0
        nEntries = tree.GetEntries()
        for i in range(nEntries):
            tree.GetEntry(i)
            this_sum += tree.weight

        out.write(f"JZ{jz} {this_sum} {len(files)}\n")
        print(f"JZ{jz}: {len(files)} files, {nEntries} entries, Sum of Weights = {this_sum}")
