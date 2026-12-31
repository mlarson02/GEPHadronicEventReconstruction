// Sum of event weights per JZ slice for the QCD_Dijet GEP ntuples (GEP-only workflow).
//
// Reads the grid file lists written by condor/make_gep_file_lists.sh
// (fileLists_mc23/PU<pileup>/QCD_Dijet_JZ<n>.txt, root:// URLs on MWT2_UC_LOCALGROUPDISK), so the sum
// runs over exactly the files HERNTupler is submitted on. Only the `weight` branch is read.
// Needs a valid grid proxy for the root:// files.
//
// Run with:
//   lsetup root            # if not already set up
//   root -l -b -q 'getSumOfWeights.C(200)'
//   root -l -b -q 'getSumOfWeights.C(140)'
//   (mc21 samples: pass ".../condor/fileLists" as the second argument)
//
// Output: sumOfWeights[_mc23]_PU<pileup>.txt -> "JZ<n> <sumOfWeights> <nFiles>" per line, plus the
// sumOfEventWeightsByJZSlice[_mc23][_PU140] array to paste into HERNTupler.C.
// DAOD-era version (local glob over any version): cachedScripts/getSumOfWeights_DAODera_20261126.C
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

void getSumOfWeights(int pileup = 200,
                     TString listDir = "/home/larsonma/GEPHadronicEventReconstruction/condor/fileLists_mc23") {
    const char* campaign = listDir.Contains("mc23") ? "_mc23" : "";
    std::ofstream out(TString::Format("sumOfWeights%s_PU%d.txt", campaign, pileup).Data());
    std::vector<double> sums(10, 0.0);
    int nUnreadable = 0;

    for (int jz = 0; jz < 10; ++jz) {
        const TString listPath = TString::Format("%s/PU%d/QCD_Dijet_JZ%d.txt", listDir.Data(), pileup, jz);
        std::vector<TString> files;
        {
            std::ifstream list(listPath.Data());
            std::string line;
            while (std::getline(list, line)) {
                if (!line.empty() && line[0] != '#') files.emplace_back(line.c_str());
            }
        }
        if (files.empty()) {
            std::cout << "JZ" << jz << ": no files in " << listPath << std::endl;
            out << "JZ" << jz << " 0.0 0\n";
            continue;
        }

        double thisSum = 0.0;
        Long64_t nEntries = 0;
        // Loop file-by-file so the temporary weight array (TTree::Draw) only ever
        // holds one file's worth of entries -> fast and bounded memory.
        for (const TString& fname : files) {
            TFile* f = TFile::Open(fname);
            if (!f || f->IsZombie()) {
                std::cerr << "  WARNING: could not open " << fname << std::endl;
                if (f) f->Close();
                ++nUnreadable;
                continue;
            }

            TTree* t = dynamic_cast<TTree*>(f->Get("ntuple"));
            if (!t) {
                std::cerr << "  WARNING: no 'ntuple' tree in " << fname << std::endl;
                f->Close();
                ++nUnreadable;
                continue;
            }

            Long64_t ne = t->GetEntries();
            nEntries += ne;

            if (ne > 0) {
                t->SetBranchStatus("*", 0);
                t->SetBranchStatus("weight", 1);
                t->SetEstimate(ne + 1);                       // hold all values
                Long64_t n = t->Draw("weight", "", "goff");   // eval only `weight`
                const double* v = t->GetV1();
                for (Long64_t i = 0; i < n; ++i) thisSum += v[i];
            }

            f->Close();
        }

        sums[jz] = thisSum;
        out << "JZ" << jz << " " << thisSum << " " << files.size() << "\n";
        out.flush();  // write incrementally so progress is visible mid-run
        std::cout << "JZ" << jz << ": " << files.size() << " files, " << nEntries
                  << " entries, Sum of Weights = " << thisSum << std::endl;
    }
    out.close();

    if (nUnreadable > 0)
        std::cerr << "\nWARNING: " << nUnreadable << " file(s) could not be read; these sums are NOT"
                  << " complete. Rerun before pasting them into HERNTupler.C.\n";

    // Ready to paste into HERNTupler.C
    std::cout << "\nconst double sumOfEventWeightsByJZSlice" << campaign << (pileup == 140 ? "_PU140" : "")
              << "[nJZSlices] = {";
    for (int jz = 0; jz < 10; ++jz)
        std::cout << sums[jz] << (jz < 9 ? ",  // JZ" : "}; // JZ") << jz << (jz < 9 ? "\n    " : "\n");
}
