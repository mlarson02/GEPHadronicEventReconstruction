// Without this, loading two macros that both include this header into one ROOT session
// (e.g. makeMETEventDisplays.C while a previously compiled metAnalysisAndRates_C.so is
// auto-loaded) pulls it into the same translation unit twice and every struct and free
// function below is reported as a redefinition.
#pragma once

#include <iostream>
#include <chrono>
#include <fstream>
#include <sstream>
#include <bitset>
#include <array>
#include <iomanip>
#include <cstdio>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <map>
#include "TF1.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TSystem.h"
#include "THStack.h"
#include "TStyle.h"
#include "ROOT/RDataFrame.hxx" 
#include "TEllipse.h"
#include "TLatex.h"
#include "TProfile.h"
#include "TLine.h"
#include "TLegendEntry.h"
#include "TPaveText.h"
#include <regex>
#include <cmath>
#include <TMath.h>
#include <unordered_map>
#include <utility>
//#include "../algorithm/constants.h"

#include <TColor.h>

struct FileInfo {
    std::string inputObjectType;
    std::string seedObjectType;
    std::string rMergeValue;

    double jetRadiusSquared = 0.0;
    double subjetEtThreshold = 25.0;
    bool useSoftKiller = false;

    // Pileup suppression applied to the input objects, exactly as makeOutputFileName writes
    // it: "EtaSK", "SK" or "NoSK". Empty when the name carries no recognisable tag.
    // Separate from useSoftKiller, which is a two-state flag and cannot tell EtaSK apart.
    std::string puSuppression;
    // E_T threshold [GeV] applied to the INPUT towers, from the _T<n> tag that follows the
    // PU-suppression tag. Negative means the name predates that tag, so nothing is known and
    // legends leave it out rather than claiming 0.
    double inputTowerEtThreshold = -1.0;
};

std::string getSampleTag(const std::string& path) {
    std::regex re("(?:mc21_14TeV|mc23_13p6TeV)_(.+?)_e[0-9]+");
    std::smatch match;
    if (std::regex_search(path, match, re)) {
        return match[1];
    }
    return "";
}

// Center-of-mass energy [TeV] on the ATLAS label info line, from the campaign in an input path
std::string sqrt_s_label_ = "14";
void SetSqrtSFromPath(const std::string& path) {
    sqrt_s_label_ = path.find("mc23_13p6TeV") != std::string::npos ? "13.6" : "14";
}

std::string getProductionMode(const std::string& path) {
    std::string tag = getSampleTag(path);
    std::cout << "tag: " << tag << "\n";

    if (tag.find("vbf_novhh_cvv0") != std::string::npos) {
        return "VBF";
    }
    else if(tag.find("vbf_novhh_cvv1") != std::string::npos){
      return "VBF_SM";
    }
    else if (tag.find("flatpT_Zprime_tthad") != std::string::npos) {
        return "Zprime_tthad";
    }
    else if (tag.find("HHbbbb_HLLHC") != std::string::npos) {
        return "ggF";
    }
    else if (tag.find("ZvvH125_bb") != std::string::npos) {
        return "ZvvHbb";
    }
    else if (tag.find("ttbar_hdamp258p75_allhad") != std::string::npos) {
        return "ttbar_had";
    }
    else {
        return "null";
    }
}

FileInfo ParseFileName(const std::string& path)
{
    FileInfo info;

    const std::string rMergeTag   = "_rMerge_";
    const std::string ioTag       = "_IO_";
    const std::string seedTag     = "_Seed_";
    const std::string r2Tag       = "_R2_";
    const std::string subjetEtTag = "_subjetEt";

    const std::string ext1        = ".root";
    const std::string ext2        = "_v3.root";

    // ----------------------------
    // Find tags
    // ----------------------------
    const size_t posRMerge   = path.find(rMergeTag);
    const size_t posIO       = path.find(ioTag);
    const size_t posSeed     = path.find(seedTag);
    const size_t posR2       = path.find(r2Tag);
    const size_t posSubjetEt = path.find(subjetEtTag);

    if (posIO == std::string::npos || posSeed == std::string::npos || posSeed <= posIO) {
        std::cerr << "⚠️ ParseFileName: could not find expected IO/Seed tags in: " << path << "\n";
        return info;
    }

    // ----------------------------
    // Extract rMergeValue
    // ----------------------------
    if (posRMerge != std::string::npos) {
        size_t startR = posRMerge + rMergeTag.size();
        size_t endR = path.find('_', startR);
        if (endR == std::string::npos)
            endR = path.size();
        info.rMergeValue = path.substr(startR, endR - startR);
    }

    // ----------------------------
    // Extract jetRadiusSquared (value between _R2_ and _IO_)
    // ----------------------------
    if (posR2 != std::string::npos && posIO != std::string::npos && posR2 < posIO) {
        size_t startR2 = posR2 + r2Tag.size();
        size_t endR2 = posIO;

        std::string r2String = path.substr(startR2, endR2 - startR2);

        try {
            info.jetRadiusSquared = std::stod(r2String);
        } catch (...) {
            std::cerr << "⚠️ Failed to parse R2 value '" << r2String << "' as double\n";
        }
    }

    // ----------------------------
    // Extract inputObjectType from IO tag
    // ----------------------------
    {
        const size_t startInput = posIO + ioTag.size();
        const size_t lenInput   = posSeed - startInput;
        std::string rawIO = path.substr(startInput, lenInput);
        if(rawIO == "gepWTAConeCellsTowersJets" || rawIO == "gepWTAConeCellsTowersSKJets" || rawIO == "gepWTAConeCellsTowersSKJets_SK" ) {
            info.inputObjectType = "ConeJets";
        } else if(rawIO == "gepCellsTowers" || rawIO == "gepCellsTowersSK") {
            info.inputObjectType = "Towers";
        }
    }

    // ----------------------------
    // Extract seedObjectType and useSoftKiller
    // (_SK in seed name = SoftKiller on; _NoSK = off)
    // ----------------------------
    {
        size_t startSeed = posSeed + seedTag.size();

        size_t endSeed = std::string::npos;
        // Prefer _subjetEt as end boundary (cleaner delimiter); fall back to .root
        if (posSubjetEt != std::string::npos && posSubjetEt > startSeed) {
            endSeed = posSubjetEt;
        } else {
            size_t end1 = path.find(ext1, startSeed);
            size_t end2 = path.find(ext2, startSeed);
            if (end1 != std::string::npos && end2 != std::string::npos)
                endSeed = std::min(end1, end2);
            else if (end1 != std::string::npos)
                endSeed = end1;
            else if (end2 != std::string::npos)
                endSeed = end2;
            else
                endSeed = path.size();
        }

        std::string rawSeed = path.substr(startSeed, endSeed - startSeed);

        const bool hasNoSK = rawSeed.find("_NoSK") != std::string::npos;
        const bool hasSK   = rawSeed.find("_SK")   != std::string::npos;
        info.useSoftKiller = hasSK && !hasNoSK;

        // Which of the three suppressions was run. Order matters: "_EtaSK" and "_NoSK" both
        // end in "SK", so they have to be tested before plain "_SK".
        if      (rawSeed.find("_EtaSK") != std::string::npos) info.puSuppression = "EtaSK";
        else if (hasNoSK)                                     info.puSuppression = "NoSK";
        else if (hasSK)                                       info.puSuppression = "SK";

        // Input-tower E_T cut, written as _T<n> right after the suppression tag.
        {
            std::smatch mT;
            if (std::regex_search(rawSeed, mT, std::regex("_T(\\d+)$|_T(\\d+)_"))) {
                const std::string digits = mT[1].matched ? mT[1].str() : mT[2].str();
                try {
                    info.inputTowerEtThreshold = std::stod(digits);
                } catch (...) {
                    std::cerr << "⚠️ Failed to parse input tower E_T threshold '" << digits << "'\n";
                }
            }
        }

        if (rawSeed.find("gepWTAConeCellsTowersJets") != std::string::npos)
            info.seedObjectType = "ConeJet";
        else if (rawSeed.find("gFEXSRJ") != std::string::npos)
            info.seedObjectType = "gFEX";
        else if (rawSeed.find("jFEXSRJ") != std::string::npos)
            info.seedObjectType = "jFEX";
        else
            info.seedObjectType = rawSeed;
    }

    // ----------------------------
    // Extract subjetEtThreshold from _subjetEt<N>GeV
    // ----------------------------
    if (posSubjetEt != std::string::npos) {
        size_t startEt = posSubjetEt + subjetEtTag.size();
        size_t endEt   = path.find("GeV", startEt);
        if (endEt != std::string::npos) {
            std::string etStr = path.substr(startEt, endEt - startEt);
            try {
                info.subjetEtThreshold = std::stod(etStr);
            } catch (...) {
                std::cerr << "⚠️ Failed to parse subjetEt value '" << etStr << "' as double\n";
            }
        }
    }

    return info;
}

// Set false to print the bare seed name in legends, with no subjet E_T suffix. Only
// worth turning on when the overlaid files differ in subjet E_T threshold.
const bool label_subjet_et_threshold_in_legends_ = true;

// Seed text for plot legends: the seed name plus the subjet E_T threshold it was run
// with, e.g. "jFEX, 35 GeV". Kept to a bare ", <N> GeV" suffix so the legends still
// fit when several subjet E_T scan points are overlaid.
std::string SeedLegendLabel(const FileInfo& info) {
    if(!label_subjet_et_threshold_in_legends_) return info.seedObjectType;
    return info.seedObjectType + Form(", %g GeV", info.subjetEtThreshold);
}

std::string SeedLegendLabel(const std::string& path) {
    return SeedLegendLabel(ParseFileName(path));
}

// Physics-process text for the top-right corner of a plot, e.g. "hh#rightarrow4b [ggF]".
// Taken from the file path so a per-file plot can label itself without the caller having to
// carry the sample around. Same mapping as the per-file legend block in
// largeRJetAnalysisCore.h (legLabelSig_SampleInfoOnly) — add new samples to both.
std::string ProcessLegendLabel(const std::string& path) {
    const std::string mode = getProductionMode(path);
    if(mode == "VBF")          return "hh#rightarrow4b [VBF, c_{vv} = 0]";
    if(mode == "VBF_SM")       return "hh#rightarrow4b [VBF, c_{vv} = 1]";
    if(mode == "ggF")          return "hh#rightarrow4b [ggF]";
    if(mode == "Zprime_tthad") return "Z' #rightarrow t#bar{t} [had]";
    if(mode == "ZvvHbb")       return "Z #rightarrow #nu#bar{#nu}, H #rightarrow b#bar{b}";
    if(mode == "ttbar_had")    return "t#bar{t} [had]";
    return "";   // unrecognized sample: no label beats a wrong one
}


double clamp200(double input){
  return std::min(input, 199.9);
}



// Return the point with the **largest efficiency (x)**
// among all points with rate y <= maxRateHz.
// If no point satisfies y <= maxRateHz, fall back to the point
// with y closest to maxRateHz (using log distance).
std::pair<double,double>
FindBestPointBelowRate(const TGraph *g, double maxRateHz)
{
    int n = g->GetN();
    const double *x = g->GetX();
    const double *y = g->GetY();

    double bestX = -1.0;
    double bestY =  0.0;

    // 1) Primary: best efficiency with y <= maxRateHz
    for (int i = 0; i < n; ++i) {
        if (y[i] <= maxRateHz && x[i] > bestX) {
            bestX = x[i];
            bestY = y[i];
        }
    }

    if (bestX >= 0.0) {
        return {bestX, bestY};
    }

    // 2) Fallback: if nothing is below the threshold,
    // choose the point closest in log(y) to maxRateHz.
    double bestDiff = 1e99;
    for (int i = 0; i < n; ++i) {
        double diff = std::fabs(std::log10(y[i]) - std::log10(maxRateHz));
        if (diff < bestDiff || (diff == bestDiff && x[i] > bestX)) {
            bestDiff = diff;
            bestX    = x[i];
            bestY    = y[i];
        }
    }
    return {bestX, bestY};
}



// ---------- Data container for one event ----------
struct EventDisplayInputs {
  TH2* heatmap = nullptr;  // e.g. sigTopo422Highest128SeedPositionsEvX
  std::vector<std::pair<double,double>> jFexSeeds;        // red, dashed
  std::vector<std::pair<double,double>> additionalSRJs;   // azure, dashed
  std::vector<std::pair<double,double>> newSeeds;         // green, solid
  std::vector<double>                  newSeedsEt;         // same size as newSeeds (for labels)
  TString outFile;                                         // output path
};

// Helper to create a TH2 with variable (or uniform) binning from the axes
static TH2F* MakeTH2Like(const char* name, const char* title,
                         const TAxis* axX, const TAxis* axY)
{
  const TArrayD& bx = *axX->GetXbins();
  const TArrayD& by = *axY->GetXbins();

  if (bx.GetSize() > 0 && by.GetSize() > 0)
    return new TH2F(name, title,
                    axX->GetNbins(), bx.GetArray(),
                    axY->GetNbins(), by.GetArray());
  if (bx.GetSize() > 0)
    return new TH2F(name, title,
                    axX->GetNbins(), bx.GetArray(),
                    axY->GetNbins(), axY->GetXmin(), axY->GetXmax());
  if (by.GetSize() > 0)
    return new TH2F(name, title,
                    axX->GetNbins(), axX->GetXmin(), axX->GetXmax(),
                    axY->GetNbins(), by.GetArray());
  return new TH2F(name, title,
                  axX->GetNbins(), axX->GetXmin(), axX->GetXmax(),
                  axY->GetNbins(), axY->GetXmin(), axY->GetXmax());
}



// Structure to store histograms used to generate background rate vs. signal efficiency plots
struct RateEffOut {
  TH1* hEff_vsThr;   // efficiency vs threshold (optional)
  TH1* hRate_vsThr;  // rate vs threshold in Hz (optional)
  TGraph* gRate_vsEff; // main output: y(rate) vs x(eff)
};

struct RateEff2DOut {
  TH2* hEff_vsThr_vsR;   // Signal efficiency surface vs (ET threshold, Rmax)
  TH2* hRate_vsThr_vsR;  // Background rate surface vs (ET threshold, Rmax)
  TGraphErrors* gRate_vsEff_all; // All (eff,rate) points from the 2D scan
};

// -----------------------------------------------------------------------------
// MakeRateVsEff_ScanRMax_AllowZeroR
//
// Like MakeRateVsEff_ScanRMax, but implements the logic:
//
//   pass if  (E_T > threshold) AND ( R < Rmax  OR  R == 0 )
//
// i.e. events with R == 0 are *only* subject to the E_T cut, not the R cut.
//
// Assumes the first R-bin (jb = 1) corresponds to R == 0 (or contains all R=0
// entries). If that's not strictly true, adjust the "zero bin" logic below.
// -----------------------------------------------------------------------------
RateEff2DOut MakeRateVsEff_ScanRMax_AllowZeroR(TH1* hSigEt, TH1* hBkgEt,
                                               TH1* hSigR,  TH1* hBkgR)
{
  // ---- (1) Cumulative along ET: pass if ET > threshold (HIGH -> LOW)
  auto* hSigCumEt = hSigEt->GetCumulative(/*forward=*/false,
                            (std::string(hSigEt->GetName())+"_cumul").c_str());
  auto* hBkgCumEt = hBkgEt->GetCumulative(/*forward=*/false,
                            (std::string(hBkgEt->GetName())+"_cumul").c_str());

  const int nbEt = hSigEt->GetNbinsX();
  const double totalSigEt = hSigEt->Integral(1, nbEt);

  std::vector<double> effEt(nbEt+1, 0.0), rateEt(nbEt+1, 0.0), errEt(nbEt+1, 0.0);
  for (int ib=1; ib<=nbEt; ++ib) {
    effEt[ib]  = (totalSigEt>0 ? hSigCumEt->GetBinContent(ib)/totalSigEt : 0.0);
    rateEt[ib] = hBkgCumEt->GetBinContent(ib);    // already in Hz if weighted
    errEt[ib]  = hBkgCumEt->GetBinError(ib);
  }

  // ---- (2) Cumulative along R, with special treatment for R == 0
  //
  // Logic at event level:
  //   pass if ET>thr AND [ (R == 0) OR (0 < R < Rmax) ]
  //
  // With factorization, the ET part is effEt[ib] / rateEt[ib].
  // The R part becomes:
  //
  //   fracSigR(jb) = f0_sig + (1 - f0_sig) * gSig(jb),
  //
  // where
  //   f0_sig = fraction of signal events with R == 0,
  //   gSig(jb) = fraction of *non-zero-R* events with R < Rmax(jb).
  //
  // Same for background.

  auto* hSigCumR_lo = hSigR->GetCumulative(/*forward=*/true,
                            (std::string(hSigR->GetName())+"_cumul_lo").c_str());
  auto* hBkgCumR_lo = hBkgR->GetCumulative(/*forward=*/true,
                            (std::string(hBkgR->GetName())+"_cumul_lo").c_str());

  const int nbR = hSigR->GetNbinsX();
  const double totalSigR = hSigR->Integral(1, nbR);
  const double totalBkgR = hBkgR->Integral(1, nbR); // Hz if weighted

  std::vector<double> fracSigR(nbR+1, 0.0);
  std::vector<double> fracBkgR(nbR+1, 0.0);

  if (totalSigR <= 0.0 || totalBkgR <= 0.0) {
    // Degenerate case: fall back to ET-only (no R cut at all)
    for (int jb=1; jb<=nbR; ++jb) {
      fracSigR[jb] = 1.0;
      fracBkgR[jb] = 1.0;
    }
  } else {
    // Assume bin 1 is the "R == 0" bin
    const int zeroBin = 1;

    const double sigR0 = hSigR->GetBinContent(zeroBin);
    const double bkgR0 = hBkgR->GetBinContent(zeroBin);

    const double f0_sig   = sigR0 / totalSigR;
    const double f0_bkg   = bkgR0 / totalBkgR;
    const double sigPos   = totalSigR - sigR0;  // R > 0
    const double bkgPos   = totalBkgR - bkgR0;  // R > 0

    for (int jb=1; jb<=nbR; ++jb) {
      const double cumSig = hSigCumR_lo->GetBinContent(jb); // includes zero bin
      const double cumBkg = hBkgCumR_lo->GetBinContent(jb);

      // Non-zero-R cumulative parts
      double gSig = 0.0;
      double gBkg = 0.0;

      if (sigPos > 0.0) {
        gSig = (cumSig - sigR0) / sigPos;  // fraction of non-zero-R with R < Rmax
        if (gSig < 0.0) gSig = 0.0;
        if (gSig > 1.0) gSig = 1.0;
      }

      if (bkgPos > 0.0) {
        gBkg = (cumBkg - bkgR0) / bkgPos;
        if (gBkg < 0.0) gBkg = 0.0;
        if (gBkg > 1.0) gBkg = 1.0;
      }

      // Total fraction passing the R logic: R == 0 OR (0 < R < Rmax)
      fracSigR[jb] = f0_sig + (1.0 - f0_sig) * gSig;
      fracBkgR[jb] = f0_bkg + (1.0 - f0_bkg) * gBkg;
    }
  }

  // ---- (3) Build 2D surfaces vs (ET_thr, Rmax)
  TH2F* hEff2D  = MakeTH2Like("hEff_vsThr_vsR_allowR0",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Signal (hh#rightarrow4b) Efficiency",
                     hSigEt->GetXaxis(), hSigR->GetXaxis());
  TH2F* hRate2D = MakeTH2Like("hRate_vsThr_vsR_allowR0",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Estimated Background Rate [Hz]",
                     hBkgEt->GetXaxis(), hBkgR->GetXaxis());

  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb) {
      const double eff  = std::clamp(effEt[ib]  * fracSigR[jb], 0.0, 1.0);
      const double rate = rateEt[ib] * fracBkgR[jb];
      const double err  = errEt[ib]  * fracBkgR[jb];

      hEff2D ->SetBinContent(ib, jb, eff);
      hRate2D->SetBinContent(ib, jb, rate);
      hRate2D->SetBinError  (ib, jb, err);
    }
  }

  // ---- (4) Collect all (eff, rate) points into a TGraphErrors
  const int npts = nbEt * nbR;
  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_all_allowR0");
  g->SetTitle("Trigger Rate vs Signal Efficiency;Signal (hh#rightarrow4b) Efficiency;Estimated Background Rate [Hz]");

  int k = 0;
  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb, ++k) {
      const double eff  = hEff2D ->GetBinContent(ib,jb);
      const double rate = hRate2D->GetBinContent(ib,jb);
      const double err  = hRate2D->GetBinError  (ib,jb);
      g->SetPoint(k, eff, rate);
      g->SetPointError(k, 0.0, err);
    }
  }

  return {hEff2D, hRate2D, g};
}

// -----------------------------------------------------------------------------
// MakeRateVsEff_ScanRWindow
// Scan ET threshold and an R window cut simultaneously.
// Pass condition in R: R_min <= R <= R_max.
// We scan over all bin pairs (jMin, jMax) with jMin <= jMax.
//
// Inputs:
//   hSigEt, hBkgEt : 1D ET distributions (sig counts, bkg weighted to Hz)
//   hSigR,  hBkgR  : 1D R distributions
//
// Output: here I focus on building a TGraphErrors with all (eff, rate) points.
// You can wrap it in your own struct, e.g. RateEffWindowOut.
// -----------------------------------------------------------------------------
TGraphErrors* MakeRateVsEff_ScanRWindow(TH1* hSigEt, TH1* hBkgEt,
                                        TH1* hSigR,  TH1* hBkgR)
{
  // ---- (1) Cumulative along ET: pass if ET > threshold (HIGH -> LOW)
  auto* hSigCumEt = hSigEt->GetCumulative(/*forward=*/false,
                            (std::string(hSigEt->GetName())+"_cumulEt").c_str());
  auto* hBkgCumEt = hBkgEt->GetCumulative(/*forward=*/false,
                            (std::string(hBkgEt->GetName())+"_cumulEt").c_str());

  const int nbEt = hSigEt->GetNbinsX();
  const double totalSigEt = hSigEt->Integral(1, nbEt);

  std::vector<double> effEt(nbEt+1, 0.0), rateEt(nbEt+1, 0.0), errEt(nbEt+1, 0.0);
  for (int ib=1; ib<=nbEt; ++ib) {
    effEt[ib]  = (totalSigEt > 0 ? hSigCumEt->GetBinContent(ib) / totalSigEt : 0.0);
    rateEt[ib] = hBkgCumEt->GetBinContent(ib);    // already in Hz if weighted
    errEt[ib]  = hBkgCumEt->GetBinError(ib);
  }

  // ---- (2) Cumulative along R from LOW -> HIGH
  // We will use this to build arbitrary windows [jMin, jMax].
  auto* hSigCumR_lo = hSigR->GetCumulative(/*forward=*/true,
                            (std::string(hSigR->GetName())+"_cumul_lo").c_str());
  auto* hBkgCumR_lo = hBkgR->GetCumulative(/*forward=*/true,
                            (std::string(hBkgR->GetName())+"_cumul_lo").c_str());

  const int nbR  = hSigR->GetNbinsX();
  const double totalSigR = hSigR->Integral(1, nbR);
  const double totalBkgR = hBkgR->Integral(1, nbR); // Hz if weighted

  // Pre-store the cumulative contents for convenience
  std::vector<double> cumSigR(nbR+2, 0.0), cumBkgR(nbR+2, 0.0);
  for (int jb=1; jb<=nbR; ++jb) {
    cumSigR[jb] = hSigCumR_lo->GetBinContent(jb);
    cumBkgR[jb] = hBkgCumR_lo->GetBinContent(jb);
  }
  // Define "bin 0" cumulative as 0 so we can safely do cum(jMax)-cum(jMin-1)
  cumSigR[0] = 0.0;
  cumBkgR[0] = 0.0;

  // ---- (3) Number of (R_min, R_max) windows and total points
  const int nWindows = nbR * (nbR + 1) / 2; // all pairs jMin <= jMax
  const int npts     = nbEt * nWindows;

  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_window");
  g->SetTitle("Trigger Rate vs Signal Efficiency (R window);"
              "Signal (hh#rightarrow4b) Efficiency;Estimated Background Rate [Hz]");

  int k = 0;
  for (int ib=1; ib<=nbEt; ++ib) {

    const double effEt_ib  = effEt[ib];
    const double rateEt_ib = rateEt[ib];
    const double errEt_ib  = errEt[ib];

    // Loop over all windows in R: jMin <= jMax
    for (int jMin=1; jMin<=nbR; ++jMin) {
      for (int jMax=jMin; jMax<=nbR; ++jMax, ++k) {

        // Fraction of events in [R(jMin), R(jMax)] for signal and background
        double winSig   = cumSigR[jMax] - cumSigR[jMin-1];
        double winBkg   = cumBkgR[jMax] - cumBkgR[jMin-1];

        double fracSigR = (totalSigR > 0 ? winSig / totalSigR : 0.0);
        double fracBkgR = (totalBkgR > 0 ? winBkg / totalBkgR : 0.0);

        const double eff  = std::clamp(effEt_ib * fracSigR, 0.0, 1.0);
        const double rate = rateEt_ib * fracBkgR;
        const double err  = errEt_ib * fracBkgR;

        g->SetPoint(k, eff, rate);
        g->SetPointError(k, 0.0, err);

        // If you'd like to keep track of which window it was, you can encode it
        // in the point index or in auxiliary arrays (R_min, R_max) stored elsewhere.
      }
    }
  }

  return g;
}

// -----------------------------------------------------------------------------
// MakeRateVsEff_ScanRMin
// Scan ET threshold and R_min simultaneously using 1D histograms.
// Inputs:
//   hSigEt, hBkgEt : 1D ET distributions (sig counts, bkg weighted to Hz)
//   hSigR,  hBkgR  : 1D R=psi_lead/psi_sublead distributions
// Returns 2D efficiency / rate surfaces and a graph with all (eff, rate) pairs.
// Now the R cut is: pass if R > R_min.
// -----------------------------------------------------------------------------
/*
RateEff2DOut MakeRateVsEff_ScanRMin(TH1* hSigEt, TH1* hBkgEt,
                                    TH1* hSigR,  TH1* hBkgR)
{
  // ---- (1) Cumulative along ET: pass if ET > threshold (HIGH -> LOW)
  auto* hSigCumEt = hSigEt->GetCumulative(false,
                            (std::string(hSigEt->GetName())+"_cumulEt").c_str());
  auto* hBkgCumEt = hBkgEt->GetCumulative(false,
                            (std::string(hBkgEt->GetName())+"_cumulEt").c_str());

  const int nbEt = hSigEt->GetNbinsX();
  const double totalSigEt = hSigEt->Integral(1, nbEt);

  std::vector<double> effEt(nbEt+1, 0.0), rateEt(nbEt+1, 0.0), errEt(nbEt+1, 0.0);
  for (int ib=1; ib<=nbEt; ++ib) {
    effEt[ib]  = (totalSigEt>0 ? hSigCumEt->GetBinContent(ib)/totalSigEt : 0.0);
    rateEt[ib] = hBkgCumEt->GetBinContent(ib);    // already in Hz if weighted
    errEt[ib]  = hBkgCumEt->GetBinError(ib);
  }

  // ---- (2) Cumulative along R: pass if R > R_min (HIGH -> LOW)
  auto* hSigCumR_hi = hSigR->GetCumulative(false,
                            (std::string(hSigR->GetName())+"_cumul_hi").c_str());
  auto* hBkgCumR_hi = hBkgR->GetCumulative(false,
                            (std::string(hBkgR->GetName())+"_cumul_hi").c_str());

  const int nbR  = hSigR->GetNbinsX();
  const double totalSigR = hSigR->Integral(1, nbR);
  const double totalBkgR = hBkgR->Integral(1, nbR); // Hz if weighted

  std::vector<double> fracSigR(nbR+1, 0.0), fracBkgR(nbR+1, 0.0);
  for (int jb=1; jb<=nbR; ++jb) {
    // Now each bin jb represents the fraction with R >= R_bin_center(jb)
    fracSigR[jb] = (totalSigR>0 ? hSigCumR_hi->GetBinContent(jb)/totalSigR : 0.0);
    fracBkgR[jb] = (totalBkgR>0 ? hBkgCumR_hi->GetBinContent(jb)/totalBkgR : 0.0);
  }

  // ---- (3) Build 2D surfaces vs (ET_thr, R_min)
  TH2F* hEff2D  = MakeTH2Like("hEff_vsThr_vsRmin",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{min};Signal (hh#rightarrow4b) Efficiency",
                     hSigEt->GetXaxis(), hSigR->GetXaxis());
  TH2F* hRate2D = MakeTH2Like("hRate_vsThr_vsRmin",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{min};Estimated Background Rate [Hz]",
                     hBkgEt->GetXaxis(), hBkgR->GetXaxis());

  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb) {
      const double eff  = std::clamp(effEt[ib]  * fracSigR[jb], 0.0, 1.0);
      const double rate = rateEt[ib] * fracBkgR[jb];
      hEff2D ->SetBinContent(ib, jb, eff);
      hRate2D->SetBinContent(ib, jb, rate);
      // (Optional) error on rate:
      hRate2D->SetBinError(ib, jb, errEt[ib] * fracBkgR[jb]);
    }
  }

  // ---- (4) Collect all (eff, rate) points into a TGraphErrors
  const int npts = nbEt * nbR;
  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_all_Rmin");
  g->SetTitle("Trigger Rate vs Signal Efficiency;Signal (hh#rightarrow4b) Efficiency;Estimated Background Rate [Hz]");

  int k=0;
  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb, ++k) {
      const double eff  = hEff2D ->GetBinContent(ib,jb);
      const double rate = hRate2D->GetBinContent(ib,jb);
      const double err  = hRate2D->GetBinError  (ib,jb);
      g->SetPoint(k, eff, rate);
      g->SetPointError(k, 0.0, err);
    }
  }

  return {hEff2D, hRate2D, g};
}
*/
// -----------------------------------------------------------------------------
// MakeRateVsEff_ScanRMin  (2D version)
// Scan ET threshold and R_min simultaneously using 2D histograms.
//
// Inputs:
//   hSigEtR, hBkgEtR : 2D ET–R distributions
//                      X axis = Leading LRJ E_T
//                      Y axis = R (e.g. tau2/tau1 product)
//
//   Event passes if:   ET > ET_thr(bin_x)  AND  R >= R_min(bin_y)
//
// Returns 2D efficiency / rate surfaces and a graph with all (eff, rate) pairs.
// -----------------------------------------------------------------------------
RateEff2DOut MakeRateVsEff_ScanRMin(TH2* hSigEtR, TH2* hBkgEtR)
{
  // --- basic checks ---------------------------------------------------------
  if (!hSigEtR || !hBkgEtR) {
    throw std::runtime_error("MakeRateVsEff_ScanRMin: null input histogram");
  }

  const int nbEt = hSigEtR->GetNbinsX();
  const int nbR  = hSigEtR->GetNbinsY();

  if (nbEt != hBkgEtR->GetNbinsX() || nbR != hBkgEtR->GetNbinsY()) {
    throw std::runtime_error("MakeRateVsEff_ScanRMin: signal/bkg 2D hist binning mismatch");
  }

  // Total signal for normalisation (all ET, all R)
  const double totalSig = hSigEtR->Integral(1, nbEt, 1, nbR);

  // --- (1) Cumulative sums over region (ET >= thr_x, R >= R_min_y) ---------
  //
  // We want cum(ix,iy) = sum_{x>=ix, y>=iy} H(x,y).
  //
  // Recurrence (summing from high to low indices in both x and y):
  //   C(ix,iy) = H(ix,iy) + C(ix+1,iy) + C(ix,iy+1) - C(ix+1,iy+1)

  std::vector<std::vector<double>> cumSig   (nbEt+2, std::vector<double>(nbR+2, 0.0));
  std::vector<std::vector<double>> cumBkg   (nbEt+2, std::vector<double>(nbR+2, 0.0));
  std::vector<std::vector<double>> cumBkgVar(nbEt+2, std::vector<double>(nbR+2, 0.0));

  for (int ix = nbEt; ix >= 1; --ix) {
    for (int iy = nbR; iy >= 1; --iy) {
      const double s    = hSigEtR->GetBinContent(ix, iy);
      const double b    = hBkgEtR->GetBinContent(ix, iy);
      const double berr = hBkgEtR->GetBinError  (ix, iy);
      const double var  = berr * berr;

      cumSig[ix][iy] =
          s + cumSig[ix+1][iy] + cumSig[ix][iy+1] - cumSig[ix+1][iy+1];

      cumBkg[ix][iy] =
          b + cumBkg[ix+1][iy] + cumBkg[ix][iy+1] - cumBkg[ix+1][iy+1];

      cumBkgVar[ix][iy] =
          var + cumBkgVar[ix+1][iy] + cumBkgVar[ix][iy+1] - cumBkgVar[ix+1][iy+1];
    }
  }

  // --- (2) Output 2D histograms (same binning as inputs) -------------------
  TH2F* hEff2D = MakeTH2Like(
      "hEff_vsThr_vsRmin",
      ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{min};Signal (hh#rightarrow4b) Efficiency",
      hSigEtR->GetXaxis(), hSigEtR->GetYaxis());

  TH2F* hRate2D = MakeTH2Like(
      "hRate_vsThr_vsRmin",
      ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{min};Estimated Background Rate [Hz]",
      hBkgEtR->GetXaxis(), hBkgEtR->GetYaxis());

  for (int ix = 1; ix <= nbEt; ++ix) {
    for (int iy = 1; iy <= nbR; ++iy) {
      const double sigPass = cumSig[ix][iy];     // ET >= ix, R >= iy
      const double bkgPass = cumBkg[ix][iy];
      const double varPass = cumBkgVar[ix][iy];

      const double eff  = (totalSig > 0.0 ? sigPass / totalSig : 0.0);
      const double rate = bkgPass;
      const double err  = (varPass > 0.0 ? std::sqrt(varPass) : 0.0);

      hEff2D ->SetBinContent(ix, iy, eff);
      hRate2D->SetBinContent(ix, iy, rate);
      hRate2D->SetBinError  (ix, iy, err);
    }
  }

  // --- (3) Collect all (eff, rate) points into a TGraphErrors -------------
  const int npts = nbEt * nbR;
  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_all_Rmin");
  g->SetTitle("Trigger Rate vs Signal Efficiency;"
              "Signal (hh#rightarrow4b) Efficiency;"
              "Estimated Background Rate [Hz]");

  int k = 0;
  for (int ix = 1; ix <= nbEt; ++ix) {
    for (int iy = 1; iy <= nbR; ++iy, ++k) {
      const double eff  = hEff2D ->GetBinContent(ix, iy);
      const double rate = hRate2D->GetBinContent(ix, iy);
      const double err  = hRate2D->GetBinError  (ix, iy);

      g->SetPoint     (k, eff, rate);
      g->SetPointError(k, 0.0, err);
    }
  }

  return {hEff2D, hRate2D, g};
}

struct RateEff3DOut {
  TH3* hEff_vsThr3D;          // Signal efficiency vs (x_thr, y_thr, z_thr)
  TH3* hRate_vsThr3D;         // Background rate vs (x_thr, y_thr, z_thr)
  TGraphErrors* gRate_vsEff_all;       // all (eff,rate) points
  TGraphErrors* gRate_vsEff_frontier;  // only best points (efficiency frontier)
};


TH3F* MakeTH3Like(const char* name,
                  const char* title,
                  const TAxis* xaxis,
                  const TAxis* yaxis,
                  const TAxis* zaxis)
{
  auto* h = new TH3F(
      name, title,
      xaxis->GetNbins(), xaxis->GetXmin(), xaxis->GetXmax(),
      yaxis->GetNbins(), yaxis->GetXmin(), yaxis->GetXmax(),
      zaxis->GetNbins(), zaxis->GetXmin(), zaxis->GetXmax());
  return h;
}


RateEff3DOut MakeRateVsEff_Scan3DMin(TH3* hSigXYZ, TH3* hBkgXYZ)
{
  // --- basic checks ---------------------------------------------------------
  if (!hSigXYZ || !hBkgXYZ) {
    throw std::runtime_error("MakeRateVsEff_Scan3DMin: null input histogram");
  }

  const int nbX = hSigXYZ->GetNbinsX();
  const int nbY = hSigXYZ->GetNbinsY();
  const int nbZ = hSigXYZ->GetNbinsZ();

  if (nbX != hBkgXYZ->GetNbinsX() ||
      nbY != hBkgXYZ->GetNbinsY() ||
      nbZ != hBkgXYZ->GetNbinsZ()) {
    throw std::runtime_error("MakeRateVsEff_Scan3DMin: signal/bkg 3D hist binning mismatch");
  }

  // Total signal for normalisation (all x,y,z)
  const double totalSig = hSigXYZ->Integral(1, nbX, 1, nbY, 1, nbZ);

  // --- (1) Cumulative sums over region (x>=ix, y>=iy, z>=iz) ---------------
  //
  // We want cum(ix,iy,iz) = sum_{x>=ix, y>=iy, z>=iz} H(x,y,z).
  //
  // Recurrence (summing from high to low indices in x, y, z):
  //   C(ix,iy,iz) = H(ix,iy,iz)
  //               + C(ix+1,iy,  iz  ) + C(ix,  iy+1,iz  ) + C(ix,  iy,  iz+1)
  //               - C(ix+1,iy+1,iz  ) - C(ix+1,iy,  iz+1) - C(ix,  iy+1,iz+1)
  //               + C(ix+1,iy+1,iz+1)

  const int NX = nbX + 2;
  const int NY = nbY + 2;
  const int NZ = nbZ + 2;

  auto idx = [NY, NZ](int ix, int iy, int iz) {
    return (ix * NY + iy) * NZ + iz;
  };

  std::vector<double> cumSig   (NX * NY * NZ, 0.0);
  std::vector<double> cumBkg   (NX * NY * NZ, 0.0);
  std::vector<double> cumBkgVar(NX * NY * NZ, 0.0);

  for (int ix = nbX; ix >= 1; --ix) {
    for (int iy = nbY; iy >= 1; --iy) {
      for (int iz = nbZ; iz >= 1; --iz) {
        const double s    = hSigXYZ->GetBinContent(ix, iy, iz);
        const double b    = hBkgXYZ->GetBinContent(ix, iy, iz);
        const double berr = hBkgXYZ->GetBinError  (ix, iy, iz);
        const double var  = berr * berr;

        const int i000 = idx(ix,   iy,   iz  );
        const int i100 = idx(ix+1, iy,   iz  );
        const int i010 = idx(ix,   iy+1, iz  );
        const int i001 = idx(ix,   iy,   iz+1);
        const int i110 = idx(ix+1, iy+1, iz  );
        const int i101 = idx(ix+1, iy,   iz+1);
        const int i011 = idx(ix,   iy+1, iz+1);
        const int i111 = idx(ix+1, iy+1, iz+1);

        cumSig[i000] =
            s + cumSig[i100] + cumSig[i010] + cumSig[i001]
              - cumSig[i110] - cumSig[i101] - cumSig[i011]
              + cumSig[i111];

        cumBkg[i000] =
            b + cumBkg[i100] + cumBkg[i010] + cumBkg[i001]
              - cumBkg[i110] - cumBkg[i101] - cumBkg[i011]
              + cumBkg[i111];

        cumBkgVar[i000] =
            var + cumBkgVar[i100] + cumBkgVar[i010] + cumBkgVar[i001]
                - cumBkgVar[i110] - cumBkgVar[i101] - cumBkgVar[i011]
                + cumBkgVar[i111];
      }
    }
  }

  // --- (2) Output 3D histograms (same binning as inputs) -------------------
  TH3F* hEff3D = MakeTH3Like(
      "hEff_vsThr3D",
      ";X threshold;Y threshold;Z threshold;Signal Efficiency",
      hSigXYZ->GetXaxis(), hSigXYZ->GetYaxis(), hSigXYZ->GetZaxis());

  TH3F* hRate3D = MakeTH3Like(
      "hRate_vsThr3D",
      ";X threshold;Y threshold;Z threshold;Estimated Background Rate [Hz]",
      hBkgXYZ->GetXaxis(), hBkgXYZ->GetYaxis(), hBkgXYZ->GetZaxis());

  for (int ix = 1; ix <= nbX; ++ix) {
    for (int iy = 1; iy <= nbY; ++iy) {
      for (int iz = 1; iz <= nbZ; ++iz) {
        const double sigPass = cumSig   [idx(ix, iy, iz)];  // x>=ix,y>=iy,z>=iz
        const double bkgPass = cumBkg   [idx(ix, iy, iz)];
        const double varPass = cumBkgVar[idx(ix, iy, iz)];

        const double eff  = (totalSig > 0.0 ? sigPass / totalSig : 0.0);
        const double rate = bkgPass;
        const double err  = (varPass > 0.0 ? std::sqrt(varPass) : 0.0);

        hEff3D ->SetBinContent(ix, iy, iz, eff);
        hRate3D->SetBinContent(ix, iy, iz, rate);
        hRate3D->SetBinError  (ix, iy, iz, err);
      }
    }
  }

  // --- (3) Collect all (eff, rate) points into a TGraphErrors -------------
  const int npts = nbX * nbY * nbZ;
  auto* gAll = new TGraphErrors(npts);
  gAll->SetName("gRate_vsEff_all_3D");
  gAll->SetTitle("Trigger Rate vs Signal Efficiency;"
                 "Signal Efficiency;"
                 "Estimated Background Rate [Hz]");

  struct Point {
    double eff;
    double rate;
    double err;
  };
  std::vector<Point> points;
  points.reserve(npts);

  int k = 0;
  for (int ix = 1; ix <= nbX; ++ix) {
    for (int iy = 1; iy <= nbY; ++iy) {
      for (int iz = 1; iz <= nbZ; ++iz, ++k) {
        const double eff  = hEff3D ->GetBinContent(ix, iy, iz);
        const double rate = hRate3D->GetBinContent(ix, iy, iz);
        const double err  = hRate3D->GetBinError  (ix, iy, iz);

        gAll->SetPoint     (k, eff, rate);
        gAll->SetPointError(k, 0.0, err);

        points.push_back({eff, rate, err});
      }
    }
  }

  // --- (4) Build the frontier: best efficiency for each rate ---------------
  //
  // Sort by rate ascending, and for equal rate, by efficiency descending.
  std::sort(points.begin(), points.end(),
            [](const Point& a, const Point& b) {
              if (a.rate < b.rate) return true;
              if (a.rate > b.rate) return false;
              return a.eff > b.eff; // for same rate, keep higher eff first
            });

  std::vector<Point> frontier;
  frontier.reserve(points.size());

  double bestEffSoFar = -1.0;
  const double eps = 1e-8;

  for (const auto& p : points) {
    // keep only points that improve the efficiency at this or higher rate
    if (p.eff > bestEffSoFar + eps) {
      frontier.push_back(p);
      bestEffSoFar = p.eff;
    }
  }

  auto* gFrontier = new TGraphErrors(frontier.size());
  gFrontier->SetName("gRate_vsEff_3D_frontier");
  gFrontier->SetTitle("Trigger Rate vs Signal Efficiency (3D scan frontier);"
                      "Signal (hh#rightarrow4b) Efficiency;"
                      "Estimated Background Rate [Hz]");

  for (size_t i = 0; i < frontier.size(); ++i) {
    gFrontier->SetPoint(i, frontier[i].eff, frontier[i].rate);
    gFrontier->SetPointError(i, 0.0, frontier[i].err);
  }

  RateEff3DOut out;
  out.hEff_vsThr3D          = hEff3D;
  out.hRate_vsThr3D         = hRate3D;
  out.gRate_vsEff_all       = gAll;
  out.gRate_vsEff_frontier  = gFrontier;
  return out;
}


// -----------------------------------------------------------------------------
// MakeRateVsEff_ScanRMax
// Scan ET threshold and Rmax simultaneously using 1D histograms.
// Inputs:
//   hSigEt, hBkgEt : 1D ET distributions (sig counts, bkg weighted to Hz)
//   hSigR,  hBkgR  : 1D R=psi_lead/psi_sublead distributions
// Returns 2D efficiency / rate surfaces and a graph with all (eff, rate) pairs.
// -----------------------------------------------------------------------------
/*
RateEff2DOut MakeRateVsEff_ScanRMax(TH1* hSigEt, TH1* hBkgEt,
                                    TH1* hSigR,  TH1* hBkgR)
{
  // ---- (1) Cumulative along ET: pass if ET > threshold (HIGH -> LOW)
  auto* hSigCumEt = hSigEt->GetCumulative(false,
                            (std::string(hSigEt->GetName())+"_cumul").c_str());
  auto* hBkgCumEt = hBkgEt->GetCumulative(false,
                            (std::string(hBkgEt->GetName())+"_cumul").c_str());

  const int nbEt = hSigEt->GetNbinsX();
  const double totalSigEt = hSigEt->Integral(1, nbEt);

  std::vector<double> effEt(nbEt+1, 0.0), rateEt(nbEt+1, 0.0), errEt(nbEt+1, 0.0);
  for (int ib=1; ib<=nbEt; ++ib) {
    effEt[ib]  = (totalSigEt>0 ? hSigCumEt->GetBinContent(ib)/totalSigEt : 0.0);
    rateEt[ib] = hBkgCumEt->GetBinContent(ib);    // already in Hz if weighted
    errEt[ib]  = hBkgCumEt->GetBinError(ib);
  }

  // ---- (2) Cumulative along R: pass if R < Rmax (LOW -> HIGH)
  auto* hSigCumR_lo = hSigR->GetCumulative(true,
                            (std::string(hSigR->GetName())+"_cumul_lo").c_str());
  auto* hBkgCumR_lo = hBkgR->GetCumulative(true,
                            (std::string(hBkgR->GetName())+"_cumul_lo").c_str());

  const int nbR  = hSigR->GetNbinsX();
  const double totalSigR = hSigR->Integral(1, nbR);
  const double totalBkgR = hBkgR->Integral(1, nbR); // Hz if weighted

  std::vector<double> fracSigR(nbR+1, 0.0), fracBkgR(nbR+1, 0.0);
  for (int jb=1; jb<=nbR; ++jb) {
    fracSigR[jb] = (totalSigR>0 ? hSigCumR_lo->GetBinContent(jb)/totalSigR : 0.0);
    fracBkgR[jb] = (totalBkgR>0 ? hBkgCumR_lo->GetBinContent(jb)/totalBkgR : 0.0);
  }

  // ---- (3) Build 2D surfaces vs (ET_thr, Rmax)
  TH2F* hEff2D  = MakeTH2Like("hEff_vsThr_vsR",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Signal (hh#rightarrow4b) Efficiency",
                     hSigEt->GetXaxis(), hSigR->GetXaxis());
  TH2F* hRate2D = MakeTH2Like("hRate_vsThr_vsR",
                     ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Estimated Background Rate [Hz]",
                     hBkgEt->GetXaxis(), hBkgR->GetXaxis());

  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb) {
      const double eff  = std::clamp(effEt[ib]  * fracSigR[jb], 0.0, 1.0);
      const double rate = rateEt[ib] * fracBkgR[jb];
      hEff2D ->SetBinContent(ib, jb, eff);
      hRate2D->SetBinContent(ib, jb, rate);
      // (Optional) error on rate:
      hRate2D->SetBinError(ib, jb, errEt[ib] * fracBkgR[jb]);
    }
  }

  // ---- (4) Collect all (eff, rate) points into a TGraphErrors
  const int npts = nbEt * nbR;
  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_all");
  g->SetTitle("Trigger Rate vs Signal Efficiency;Signal (hh#rightarrow4b) Efficiency;Estimated Background Rate [Hz]");

  int k=0;
  for (int ib=1; ib<=nbEt; ++ib) {
    for (int jb=1; jb<=nbR; ++jb, ++k) {
      const double eff  = hEff2D ->GetBinContent(ib,jb);
      const double rate = hRate2D->GetBinContent(ib,jb);
      const double err  = hRate2D->GetBinError  (ib,jb);
      g->SetPoint(k, eff, rate);
      g->SetPointError(k, 0.0, err);
    }
  }

  return {hEff2D, hRate2D, g};
}*/
// 2D version: hSigEtR, hBkgEtR are TH2 with X=ET, Y=R
RateEff2DOut MakeRateVsEff_ScanRMax(TH2* hSigEtR, TH2* hBkgEtR)
{
  // --- basic checks ---------------------------------------------------------
  if (!hSigEtR || !hBkgEtR) {
    throw std::runtime_error("MakeRateVsEff_ScanRMax: null input histogram");
  }
  const int nbEt = hSigEtR->GetNbinsX();
  const int nbR  = hSigEtR->GetNbinsY();

  if (nbEt != hBkgEtR->GetNbinsX() || nbR != hBkgEtR->GetNbinsY()) {
    throw std::runtime_error("MakeRateVsEff_ScanRMax: signal/bkg 2D hist binning mismatch");
  }

  // Total signal for normalisation (all ET, all R)
  const double totalSig = hSigEtR->Integral(1, nbEt, 1, nbR);

  // --- (1) Build cumulative sums over (ET_thr, Rmax) -----------------------
  //
  // We want cum(ix,iy) = sum_{x>=ix, y<=iy} H(x,y).
  // Do this with a 2D prefix-sum style recurrence:
  //   C(ix,iy) = H(ix,iy) + C(ix+1,iy) + C(ix,iy-1) - C(ix+1,iy-1)

  std::vector<std::vector<double>> cumSig(nbEt+2, std::vector<double>(nbR+2, 0.0));
  std::vector<std::vector<double>> cumBkg(nbEt+2, std::vector<double>(nbR+2, 0.0));
  std::vector<std::vector<double>> cumBkgVar(nbEt+2, std::vector<double>(nbR+2, 0.0));

  for (int ix = nbEt; ix >= 1; --ix) {
    for (int iy = 1; iy <= nbR; ++iy) {
      const double s    = hSigEtR->GetBinContent(ix, iy);
      const double b    = hBkgEtR->GetBinContent(ix, iy);
      const double berr = hBkgEtR->GetBinError  (ix, iy);

      cumSig[ix][iy] =
          s + cumSig[ix+1][iy] + cumSig[ix][iy-1] - cumSig[ix+1][iy-1];

      cumBkg[ix][iy] =
          b + cumBkg[ix+1][iy] + cumBkg[ix][iy-1] - cumBkg[ix+1][iy-1];

      // store variance for error propagation
      const double var = berr * berr;
      cumBkgVar[ix][iy] =
          var + cumBkgVar[ix+1][iy] + cumBkgVar[ix][iy-1] - cumBkgVar[ix+1][iy-1];
    }
  }

  // --- (2) Create output 2D histograms (same binning as input) ------------
  TH2F* hEff2D  = MakeTH2Like(
      "hEff_vsThr_vsR",
      ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Signal (hh#rightarrow4b) Efficiency",
      hSigEtR->GetXaxis(), hSigEtR->GetYaxis());

  TH2F* hRate2D = MakeTH2Like(
      "hRate_vsThr_vsR",
      ";Leading JetTagger LRJ E_{T} threshold [GeV];R_{max};Estimated Background Rate [Hz]",
      hBkgEtR->GetXaxis(), hBkgEtR->GetYaxis());

  for (int ix = 1; ix <= nbEt; ++ix) {
    for (int iy = 1; iy <= nbR; ++iy) {
      const double sigPass = cumSig[ix][iy];      // ET >= ix, R <= iy
      const double bkgPass = cumBkg[ix][iy];
      const double varPass = cumBkgVar[ix][iy];

      const double eff  = (totalSig > 0.0 ? sigPass / totalSig : 0.0);
      const double rate = bkgPass;
      const double err  = (varPass > 0.0 ? std::sqrt(varPass) : 0.0);

      hEff2D ->SetBinContent(ix, iy, eff);
      hRate2D->SetBinContent(ix, iy, rate);
      hRate2D->SetBinError  (ix, iy, err);
    }
  }

  // --- (3) Collect all (eff, rate) points into a TGraphErrors -------------
  const int npts = nbEt * nbR;
  auto* g = new TGraphErrors(npts);
  g->SetName("gRate_vsEff_all");
  g->SetTitle("Trigger Rate vs Signal Efficiency;"
              "Signal (hh#rightarrow4b) Efficiency;"
              "Estimated Background Rate [Hz]");

  int k = 0;
  for (int ix = 1; ix <= nbEt; ++ix) {
    for (int iy = 1; iy <= nbR; ++iy, ++k) {
      const double eff  = hEff2D ->GetBinContent(ix, iy);
      const double rate = hRate2D->GetBinContent(ix, iy);
      const double err  = hRate2D->GetBinError  (ix, iy);

      g->SetPoint     (k, eff, rate);
      g->SetPointError(k, 0.0, err);
    }
  }

  return {hEff2D, hRate2D, g};
}


// ===========================================================================
// Pileup rate conversion
// ---------------------------------------------------------------------------
// The weighted background histograms are filled with HERNTupler's rate-mode weights, which
// normalize the sum over the UNFILTERED sample to targetRate = 30 MHz. Two conversions are
// built on top of that:
//
//   1. RateModeToCollisionRateScale — undoes the rate-mode choice and puts the histogram back
//      on a physical collision rate, sigma x L_inst. Rate-mode weights carry a normalization
//      of targetRate / sigma_ref instead of L_inst, so the factor is
//          L_inst * sigma_ref / targetRate
//      which comes out at ~200.9 (PU200) and ~134.0 (PU140) — close to the pileup itself,
//      which is the consistency check that L_inst and mu describe the same beam condition.
//
//   2. CollisionRateToCrossingRate — the binomial pileup conversion. A collision-level rate R
//      gives the probability that a single collision passes, p = R / (f_BX * mu); the crossing
//      fires if at least one of its mu collisions does, so
//          R_BX = f_BX * (1 - (1-p)^mu).
//      For p << 1 this reduces to R_BX = R (the linear regime); it only departs from the
//      identity as R approaches the ~30 MHz saturation scale, where a crossing can fire once
//      and no more.
//
// APPLICABILITY: the binomial factorizes "the crossing fires" into mu independent chances, so
// it is meaningful for object triggers — a jet belongs to one collision. It does NOT apply to
// MET, which is a vector sum over the whole crossing with cancellations between collisions;
// there is no such thing as one collision passing a MET threshold. Note also that these
// samples already have pileup overlaid, so the jets in them already contain PU contributions.
// ===========================================================================

// Crossing rate of colliding bunches [Hz] (HL-LHC, 2760 filled bunches x 11245 Hz).
constexpr double kCrossingRateHz = 30.9e6;

// Constants mirroring HERNTupler.C — keep in sync if the normalization there changes.
constexpr double kSigmaRefBarns  = 0.080379;   // sum over slices of xsec x filterEff [b]
constexpr double kTargetRateHz   = 30.9e6;     // HERNTupler targetRate (rate mode)
constexpr double kLumiPU200      = 7.5e10;     // b^-1 s^-1, 7.5e34 cm^-2 s^-1
constexpr double kLumiPU140      = 5.0e10;     // b^-1 s^-1, 5.0e34 cm^-2 s^-1

// Factor taking a rate-mode-weighted histogram to a physical collision rate.
inline double RateModeToCollisionRateScale(unsigned int pileup = 200) {
  const double lumi = (pileup == 140) ? kLumiPU140 : kLumiPU200;
  return lumi * kSigmaRefBarns / kTargetRateHz;
}

// Binomial pileup conversion: collision-level rate [Hz] -> per-crossing trigger rate [Hz].
inline double CollisionRateToCrossingRate(double collisionRateHz,
                                          double pileup = 200.0,
                                          double crossingRateHz = kCrossingRateHz) {
  if (collisionRateHz <= 0.0 || pileup <= 0.0 || crossingRateHz <= 0.0) return 0.0;
  double p = collisionRateHz / (crossingRateHz * pileup);
  p = std::min(std::max(p, 0.0), 1.0);
  return crossingRateHz * (1.0 - std::pow(1.0 - p, pileup));
}

// Error propagation through the conversion above. d(R_BX)/dR = (1-p)^(mu-1), so a collision-rate
// uncertainty shrinks by the same factor that the rate itself saturates by.
inline double CollisionRateToCrossingRateError(double collisionRateHz, double errorHz,
                                               double pileup = 200.0,
                                               double crossingRateHz = kCrossingRateHz) {
  if (errorHz <= 0.0 || pileup <= 0.0 || crossingRateHz <= 0.0) return 0.0;
  double p = collisionRateHz / (crossingRateHz * pileup);
  p = std::min(std::max(p, 0.0), 1.0);
  return errorHz * std::pow(1.0 - p, pileup - 1.0);
}

// Histogram form, mirroring the sigma_hist_to_rate_binomial pattern: takes a CUMULATIVE
// rate-vs-threshold histogram (bin i already holds the rate for the threshold at bin i, as
// produced by MakeRateVsEff) and returns a new histogram holding the per-crossing rate.
// collisionRateScale converts the input bins to a collision rate first — pass
// RateModeToCollisionRateScale(pileup) for the rate-mode-weighted histograms used here.
inline TH1* MakeBinomialCrossingRateHist(const TH1* hCumulativeRate,
                                         const char* newName,
                                         double collisionRateScale = 1.0,
                                         double pileup = 200.0,
                                         double crossingRateHz = kCrossingRateHz) {
  if (!hCumulativeRate) return nullptr;
  TH1* out = (TH1*)hCumulativeRate->Clone(newName);
  out->SetDirectory(nullptr);
  for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
    const double rColl = hCumulativeRate->GetBinContent(ib) * collisionRateScale;
    const double eColl = hCumulativeRate->GetBinError(ib)   * collisionRateScale;
    out->SetBinContent(ib, CollisionRateToCrossingRate(rColl, pileup, crossingRateHz));
    out->SetBinError  (ib, CollisionRateToCrossingRateError(rColl, eColl, pileup, crossingRateHz));
  }
  return out;
}

// Defined in each analysis macro (metAnalysisAndRates.C, largeRJetAnalysisAndRates.C) below
// the point where this header is included, so declare it here to be able to call it. Declared
// without default arguments — the macros supply those on their definitions.
void DrawATLASLabel(double x, double y, const char* status);

// Cumulative rate above threshold, from a weighted background histogram. Bin i holds the sum
// of bins i..N, i.e. the rate for a threshold at bin i's lower edge — the same construction
// MakeRateVsEff uses for its hRate_vsThr.
inline TH1* MakeCumulativeRateHist(const TH1* hWeighted, const char* newName) {
  if (!hWeighted) return nullptr;
  TH1* h = ((TH1*)hWeighted)->GetCumulative(/*forward=*/false, "_cumulTmp");
  h->SetName(newName);
  h->SetDirectory(nullptr);
  return h;
}

// ---------------------------------------------------------------------------
// Rate-vs-threshold overlay drawn as points with error bars, with a ratio panel underneath
// giving each curve divided by the curve at refIndex. Inputs are CUMULATIVE rate histograms
// (MakeCumulativeRateHist or MakeRateVsEff's hRate_vsThr); points are placed at bin lower
// edges, since that is the threshold each cumulative bin corresponds to.
//
// Ratio errors combine both curves in quadrature. Where the curves are rescalings of the same
// events — as filled vs sigma x L vs binomial — they are fully correlated and the true ratio
// is exact, so those error bars overstate the uncertainty; only a statistically independent
// curve (JZ0 only, zero-bias data) has a meaningful band.
// ---------------------------------------------------------------------------
inline void DrawRateCurvesWithRatio(const std::vector<TH1*>& curves,
                                    const std::vector<std::string>& labels,
                                    const std::vector<Int_t>& colors,
                                    unsigned int refIndex,
                                    const std::string& refShortName,   // names the denominator on the ratio axis
                                    const std::string& xTitle,
                                    const std::string& yTitle,
                                    // Algorithm/trigger this canvas is about ("jFEX", "gFEX JwoJ",
                                    // "GEP Jet MET"). It used to be the legend's first row, where
                                    // it read as just another entry at entry size; it is now drawn
                                    // bold and large under the legend, which is what identifies
                                    // the plot at a glance.
                                    const std::string& algoLabel,
                                    const TString& outputPath,
                                    double yScale = 1.0,
                                    double xMax = -1.0,
                                    double yMin = -1.0,
                                    double ratioMin = 0.0,
                                    double ratioMax = 3.0,
                                    // Put algoLabel in the top-right corner instead of under the
                                    // legend. Defaulted off so every existing caller is unchanged.
                                    // Worth turning on when the legend has few entries: the box
                                    // then leaves a gap under its top edge, and the label lands in
                                    // the middle of the curves rather than clear of them.
                                    bool algoLabelTopRight = false,
                                    // Where along a bin its point is drawn. A cumulative rate curve
                                    // means "rate above THIS threshold", so its point belongs on the
                                    // bin's low edge — the default, and what every original caller
                                    // wants. A differential distribution instead has its value
                                    // spread across the bin, and its point belongs at the centre;
                                    // drawing it at the low edge shifts the whole spectrum half a
                                    // bin left. Set true for those.
                                    bool useBinCenters = false,
                                    // Left edge of the legend box, NDC. The right edge stays put,
                                    // so lowering this widens the box leftwards rather than
                                    // sliding it — which is what an entry carrying a summary
                                    // statistic alongside its name needs. 0.30 = the layout every
                                    // caller had before this knob existed.
                                    double legX1 = 0.30,
                                    // Height of ONE legend row, NDC. 0 keeps the fixed 0.60-0.86
                                    // box every original caller was drawn with. Set it and the box
                                    // is sized to the entry count instead and pinned to its top
                                    // edge, which is what keeps a two- or three-curve legend from
                                    // spreading its rows across the plot.
                                    double legRowHeight = 0.0,
                                    // Legend text size, NDC. 0 keeps the original 0.034.
                                    double legTextSize = 0.0,
                                    // Top edge of the legend box, NDC. 0.86 = flush with the frame
                                    // top, which is where every original caller draws it. Lower it
                                    // to bring a compact box down off the frame edge. The algorithm
                                    // label rides on this too, so it moves with the box.
                                    double legTopNDC = 0.86) {
  if (curves.empty() || refIndex >= curves.size() || !curves[refIndex]) return;

  // The x of bin ib under whichever convention the caller asked for. Used by both pads, so the
  // main curve and its ratio point always land on the same x.
  auto binX = [&](const TH1* h, int ib) {
    return useBinCenters ? h->GetBinCenter(ib) : h->GetBinLowEdge(ib);
  };

  const Style_t mkstyles[8] = { 20, 21, 22, 23, 29, 33, 34, 47 };
  // Plain ROOT enums only: the Petroff kP6/kP8/kP10 constants are TColor::GetColor() variables
  // defined inside each macro AFTER this header is included, so they are not visible here.
  // Callers pass the Petroff colours explicitly; this array is only the fallback.
  const Int_t   fallback[8] = { kBlack, kRed + 1, kBlue, kGreen + 2,
                                kViolet, kOrange + 7, kCyan + 1, kMagenta + 1 };

  auto graphFrom = [&](const TH1* h, Int_t col, Style_t mk) -> TGraphErrors* {
    std::vector<double> x, y, ex, ey;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      x .push_back(binX(h, ib));
      y .push_back(h->GetBinContent(ib) * yScale);
      ex.push_back(0.0);
      ey.push_back(h->GetBinError(ib)   * yScale);
    }
    auto* g = new TGraphErrors((int)x.size(), x.data(), y.data(), ex.data(), ey.data());
    g->SetLineColor(col); g->SetMarkerColor(col);
    g->SetMarkerStyle(mk); g->SetMarkerSize(0.8); g->SetLineWidth(2);
    return g;
  };

  TCanvas* c = new TCanvas(("cRatio_" + outputPath).Data(), algoLabel.c_str(), 800, 800);
  TPad* padHi = new TPad("padHi", "", 0.0, 0.30, 1.0, 1.0);
  TPad* padLo = new TPad("padLo", "", 0.0, 0.00, 1.0, 0.30);
  // Both pads need the same left margin or the two x axes will not line up. It has to be wide
  // enough for the ratio pad's y title, which is drawn at a distance set by its (larger,
  // pad-relative) title size — 0.14 clipped it off the canvas.
  padHi->SetBottomMargin(0.02); padHi->SetLeftMargin(0.18); padHi->SetTicks(1, 1); padHi->SetLogy();
  padLo->SetTopMargin(0.03);    padLo->SetLeftMargin(0.18); padLo->SetTicks(1, 1);
  padLo->SetBottomMargin(0.32);
  padHi->Draw(); padLo->Draw();

  // ---- main pad
  padHi->cd();
  double yMaxSeen = 0.0;
  std::vector<TGraphErrors*> graphs;
  for (unsigned int i = 0; i < curves.size(); ++i) {
    if (!curves[i]) { graphs.push_back(nullptr); continue; }
    TGraphErrors* g = graphFrom(curves[i], i < colors.size() ? colors[i] : fallback[i % 8],
                                mkstyles[i % 8]);
    graphs.push_back(g);
    for (int p = 0; p < g->GetN(); ++p) yMaxSeen = std::max(yMaxSeen, g->GetY()[p]);
    g->Draw(graphs.size() == 1 ? "AP" : "P SAME");
    if (i == 0) {
      g->GetYaxis()->SetTitle(yTitle.c_str());
      g->GetYaxis()->SetTitleSize(0.050); g->GetYaxis()->SetTitleOffset(1.30);
      g->GetYaxis()->SetLabelSize(0.042);
      g->GetXaxis()->SetLabelSize(0.0);   // x labels live on the ratio pad
      if (xMax > 0.0) g->GetXaxis()->SetLimits(curves[i]->GetXaxis()->GetXmin(), xMax);
    }
  }
  if (!graphs.empty() && graphs[0]) {
    graphs[0]->SetMinimum(yMin > 0.0 ? yMin : std::max(yMaxSeen * 1e-8, 1e-12));
    graphs[0]->SetMaximum(yMaxSeen * 20.0);
  }
  // Pulled well in from the pad's right edge (0.93) so the entries are not flush against it,
  // and one row shorter than it used to be now that the algorithm name has left the box.
  //
  // The box's TOP edge is what is fixed; the bottom follows from legRowHeight when the caller
  // sets one. ROOT spreads entries evenly over whatever height it is given, so a box sized for
  // four curves and handed two puts those two half a pad apart, on top of the curves. Sizing to
  // the entry count keeps the rows together under the top edge whatever the curve count is.
  const double legX2 = 0.82, legY2 = legTopNDC;
  int nLegEntries = 0;
  for (unsigned int i = 0; i < graphs.size(); ++i) if (graphs[i]) nLegEntries++;
  const double legY1 = (legRowHeight > 0.0 && nLegEntries > 0)
                       ? legY2 - legRowHeight * nLegEntries
                       : 0.60;
  TLegend* leg = new TLegend(legX1, legY1, legX2, legY2);
  leg->SetBorderSize(0); leg->SetFillStyle(0);
  leg->SetTextSize(legTextSize > 0.0 ? legTextSize : 0.034);
  // The symbol column is a fraction of the box WIDTH, so a box widened to hold long entries also
  // stretches its marker-and-line samples into the plot. Pull it back in on the compact layout.
  if (legRowHeight > 0.0) leg->SetMargin(0.12);
  for (unsigned int i = 0; i < graphs.size(); ++i)
    if (graphs[i]) leg->AddEntry(graphs[i], labels[i].c_str(), "lp");
  leg->Draw();

  // Algorithm name UNDER the legend, right-aligned on the legend's own right edge: bold and
  // twice the entry size, so the one thing that changes from canvas to canvas in this family
  // of plots is the first thing read, rather than a row lost among the entries. It rides on
  // the legend's own corner, so moving the box moves the name with it.
  if (!algoLabel.empty()) {
    TLatex al; al.SetNDC(); al.SetTextFont(62); al.SetTextAlign(31);
    if (algoLabelTopRight) {
      // Above the legend's top edge, so it clears both the box and the curves. Smaller than
      // the under-legend placement because there is only the strip above the legend to work
      // with, and at the larger size a long name would reach back across the ATLAS label.
      al.SetTextSize(0.045);
      al.DrawLatex(0.93, legY2 + 0.01, algoLabel.c_str());
    } else {
      al.SetTextSize(0.070);
      al.DrawLatex(legX2, legY1 - 0.075, algoLabel.c_str());
    }
  }
  DrawATLASLabel(0.20, 0.88, "Work in progress");   // defaults live on the macro definitions

  // ---- ratio pad
  // Error bars are each sample's OWN fractional statistical uncertainty, not the uncertainty
  // on the ratio (which would fold in the denominator's error as well). The panel is there to
  // show how well each sample is statistically determined, so the reference curve is drawn
  // too: it sits at exactly 1.0, carrying its own stat. error.
  padLo->cd();
  const TH1* href = curves[refIndex];
  bool firstRatio = true;
  for (unsigned int i = 0; i < curves.size(); ++i) {
    if (!curves[i]) continue;
    std::vector<double> x, r, ex, er;
    for (int ib = 1; ib <= curves[i]->GetNbinsX(); ++ib) {
      // Pair the curves by THRESHOLD, not by bin index: the reference is often a different
      // histogram (a JZ0 twin, a truth spectrum) and need not share the numerator's binning.
      // Indexing both by ib then silently divides values taken at two different thresholds.
      // Where the edges do not line up, the reference is evaluated at the bin containing thr,
      // i.e. at the largest of its thresholds not above thr. Under useBinCenters the pairing is
      // by bin centre instead, which FindFixBin resolves to the same bin either way.
      const double thr   = binX(curves[i], ib);
      const int    ibRef = href->GetXaxis()->FindFixBin(thr);
      if (ibRef < 1 || ibRef > href->GetNbinsX()) continue;
      const double yr = href->GetBinContent(ibRef);
      const double yi = curves[i]->GetBinContent(ib);
      if (yr <= 0.0 || yi <= 0.0) continue;
      const double relI = curves[i]->GetBinError(ib) / yi;   // this sample's stat. precision
      x .push_back(thr);
      r .push_back(yi / yr);
      ex.push_back(0.0);
      er.push_back((yi / yr) * relI);
    }
    if (x.empty()) continue;
    auto* gr = new TGraphErrors((int)x.size(), x.data(), r.data(), ex.data(), er.data());
    const Int_t col = i < colors.size() ? colors[i] : fallback[i % 8];
    gr->SetLineColor(col); gr->SetMarkerColor(col);
    gr->SetMarkerStyle(mkstyles[i % 8]); gr->SetMarkerSize(0.8); gr->SetLineWidth(2);
    gr->Draw(firstRatio ? "AP" : "P SAME");
    if (firstRatio) {
      gr->GetYaxis()->SetTitle(("Ratio to " + refShortName).c_str());
      gr->GetYaxis()->SetNdivisions(505);
      gr->GetYaxis()->SetTitleSize(0.105); gr->GetYaxis()->SetTitleOffset(0.58);
      gr->GetYaxis()->SetLabelSize(0.095);
      gr->GetXaxis()->SetTitle(xTitle.c_str());
      gr->GetXaxis()->SetTitleSize(0.115); gr->GetXaxis()->SetTitleOffset(1.20);
      gr->GetXaxis()->SetLabelSize(0.095);
      gr->SetMinimum(ratioMin); gr->SetMaximum(ratioMax);
      gr->GetXaxis()->SetLimits(curves[refIndex]->GetXaxis()->GetXmin(),
                                xMax > 0.0 ? xMax : curves[refIndex]->GetXaxis()->GetXmax());
      firstRatio = false;
    }
  }
  if (!firstRatio) {
    const double x1 = curves[refIndex]->GetXaxis()->GetXmin();
    const double x2 = xMax > 0.0 ? xMax : curves[refIndex]->GetXaxis()->GetXmax();
    TLine* unity = new TLine(x1, 1.0, x2, 1.0);
    unity->SetLineStyle(2); unity->SetLineColor(kGray + 2);
    unity->Draw("SAME");
  }
  c->cd();
  c->SaveAs(outputPath);
}

// -----------------------------------------------------------------------------
// TURN-ON CURVES — the one template both macros draw every turn-on through.
//
// Layout, and why it is this shape:
//   * Ratio panel underneath, against the gFEX curve where the overlay has one (else the
//     first curve drawn). Overlaying seven configurations puts every curve on top of every
//     other one in the plateau; the ratio is the only place small differences are readable.
//   * Main pad y axis runs to 4 while the curves live in 0-1.1. The headroom is where the
//     legend goes.
//   * Legend at the TOP, in columns, inside the frame — not down the right-hand side, which
//     is what used to force the x axis out to 700 GeV just to make room for it.
//   * x axis to 400 GeV by default, now that nothing needs that empty strip.
//
// This is the efficiency-axis sibling of DrawRateCurvesWithRatio above, and lifts that
// function's ratio pairing wholesale (pair by x VALUE via FindFixBin, never by bin index —
// the reference curve need not share the numerator's binning).
//
// Colours come from the CALLER, same as DrawRateCurvesWithRatio: the Petroff kP6/kP8/kP10
// constants are TColor::GetColor() variables defined inside each macro after this header is
// included, so they cannot be named here.
struct TurnOnCurve {
    TH1*        h      = nullptr;
    std::string label;
    Int_t       color  = kBlack;
    Style_t     marker = 20;
};

struct TurnOnOpts {
    double xMin        = 0.0;     // 0 or negative = keep the histogram's own lower edge
    double xMax        = 400.0;   // 0 or negative = keep the histogram's own upper edge
    double yMax        = 1.4;     // curves occupy 0-1; the strip above is the legend's
    double ratioMin    = 0.0;
    double ratioMax    = 3.0;     // widened automatically if points fall outside, never narrowed
    double ratioMaxCap = 10.0;
    int    legendCols  = 0;       // 0 = pick from the entry count; clamped to 2 either way
    // Headroom for the legend text, as a multiple of the template's original ceiling. The
    // sizing below is already adaptive — it shrinks the rows to fit the entry count and the
    // space above the plateau — but it is also capped, and with only a few short entries that
    // cap is what binds, leaving a small legend in a large gap. Raise this on a plot with room
    // to spare; the fit-to-space logic still overrides it, so a crowded legend cannot spill
    // over the curves. 1.0 = the layout every caller got before this knob existed.
    double legendScale = 1.0;
    double legendMargin = 0.25;   // TLegend::SetMargin: marker-box share of each column (ROOT default)
    // Opt-in: legend box inside the frame, clear of the tick marks, text sized to fill it from
    // the labels' measured widths. Off = the fixed box and per-character estimate below.
    bool   legendFit    = false;
    int    refIndex    = -1;     // -1 = auto: "gFEX JwoJ", then "gFEX", then the first curve
    std::string xTitle;
    std::string yTitle = "Emulated Trigger Efficiency";
    std::string legendHeader;     // drawn top-right under the process label, NOT as a legend row
    // Placement of that header, and of the process label above it — both are right-aligned on
    // headerX so their right edges line up. headerX is a RIGHT edge (align 31) and headerY is
    // the text baseline.
    // 0.95 = the FRAME's right edge (pad right margin 0.05), not the canvas edge. At the old
    // 0.99 a long header ran into the last tenth of the canvas and read as if it were about to
    // clip; flush with the frame is where ATLAS plots put this strip. The MET macro pulls its
    // own header in further still (0.90) because it draws at twice this text size.
    double      headerTextSize = 0.028;
    double      headerX        = 0.95;
    double      headerY        = 0.897;
    std::string processLabel;     // e.g. "hh#rightarrow4b", drawn top-right above the frame
    std::string refShortName;     // ratio axis reads "Ratio to <this>"; empty = derive from label
    TH1*  spectrum     = nullptr; // grey reference distribution (offline LRJ E_T / truth MET)
    std::string spectrumLabel;    // bottom-right key for it; empty = derived from xTitle
};

// Returns the canvas so a caller can draw extra annotation on it before it goes out of scope
// (the seed-comparison turn-on prints per-curve integrated efficiencies under the process label).
inline TCanvas* DrawTurnOnWithRatio(const std::vector<TurnOnCurve>& curves,
                                    const TurnOnOpts& opts,
                                    const TString& outputPath) {
  // Drop empty slots up front so every index below is a real curve.
  std::vector<TurnOnCurve> in;
  for (const auto& c : curves) if (c.h) in.push_back(c);
  if (in.empty()) return nullptr;

  // ---- reference curve for the ratio -------------------------------------------------
  // "gFEX JwoJ" before plain "gFEX": the MET overlays carry several gFEX algorithms and JwoJ
  // is the baseline among them, while the large-R jet overlays have exactly one gFEX entry
  // and land on the second test.
  int ref = opts.refIndex;
  if (ref < 0 || ref >= (int)in.size()) {
    ref = 0;
    bool found = false;
    for (unsigned int i = 0; i < in.size() && !found; ++i)
      if (in[i].label.find("gFEX JwoJ") != std::string::npos) { ref = (int)i; found = true; }
    for (unsigned int i = 0; i < in.size() && !found; ++i)
      if (in[i].label.find("gFEX") != std::string::npos)      { ref = (int)i; found = true; }
  }
  // One curve cannot be compared with anything: a ratio against itself is a flat line at 1.
  const bool withRatio = (in.size() > 1);

  // ---- canvas and pads ---------------------------------------------------------------
  TCanvas* c = new TCanvas(("cTurnOn_" + outputPath).Data(),
                           opts.legendHeader.empty() ? "turn-on" : opts.legendHeader.c_str(),
                           800, withRatio ? 800 : 600);
  TPad* padHi = nullptr;
  TPad* padLo = nullptr;
  if (withRatio) {
    padHi = new TPad("padHiTurnOn", "", 0.0, 0.30, 1.0, 1.0);
    padLo = new TPad("padLoTurnOn", "", 0.0, 0.00, 1.0, 0.30);
    // Matched left margins or the two x axes do not line up; wide enough for the ratio pad's
    // y title, which is drawn at a distance set by its larger (pad-relative) title size.
    padHi->SetBottomMargin(0.02); padHi->SetLeftMargin(0.16); padHi->SetTicks(1, 1);
    padLo->SetTopMargin(0.03);    padLo->SetLeftMargin(0.16); padLo->SetTicks(1, 1);
    padLo->SetBottomMargin(0.32);
    padHi->Draw(); padLo->Draw();
    padHi->cd();
  } else {
    c->SetLeftMargin(0.16); c->SetBottomMargin(0.14); c->SetTicks(1, 1);
    c->cd();
  }

  // ---- main pad ----------------------------------------------------------------------
  // Cloned: callers' histograms are usually drawn on other canvases too, and both the axis
  // ranges and the marker style live on the object.
  std::vector<TH1*> drawn;
  for (unsigned int i = 0; i < in.size(); ++i) {
    TH1* h = (TH1*)in[i].h->Clone(Form("%s_turnOnClone_%u", in[i].h->GetName(), i));
    h->SetDirectory(nullptr);
    h->SetLineColor(in[i].color); h->SetMarkerColor(in[i].color);
    h->SetMarkerStyle(in[i].marker); h->SetMarkerSize(0.8); h->SetLineWidth(2);
    h->SetStats(0);
    drawn.push_back(h);
  }

  // xLo/xHi drive the frame, the plateau line, the ratio points and the ratio frame, so
  // clipping here is all it takes to restrict a plot to the interesting range.
  const double xLo = (opts.xMin > 0.0) ? opts.xMin : drawn[0]->GetXaxis()->GetXmin();
  const double xHi = (opts.xMax > 0.0) ? opts.xMax : drawn[0]->GetXaxis()->GetXmax();

  drawn[0]->SetTitle("");
  drawn[0]->GetYaxis()->SetTitle(opts.yTitle.c_str());
  drawn[0]->GetXaxis()->SetRangeUser(xLo, xHi);
  drawn[0]->SetMinimum(0.0);
  drawn[0]->SetMaximum(opts.yMax);
  if (withRatio) {
    drawn[0]->GetYaxis()->SetTitleSize(0.050); drawn[0]->GetYaxis()->SetTitleOffset(1.30);
    drawn[0]->GetYaxis()->SetLabelSize(0.042);
    drawn[0]->GetXaxis()->SetLabelSize(0.0);      // x labels belong to the ratio pad
    drawn[0]->GetXaxis()->SetTitleSize(0.0);
  } else {
    drawn[0]->GetXaxis()->SetTitle(opts.xTitle.c_str());
  }
  drawn[0]->Draw("P");

  // Grey reference spectrum behind the curves, normalized so the bin contents SUM TO ONE —
  // it is a probability distribution and the y axis it shares is an efficiency, so any other
  // scaling (an earlier version stretched it to a fixed fraction of yMax) makes it a picture
  // with no defined vertical meaning. Drawn after the frame owner so it inherits the axes;
  // the curves are drawn again over it so the markers stay on top of the fill.
  TH1* hSpec = nullptr;
  if (opts.spectrum) {
    hSpec = (TH1*)opts.spectrum->Clone(Form("%s_turnOnSpectrum", opts.spectrum->GetName()));
    hSpec->SetDirectory(nullptr);
    const double area = hSpec->Integral();
    if (area > 0.0) hSpec->Scale(1.0 / area);
    hSpec->SetFillColorAlpha(kGray + 1, 0.35);
    hSpec->SetLineColor(kGray + 2);
    hSpec->SetLineWidth(1);
    hSpec->Draw("HIST SAME");
  }
  for (unsigned int i = 0; i < drawn.size(); ++i) drawn[i]->Draw("P SAME");

  // Dashed line at full efficiency: the plateau is what every one of these curves is read
  // against, and without it the eye has to walk back to the axis to see where 1 actually is.
  {
    TLine* plateauLine = new TLine(xLo, 1.0, xHi, 1.0);
    plateauLine->SetLineStyle(2);
    plateauLine->SetLineColor(kGray + 2);
    plateauLine->SetLineWidth(1);
    plateauLine->Draw("SAME");
  }

  // ---- legend: top of the pad, at most two columns ------------------------------------
  // TWO constraints fight here, and the old code only respected one of them:
  //   * vertical  — the rows have to fit in the strip between the plateau and the frame top;
  //   * horizontal — each entry has to fit in its COLUMN, which is where the overlapping mess
  //     came from: three narrow columns against labels carrying a threshold, a configuration
  //     and an efficiency is hopeless however small the text.
  // So the column count is chosen by trying 1 and 2 and keeping whichever allows the LARGER
  // text once both constraints are applied. For long labels that is usually one tall column,
  // which is legible where two short ones are not. Two is the hard ceiling either way.
  const int nEntries = (int)drawn.size();

  // Rendered length, not string length: "#varepsilon_{int}" is one glyph plus a subscript, not
  // 17 characters. Crude but it only has to rank two layouts against each other.
  auto renderedLen = [](const std::string& s) {
    size_t n = 0;
    for (size_t i = 0; i < s.size(); ++i) {
      if (s[i] == '#') { while (i < s.size() && s[i] != ' ' && s[i] != '{' && s[i] != ',') ++i; ++n; }
      else if (s[i] == '{' || s[i] == '}') continue;
      else ++n;
    }
    return n;
  };
  size_t maxLen = 1;
  for (unsigned int i = 0; i < in.size(); ++i) maxLen = std::max(maxLen, renderedLen(in[i].label));

  // Runs to the very edge of the pad: the entries are the widest thing on these canvases and
  // any width left over here comes straight back as text size.
  const double legX1 = 0.16, legX2 = 0.99;
  const double legY2 = 0.855;
  // Floor: where the plateau sits, so the box never grows down over the curves.
  const double plateau  = 0.02 + (1.0 / opts.yMax) * (0.86 - 0.02);
  const double rowHWant = (withRatio ? 0.042 : 0.038) * opts.legendScale;

  auto textSizeFor = [&](int cols) {
    const int rows = (nEntries + cols - 1) / cols;
    const double rowH = std::min(rowHWant, (legY2 - plateau) / std::max(1, rows));
    // ~0.38 em per character for ROOT font 42 at these sizes, and the marker box eats ~8% of
    // the column. The earlier 0.45/0.12 pair was pessimistic enough to leave a visible gutter
    // between the two columns and a strip of dead space at the right-hand end.
    const double colW = 0.92 * (legX2 - legX1) / cols;
    const double byWidth  = colW / (maxLen * 0.38);
    const double byHeight = rowH * 0.58;
    return std::min(std::min(byWidth, byHeight), 0.024 * opts.legendScale);
  };

  // ---- legendFit geometry ----
  // Frame edges in pad NDC; the tick marks reach tickIn (x) / tickDown (y) into the frame.
  const double frameL = gPad->GetLeftMargin(),   frameR = 1.0 - gPad->GetRightMargin();
  // Top margin is still the style's here: DrawATLASLabel raises it to 0.14 afterwards (frame top 0.86).
  const double frameB = gPad->GetBottomMargin(), frameT = 1.0 - std::max<double>(gPad->GetTopMargin(), 0.14);
  const double tickIn   = drawn[0]->GetYaxis()->GetTickLength() * (frameR - frameL);
  const double tickDown = drawn[0]->GetXaxis()->GetTickLength() * (frameT - frameB);
  const double tickGap  = 0.004;
  // Text size is relative to the pad's smaller pixel dimension; this converts it to NDC y.
  const double padWpx = gPad->GetWw() * gPad->GetAbsWNDC();
  const double padHpx = gPad->GetWh() * gPad->GetAbsHNDC();
  const double sizeToY = std::min(padWpx, padHpx) / padHpx;
  // Widest label's NDC width per unit text size, measured at a probe size.
  double labelWPerSize = 0.0;
  if (opts.legendFit) {
    gPad->Update();   // real pad coordinates for the extent conversion
    const double probeSize = 0.05;
    TLatex probe; probe.SetTextFont(gStyle->GetLegendFont()); probe.SetTextSize(probeSize);
    for (const auto& cv : in) {
      probe.SetTitle(cv.label.c_str());
      UInt_t w = 0, h = 0;
      probe.GetBoundingBox(w, h);
      labelWPerSize = std::max(labelWPerSize, (w / padWpx) / probeSize);
    }
  }
  // TLegend draws the line sample from x1 + 0.15*margin (centre margin/2, half-length 0.35*margin);
  // place x1 so that start clears the left ticks.
  const double fitX2 = frameR - tickIn - tickGap;
  auto fitX1 = [&](int cols) {
    const double k = 0.15 * opts.legendMargin / cols;
    return (frameL + tickIn + tickGap - k * fitX2) / (1.0 - k);
  };
  const double fitY2   = frameT - tickDown - tickGap;
  const double fitPlat = frameB + (1.0 / opts.yMax) * (frameT - frameB);
  auto fitTextSizeFor = [&](int cols) {
    const int rows = (nEntries + cols - 1) / cols;
    const double rowH   = (fitY2 - fitPlat) / std::max(1, rows);
    const double colW   = (fitX2 - fitX1(cols)) / cols;
    const double byWidth  = 0.95 * (1.0 - opts.legendMargin) * colW / labelWPerSize;
    const double byHeight = 0.75 * rowH / sizeToY;
    return std::min(std::min(byWidth, byHeight), 0.045);
  };
  const bool fit = opts.legendFit && labelWPerSize > 0.0;   // no measurement -> old layout

  int nCols = opts.legendCols > 0 ? std::min(opts.legendCols, 2)
            : fit ? (fitTextSizeFor(2) > fitTextSizeFor(1) ? 2 : 1)
                  : (textSizeFor(2) > textSizeFor(1) ? 2 : 1);
  const int nRows = (nEntries + nCols - 1) / nCols;
  const double rowH  = fit ? (fitY2 - fitPlat) / std::max(1, nRows)
                           : std::min(rowHWant, (legY2 - plateau) / std::max(1, nRows));
  double textSize = fit ? fitTextSizeFor(nCols) : textSizeFor(nCols);
  if (textSize < 0.009) textSize = 0.009;   // past this it is unreadable anyway; let it clip
  double boxX1 = legX1, boxX2 = legX2, boxY2 = legY2;
  if (fit) {
    boxX1 = fitX1(nCols); boxX2 = fitX2;
    // Top row's text is centred in its row: raise the box by the row's slack above the glyphs.
    boxY2 = fitY2 + std::max(0.0, 0.5 * rowH - 0.5 * textSize * sizeToY);
  }
  const double legY1 = boxY2 - rowH * nRows;

  TLegend* leg = new TLegend(boxX1, legY1, boxX2, boxY2);
  leg->SetBorderSize(0); leg->SetFillStyle(0);
  leg->SetNColumns(nCols);
  leg->SetMargin(opts.legendMargin);
  leg->SetTextSize(textSize);
  for (unsigned int i = 0; i < drawn.size(); ++i) leg->AddEntry(drawn[i], in[i].label.c_str(), "lp");
  leg->Draw();

  DrawATLASLabel(0.16, 0.88, "Work in progress");
  // Process and legend header both live in the strip above the frame, on the right: the header
  // used to be a legend row, which cost a row of the little vertical space there is.
  // RIGHT-ALIGNED (align 31) rather than left-anchored at 0.62 — a long header used to run
  // straight off the canvas. Long ones are also split over two lines. Both share opts.headerX
  // so the two lines keep a common right edge whatever a caller sets it to; the MET macro is
  // unaffected because it draws its own process label from DrawATLASLabel, not from here.
  if (!opts.processLabel.empty()) {
    TLatex pt; pt.SetNDC(); pt.SetTextFont(42); pt.SetTextSize(0.035); pt.SetTextAlign(31);
    pt.DrawLatex(opts.headerX, 0.945, opts.processLabel.c_str());
  }
  if (!opts.legendHeader.empty()) {
    // The header sits on the SECOND line of the strip, never the first, whether or not this
    // function drew the process label itself. The MET macro's own DrawATLASLabel right-aligns
    // its process at (0.95, 0.945) without telling us, so a header on 0.945 landed on top of
    // it. Line two is free on the right at either macro: the beam-energy/pileup line there is
    // left-anchored at x = 0.20.
    TLatex ht; ht.SetNDC(); ht.SetTextFont(42); ht.SetTextSize(opts.headerTextSize); ht.SetTextAlign(31);
    // Break at the last space before the midpoint, so the two lines come out similar lengths.
    const std::string& hd = opts.legendHeader;
    size_t brk = std::string::npos;
    if (renderedLen(hd) > 46) brk = hd.rfind(' ', hd.size() / 2 + hd.size() / 8);
    if (brk == std::string::npos || brk == 0) {
      ht.DrawLatex(opts.headerX, opts.headerY, hd.c_str());
    } else {
      // Two lines have to fit between the ATLAS line (0.945) and the frame top (0.86), so they
      // straddle headerY rather than starting there. The half-separation follows the text size
      // so a larger header does not overlap itself.
      const double dy = 0.018 + 0.5 * opts.headerTextSize;
      ht.DrawLatex(opts.headerX, opts.headerY + dy, hd.substr(0, brk).c_str());
      ht.DrawLatex(opts.headerX, opts.headerY - dy, hd.substr(brk + 1).c_str());
    }
  }

  // Key for the grey spectrum, in the bottom-right corner the plateau leaves empty.
  if (hSpec) {
    std::string specLabel = opts.spectrumLabel;
    if (specLabel.empty()) {
      // Derive from the x-axis title: "Offline Leading LRJ E_{T} [GeV]" -> that, minus units.
      specLabel = opts.xTitle;
      const size_t unit = specLabel.rfind(" [");
      if (unit != std::string::npos) specLabel = specLabel.substr(0, unit);
    }
    TLegend* specKey = new TLegend(0.50, 0.13, 0.99, 0.21);
    specKey->SetBorderSize(0); specKey->SetFillStyle(0);
    // Fixed, and larger than the entry text: this is one short line in an empty corner, so it
    // has no reason to shrink along with a crowded legend the way it did when it tracked
    // textSize.
    specKey->SetTextSize(0.030);
    specKey->AddEntry(hSpec, specLabel.c_str(), "f");
    specKey->Draw();
  }

  // ---- ratio pad ---------------------------------------------------------------------
  if (withRatio) {
    padLo->cd();
    const TH1* href = in[ref].h;

    // Build every ratio first, so the window can be widened to hold the points before any of
    // them is drawn. Never narrowed below the requested ratioMax, and never past ratioMaxCap.
    std::vector<std::vector<double>> xs(in.size()), rs(in.size()), ers(in.size());
    double rMaxSeen = 0.0;
    for (unsigned int i = 0; i < in.size(); ++i) {
      for (int ib = 1; ib <= in[i].h->GetNbinsX(); ++ib) {
        const double x = in[i].h->GetBinCenter(ib);
        if (x < xLo || x > xHi) continue;
        // Pair by x VALUE: the reference is often a different histogram and need not share
        // this one's binning. Indexing both by ib silently divides different x points.
        const int ibRef = href->GetXaxis()->FindFixBin(x);
        if (ibRef < 1 || ibRef > href->GetNbinsX()) continue;
        const double yr = href->GetBinContent(ibRef);
        const double yi = in[i].h->GetBinContent(ib);
        if (yr <= 0.0 || yi <= 0.0) continue;
        const double rel = in[i].h->GetBinError(ib) / yi;   // this curve's own precision
        xs[i].push_back(x);
        rs[i].push_back(yi / yr);
        ers[i].push_back((yi / yr) * rel);
        if (yi / yr > rMaxSeen) rMaxSeen = yi / yr;
      }
    }
    double ratioMax = opts.ratioMax;
    if (rMaxSeen > ratioMax) ratioMax = std::min(opts.ratioMaxCap, std::ceil(rMaxSeen * 1.1));

    bool firstRatio = true;
    for (unsigned int i = 0; i < in.size(); ++i) {
      if (xs[i].empty()) continue;
      std::vector<double> ex(xs[i].size(), 0.0);
      auto* gr = new TGraphErrors((int)xs[i].size(), xs[i].data(), rs[i].data(),
                                  ex.data(), ers[i].data());
      gr->SetLineColor(in[i].color); gr->SetMarkerColor(in[i].color);
      gr->SetMarkerStyle(in[i].marker); gr->SetMarkerSize(0.8); gr->SetLineWidth(2);
      gr->Draw(firstRatio ? "AP" : "P SAME");
      if (firstRatio) {
        // Just "Ratio" by default. The ratio pad is only 30% of the canvas, so its y title is
        // drawn large in pad-relative units and anything longer gets clipped at the canvas
        // edge — "Ratio to gFEX" already lost its first characters. What the denominator is
        // gets stated in the figure caption instead. refShortName restores the long form for
        // a plot that needs it to stand alone.
        gr->GetYaxis()->SetTitle(opts.refShortName.empty()
                                 ? "Ratio"
                                 : ("Ratio to " + opts.refShortName).c_str());
        gr->GetYaxis()->SetNdivisions(505);
        gr->GetYaxis()->SetTitleSize(0.105); gr->GetYaxis()->SetTitleOffset(0.58);
        gr->GetYaxis()->SetLabelSize(0.095);
        gr->GetXaxis()->SetTitle(opts.xTitle.c_str());
        gr->GetXaxis()->SetTitleSize(0.115); gr->GetXaxis()->SetTitleOffset(1.20);
        gr->GetXaxis()->SetLabelSize(0.095);
        gr->SetMinimum(opts.ratioMin); gr->SetMaximum(ratioMax);
        gr->GetXaxis()->SetLimits(xLo, xHi);
        firstRatio = false;
      }
    }
    if (!firstRatio) {
      TLine* unity = new TLine(xLo, 1.0, xHi, 1.0);
      unity->SetLineStyle(2); unity->SetLineColor(kGray + 2);
      unity->Draw("SAME");
    }
  }

  c->cd();
  c->SaveAs(outputPath);
  return c;
}

// Function to generate background rate vs. signal efficiency plots
RateEffOut MakeRateVsEff(TH1* hSig, TH1* hBkg) {
  // 1) cumulative from HIGH -> LOW threshold
  auto* hSigCum = hSig->GetCumulative(/*forward=*/false, (std::string(hSig->GetName())+"_cumul").c_str());
  auto* hBkgCum = hBkg->GetCumulative(/*forward=*/false, (std::string(hBkg->GetName())+"_cumul").c_str());

  // 2) signal efficiency vs threshold
  const int nb = hSig->GetNbinsX();
  const double totalSig = hSig->Integral(1, nb);  // unweighted total signal events
  auto* hEff = (TH1*)hSigCum->Clone((std::string(hSig->GetName())+"_eff_vs_thr").c_str());
  hEff->SetTitle(";Leading JetTagger LRJ E_{T} threshold [GeV]; Signal (hh->4b) Efficiency");
  for (int ib = 1; ib <= nb; ++ib) {
    double eff = (totalSig > 0 ? hSigCum->GetBinContent(ib)/totalSig : 0.0);
    hEff->SetBinContent(ib, std::clamp(eff, 0.0, 1.0));
    hEff->SetBinError  (ib, 0.0); // (optional: compute binomial errors if you want)
  }

  // 3) background rate vs threshold (already in Hz because you weighted on fill)
  auto* hRate = (TH1*)hBkgCum->Clone((std::string(hBkg->GetName())+"_rate_vs_thr").c_str());
  hRate->SetTitle(";Leading JetTagger LRJ E_{T} threshold [GeV];Estimated Background Rate [Hz]");

  // 4) build Rate vs Efficiency curve (one point per threshold bin)
  auto* g = new TGraphErrors(nb);
  g->SetName("gRate_vsEff");
  g->SetTitle("Trigger Rate vs Signal Efficiency; Signal (hh->4b) Efficiency;Estimated Background Rate [Hz]");
  for (int ib = 1; ib <= nb; ++ib) {
    const double eff  = hEff ->GetBinContent(ib);
    const double rate = hRate->GetBinContent(ib);
    double xerr = 0.0;              // no threshold uncertainty here
    double yerr = hRate->GetBinError(ib);  // background stat. error
    g->SetPoint(ib-1, eff, rate);
    g->SetPointError(ib-1, xerr, yerr);
  }

  return {hEff, hRate, g};
}

double FindThrForRate(const TH1* hRateVsThr, double targetHz) {
  const int n = hRateVsThr->GetNbinsX();
  double x0 = hRateVsThr->GetXaxis()->GetBinCenter(1);
  double y0 = hRateVsThr->GetBinContent(1);

  for (int i = 2; i <= n; ++i) {
    double x1 = hRateVsThr->GetXaxis()->GetBinCenter(i);
    double y1 = hRateVsThr->GetBinContent(i);

    // look for a bracket around targetHz (works if rate is monotonic vs threshold)
    const bool brackets = ( (y0 - targetHz)*(y1 - targetHz) <= 0 );
    if (brackets && y1 != y0) {
      const double t = (targetHz - y0) / (y1 - y0);    // linear interpolation fraction
      return x0 + t * (x1 - x0);                       // threshold (GeV)
    }
    x0 = x1; y0 = y1;
  }
  return std::numeric_limits<double>::quiet_NaN();     // not found
}


// -----------------------------------------------------------------------------
// AP-style (marker) rate-vs-threshold views
//
// The "threshold_views" canvases show signal efficiency and background rate vs.
// threshold side by side as histograms. The helpers below build the rate-vs-threshold
// curve on its own as a TGraphErrors so it can be drawn with the same "AP" marker
// style used for the rate-vs-efficiency plots. This matters most for the multi-file
// overlays, where comparing e.g. PU140 against PU200 rates is far easier with
// markers + error bars than with overlapping histogram outlines.
// -----------------------------------------------------------------------------
TGraphErrors* MakeRateVsThrGraph(const TH1* hRateVsThr, const char* name)
{
  auto* g = new TGraphErrors();
  g->SetName(name);
  if (!hRateVsThr) return g;

  int ip = 0;
  for (int ib = 1; ib <= hRateVsThr->GetNbinsX(); ++ib) {
    const double rate = hRateVsThr->GetBinContent(ib);
    if (rate <= 0.0) continue;                  // rate axis is log: drop empty bins
    g->SetPoint     (ip, hRateVsThr->GetXaxis()->GetBinCenter(ib), rate);
    g->SetPointError(ip, 0.0, hRateVsThr->GetBinError(ib));
    ++ip;
  }
  if (g->GetN() == 0) return g;                 // no axes to style on an empty graph

  g->SetTitle(hRateVsThr->GetTitle());
  auto styleAxis = [](TAxis* ax, const char* title) {
    ax->SetTitle(title);
    ax->SetTitleFont(42);  ax->SetLabelFont(42);
    ax->SetTitleSize(0.05); ax->SetLabelSize(0.05);
    ax->SetNdivisions(510); ax->SetTitleOffset(1.25);
  };
  styleAxis(g->GetXaxis(), hRateVsThr->GetXaxis()->GetTitle());
  styleAxis(g->GetYaxis(), hRateVsThr->GetYaxis()->GetTitle());
  g->SetMarkerStyle(20);
  g->SetMarkerSize(0.8);
  g->SetLineWidth(2);
  return g;
}

// Single-file rate-vs-threshold plot, same canvas geometry as the rate-vs-eff plots.
// xMax > 0 truncates the threshold axis; the y range is then taken from the surviving
// points only, so the zoomed view is not squashed by the tail that was cut away.
// NOTE: drawing sets the graph's internal histogram — pass a clone for each variant.
void SaveRateVsThrGraph(TGraphErrors* g, const TString& outputPath, const char* canvasName,
                        double xMax = -1.0)
{
  if (!g || g->GetN() == 0) return;
  auto* c = new TCanvas(canvasName, "Rate vs threshold", 700, 600);
  c->SetLeftMargin(0.16); c->SetBottomMargin(0.16); c->SetTicks(1,1);
  c->SetLogy();
  g->Draw("AP");
  if (xMax > 0.0) {
    double xLo =  std::numeric_limits<double>::max();
    double yLo =  std::numeric_limits<double>::max(), yHi = 0.0;
    for (int p = 0; p < g->GetN(); ++p) {
      if (g->GetX()[p] > xMax) continue;
      xLo = std::min(xLo, g->GetX()[p]);
      yLo = std::min(yLo, g->GetY()[p]);  yHi = std::max(yHi, g->GetY()[p]);
    }
    if (yHi > 0.0) {
      const double xPad = 0.02 * std::max(xMax - xLo, 1e-9);
      g->GetXaxis()->SetLimits(xLo - xPad, xMax + xPad);
      g->SetMinimum(std::max(yLo * 0.5, 1e-3));
      g->SetMaximum(yHi * 5.0);
    }
  }
  gPad->RedrawAxis();
  c->cd(); DrawATLASLabel(0.20, 0.88, "Work in progress");   // defaults live on the macro definitions
  c->SaveAs(outputPath);
}

// Multi-file overlay of rate-vs-threshold graphs. labels/lineColors are indexed in
// step with graphs; null or empty graphs are skipped without shifting the mapping.
// xMaxCap > 0 truncates the threshold axis, with the y range taken from the surviving
// points only. NOTE: drawing sets each graph's internal histogram — pass clones for
// each variant rather than reusing the same graphs.
void SaveRateVsThrGraphOverlay(const std::vector<TGraphErrors*>& graphs,
                               const std::vector<std::string>&   labels,
                               const std::vector<int>&           lineColors,
                               const TString&                    outputPath,
                               const char*                       canvasName,
                               const std::string&                legendHeader = "",
                               double                            xMaxCap = -1.0)
{
  static const int mkstyles[] = {20, 24, 21, 25, 22, 26, 23, 32};

  double yMin =  std::numeric_limits<double>::max(), yMax = 0.0;
  double xMin =  std::numeric_limits<double>::max();
  double xMax = -std::numeric_limits<double>::max();
  bool haveAny = false;
  for (auto* g : graphs) {
    if (!g || g->GetN() == 0) continue;
    for (int p = 0; p < g->GetN(); ++p) {
      if (xMaxCap > 0.0 && g->GetX()[p] > xMaxCap) continue;
      haveAny = true;
      yMin = std::min(yMin, g->GetY()[p]);  yMax = std::max(yMax, g->GetY()[p]);
      xMin = std::min(xMin, g->GetX()[p]);  xMax = std::max(xMax, g->GetX()[p]);
    }
  }
  if (!haveAny) return;
  if (xMaxCap > 0.0) xMax = xMaxCap;

  auto* c = new TCanvas(canvasName, "Rate vs threshold (overlay)", 700, 600);
  c->SetLeftMargin(0.16); c->SetBottomMargin(0.16); c->SetTicks(1,1);
  c->SetLogy();

  // Moved down and left from (0.38, 0.66, 0.93, 0.90): these labels end with
  // "d_{search} disabled", whose subscript pushed the text past the right edge of the pad
  // and out of the figure. The rate curve falls steeply from the top-left, so the freed
  // space below is empty at the thresholds where the legend now sits.
  TLegend* leg = new TLegend(0.30, 0.58, 0.88, 0.82);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.024);
  if (!legendHeader.empty()) leg->SetHeader(legendHeader.c_str(), "C");

  bool first = true;
  for (unsigned int i = 0; i < graphs.size(); ++i) {
    TGraphErrors* g = graphs[i];
    if (!g || g->GetN() == 0) continue;
    // colour 0 is kWhite, i.e. an unset entry — fall back to a visible default
    const int col = (i < lineColors.size() && lineColors[i] != 0) ? lineColors[i] : (int)(i + 2);
    g->SetLineColor(col); g->SetMarkerColor(col);
    g->SetMarkerStyle(mkstyles[i % 8]); g->SetMarkerSize(0.8); g->SetLineWidth(2);
    g->Draw(first ? "AP" : "P SAME");
    if (first) {
      const double xPad = 0.02 * std::max(xMax - xMin, 1e-9);
      g->GetXaxis()->SetLimits(xMin - xPad, xMax + xPad);
      g->SetMinimum(std::max(yMin * 0.5, 1e-3));
      g->SetMaximum(yMax * 20.0);
      first = false;
    }
    leg->AddEntry(g, (i < labels.size() ? labels[i] : std::string(g->GetName())).c_str(), "lp");
  }
  leg->Draw();
  gPad->RedrawAxis();
  c->cd(); DrawATLASLabel(0.20, 0.88, "Work in progress");   // defaults live on the macro definitions
  c->SaveAs(outputPath);
}


// -----------------------------------------------------------------------------
// MakeUniqueRateVsEff
//
// Computes a "unique" rate-vs-efficiency curve for a leading LRJ E_T trigger.
// An event contributes to the UNIQUE rate only if it passes the LRJ threshold
// AND fails all three baseline triggers simultaneously:
//   - leading WTA cone jet E_T  < thr_singleJet  (single-jet baseline)
//   - 4th leading cone jet E_T  < thr_multiJet   (multi-jet baseline)
//   - H_T                       < thr_HT          (H_T baseline)
//
// Inputs (per-event flat vectors, one entry per event):
//   back_leadLRJEt  – leading JetTagger LRJ E_T [GeV]
//   back_leadConeEt – leading WTA cone jet E_T [GeV]
//   back_4thConeEt  – 4th leading WTA cone jet E_T [GeV] (0 if <4 jets)
//   back_HT         – H_T sum [GeV]
//   back_weight     – event weight [Hz equivalent, as used for rate]
//   sig_*           – same quantities for signal events (unweighted)
//   scanBins        – bin edges for the LRJ E_T threshold scan
//   thr_singleJet, thr_multiJet, thr_HT – baseline thresholds [GeV]
// -----------------------------------------------------------------------------
RateEffOut MakeUniqueRateVsEff(
    const std::vector<double>& back_leadLRJEt,
    const std::vector<double>& back_leadConeEt,
    const std::vector<double>& back_4thConeEt,
    const std::vector<double>& back_HT,
    const std::vector<double>& back_weight,
    const std::vector<double>& sig_leadLRJEt,
    const std::vector<double>& sig_leadConeEt,
    const std::vector<double>& sig_4thConeEt,
    const std::vector<double>& sig_HT,
    const std::vector<double>& scanBins,
    double thr_singleJet,
    double thr_multiJet,
    double thr_HT)
{
    const int nb = (int)scanBins.size() - 1;

    // Build signal and background histograms filtered to events that fail all baselines
    TH1D* hSigUnique = new TH1D("hSigUnique_lrj", "Unique signal;Leading LRJ E_{T} [GeV];Events",
                                 nb, scanBins.data());
    TH1D* hBkgUnique = new TH1D("hBkgUnique_lrj", "Unique background;Leading LRJ E_{T} [GeV];Events",
                                 nb, scanBins.data());
    hSigUnique->SetDirectory(nullptr);
    hBkgUnique->SetDirectory(nullptr);

    // "Fails all baselines" predicate
    auto failsAllBaselines = [&](double leadCone, double fourthCone, double ht) {
        return (leadCone < thr_singleJet) && (fourthCone < thr_multiJet) && (ht < thr_HT);
    };

    for (size_t i = 0; i < back_leadLRJEt.size(); ++i) {
        if (failsAllBaselines(back_leadConeEt[i], back_4thConeEt[i], back_HT[i]))
            hBkgUnique->Fill(back_leadLRJEt[i], back_weight[i]);
    }
    for (size_t i = 0; i < sig_leadLRJEt.size(); ++i) {
        if (failsAllBaselines(sig_leadConeEt[i], sig_4thConeEt[i], sig_HT[i]))
            hSigUnique->Fill(sig_leadLRJEt[i]);
    }

    // Cumulative from high threshold down → passing rate/eff for threshold scan
    auto* hSigCum = hSigUnique->GetCumulative(false, "hSigUnique_cumul");
    auto* hBkgCum = hBkgUnique->GetCumulative(false, "hBkgUnique_cumul");

    // Total signal events (no baseline filter) for denominator — efficiency is
    // "fraction of all signal events uniquely selected by the LRJ trigger"
    const double totalSig = (double)sig_leadLRJEt.size();

    auto* hEff = (TH1*)hSigCum->Clone("hUniqueEff_vsThr");
    hEff->SetTitle(";Leading JetTagger LRJ E_{T} threshold [GeV];Unique Signal Efficiency");
    for (int ib = 1; ib <= nb; ++ib) {
        double eff = (totalSig > 0 ? hSigCum->GetBinContent(ib) / totalSig : 0.0);
        hEff->SetBinContent(ib, std::clamp(eff, 0.0, 1.0));
        hEff->SetBinError(ib, 0.0);
    }

    auto* hRate = (TH1*)hBkgCum->Clone("hUniqueRate_vsThr");
    hRate->SetTitle(";Leading JetTagger LRJ E_{T} threshold [GeV];Unique Background Rate [Hz]");

    // Use TGraph (not TGraphErrors): on a log-y axis ROOT silently drops any
    // TGraphErrors point whose lower error bar reaches ≤ 0, which would hide the
    // low-rate, low-efficiency tail where MC statistics are sparse.
    auto* g = new TGraph(nb);
    g->SetName("gUniqueRate_vsEff");
    g->SetTitle("Unique Trigger Rate vs Signal Efficiency;"
                "Signal (hh#rightarrow4b) Efficiency;Unique Background Rate [Hz]");
    for (int ib = 1; ib <= nb; ++ib) {
        g->SetPoint(ib - 1, hEff->GetBinContent(ib), hRate->GetBinContent(ib));
    }

    delete hSigUnique;
    delete hBkgUnique;
    delete hSigCum;
    delete hBkgCum;

    return {hEff, hRate, g};
}


// ---------- Draw ONE event to a canvas and save ----------
void DrawEventDisplay(const EventDisplayInputs& ev,
                      TCanvas& c,
                      double circleR = 1.0,
                      double labelDy  = 0.6) {
  if (!ev.heatmap) return;

  c.Clear();   // reuse the same canvas safely
  c.cd();

  // Heatmap
  ev.heatmap->GetZaxis()->SetTitle("E_{T} [GeV]");
  ev.heatmap->Draw("COLZ");

  // jFEX seeds: red, dashed
  for (const auto& p : ev.jFexSeeds) {
    TEllipse* e = new TEllipse(p.first, p.second, circleR, circleR);
    e->SetLineColor(kRed);
    e->SetLineWidth(2);
    e->SetFillStyle(0);
    e->SetLineStyle(2);   // dashed
    e->Draw("same");
  }

  // Additional SRJs: azure, dashed
  for (const auto& p : ev.additionalSRJs) {
    TEllipse* e = new TEllipse(p.first, p.second, circleR, circleR);
    e->SetLineColor(kAzure+2);
    e->SetLineWidth(2);
    e->SetFillStyle(0);
    e->SetLineStyle(2);   // dashed
    e->Draw("same");
  }

  // New seeds: green, solid + labels
  const size_t nlab = std::min(ev.newSeeds.size(), ev.newSeedsEt.size());
  for (size_t i = 0; i < ev.newSeeds.size(); ++i) {
    const auto& p = ev.newSeeds[i];
    TEllipse* e = new TEllipse(p.first, p.second, circleR, circleR);
    e->SetLineColor(kGreen+2);
    e->SetLineWidth(2);
    e->SetFillStyle(0);
    e->SetLineStyle(1);   // solid
    e->Draw("same");

    if (i < nlab) {
      TString lab = Form("#eta=%.2f, #phi=%.2f, E_{T}=%.1f GeV", p.first, p.second, ev.newSeedsEt[i]);
      TLatex lat;
      lat.SetTextSize(0.025);
      lat.SetTextColor(kBlack);
      lat.DrawLatex(p.first, p.second + labelDy, lab);
    }
  }

  c.Modified(); c.Update();
  if (!ev.outFile.IsNull()) c.SaveAs(ev.outFile);
}

// ---------- Draw MANY events (loop) ----------
void DrawManyEventDisplays(const std::vector<EventDisplayInputs>& events,
                           TCanvas& c,
                           double circleR = 1.0,
                           double labelDy  = 0.6) {
  for (const auto& ev : events) {
    DrawEventDisplay(ev, c, circleR, labelDy);
  }
}


// ---------- Standalone top ROC (no subplot), same styling, with legend + x-axis ----------
void SaveStandaloneROC(const char* cname,
                       const std::vector<TGraph*>& graphs,
                       TLegend* srcLegend,
                       const TString& outpath,
                       double ymin = 1.0, double ymax = 1e4) {
    if (graphs.empty() || !graphs[0]) return;

    TCanvas* c = new TCanvas(cname, cname, 700, 650);
    c->SetLogy();
    c->SetTicks(1, 1);

    // Margins: give more space for labels/titles
    c->SetLeftMargin(0.16);
    c->SetBottomMargin(0.16);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);

    // First graph
    TGraph* g0 = (TGraph*)graphs[0]->Clone(TString(cname) + "_g0");
    g0->SetTitle("ROC Curve;Signal Efficiency;Background Rejection (1/FPR)");
    g0->GetXaxis()->SetRangeUser(0.0, 1.0);
    //g0->GetYaxis()->SetRangeUser(ymin, ymax);

    // Axis label/title sizes
    g0->GetXaxis()->SetLabelSize(0.045);
    g0->GetXaxis()->SetTitleSize(0.055);
    g0->GetYaxis()->SetLabelSize(0.045);
    g0->GetYaxis()->SetTitleSize(0.055);
    g0->GetYaxis()->CenterTitle(true);

    g0->Draw("AL");

    for (size_t i = 1; i < graphs.size(); ++i) {
        if (!graphs[i]) continue;
        TGraph* gi = (TGraph*)graphs[i]->Clone(TString(cname) + Form("_g%zu", i));
        gi->Draw("L SAME");
    }

    // Legend: smaller, moved slightly down/left
    if (srcLegend) {
        TLegend* leg = (TLegend*)srcLegend->Clone(TString(cname) + "_legend");
        leg->SetX1NDC(0.58); leg->SetY1NDC(0.58);
        leg->SetX2NDC(0.88); leg->SetY2NDC(0.83);
        leg->SetTextSize(0.032);
        leg->SetBorderSize(0);   // cleaner look
        leg->SetFillStyle(0);    // transparent
        leg->Draw();
    }

    c->Modified(); c->Update();
    c->SaveAs(outpath);
}

// ------------------------------------------------------------
// Style + draw a stack of 10 histograms onto one canvas and
// save as a single-page PDF.
// ------------------------------------------------------------
void OverlayAndSave(TH1F* hists[], int n, const char* canvasName,
                    TString pdfOut, unsigned int fillStyle,
                    const char* drawOpt = "HIST")
{
    if (n <= 0 || !hists[0]) return;

    // Color palette to mimic your legend image:
    // JZ0 red, JZ1 green, JZ2 blue, JZ3 yellow, JZ4 magenta,
    // JZ5 cyan, JZ6 teal-ish, JZ7 violet, JZ8 light gray, JZ9 dark gray.
    const Color_t colors[10] = {
        kRed+1,      // JZ0
        kGreen+1,    // JZ1
        kBlue,       // JZ2
        kYellow+1,   // JZ3
        kMagenta+1,  // JZ4
        kCyan+1,     // JZ5
        kTeal+2,     // JZ6
        kViolet+1,   // JZ7
        kGray+1,     // JZ8
        kGray+3      // JZ9
    };

    TCanvas* c = new TCanvas(canvasName, canvasName, 900, 700);
    c->SetMargin(0.12, 0.22, 0.16, 0.06); // leave room for right-side legend
    c->SetLogy();

    // Build legend on the right (similar look to your screenshot)
    // (colored boxes, no border, transparent background)
    TLegend* leg = new TLegend(0.80, 0.15, 0.97, 0.92);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);

    // Determine a nice max so everything fits
    //double ymax = 0.0;

    for (int i = 0; i < n; ++i) {
        if (!hists[i]) continue;
        // Style
        const Color_t col = colors[i % 10];
        hists[i]->SetLineColor(col);
        hists[i]->SetLineWidth(2);
        hists[i]->SetFillColor(col);
        hists[i]->SetFillStyle(fillStyle); // solid box in legend
        hists[i]->GetXaxis()->SetTitleSize(0.045);
        hists[i]->GetYaxis()->SetTitleSize(0.045);
        hists[i]->GetXaxis()->SetLabelSize(0.040);
        hists[i]->GetYaxis()->SetLabelSize(0.040);
        hists[i]->SetMinimum(1e-7);
        hists[i]->SetMaximum(5e8);

        // Track max
        //if (hists[i]->GetMaximum() > ymax) ymax = hists[i]->GetMaximum();
    }

    // Draw first one to set axes
    //hists[0]->SetMaximum(ymax * 1.20);
    hists[n - 1]->Draw("HIST");

    // Draw the rest
    for (int i = n - 2; i >= 0; i--) {
        if (!hists[i]) continue;
        hists[i]->Draw(TString::Format("HIST SAME"));
    }

    // Add legend entries in order JZ0..JZ9 with colored boxes
    for (int i = 0; i < n; ++i) {
        if (!hists[i]) continue;
        const Color_t col = colors[i % 10];
        leg->AddEntry(hists[i], TString::Format("Slice JZ%d", i), "f")->SetFillColor(col);
    }
    leg->Draw();

    // after drawing all hists
    double x1 = gPad->GetUxmin(), x2 = gPad->GetUxmax();
    double y1 = 1e-7, y2 = 1e-7 * pow(10, 0.03);  // a very thin band above min
    TBox* cover = new TBox(x1, y1, x2, y2);
    cover->SetFillColor(kWhite);
    cover->SetLineColor(kWhite);
    cover->Draw("same");
    gPad->RedrawAxis();

    // Write the PDF
    c->SaveAs(pdfOut);

    // (optional) keep objects alive outside this function if needed
    // delete c; // uncomment if you manage object ownership elsewhere
}

void OverlayAndSaveStack(TH1F* hists[], int n, const char* canvasName,
                         TString pdfOut, unsigned int fillStyle,
                         const char* drawOpt = "HIST")
{
    if (n <= 0 || !hists) return;

    const Color_t colors[10] = { kRed+1, kGreen+1, kBlue, kYellow+1, kMagenta+1,
                                 kCyan+1, kTeal+2, kViolet+1, kGray+1, kGray+3 };

    TCanvas* c = new TCanvas(canvasName, canvasName, 900, 700);
    c->SetMargin(0.12, 0.22, 0.16, 0.06);
    c->SetLogy();

    TLegend* leg = new TLegend(0.80, 0.15, 0.97, 0.92);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.030);

    // Don't pass " ; ; " – it clears axis titles.
    THStack* hs = new THStack(TString::Format("%s_stack", canvasName), canvasName);

    int firstIdx = -1;
    for (int i = 0; i < n; ++i) {
        if (!hists[i]) continue;
        if (firstIdx < 0) firstIdx = i;

        const Color_t col = colors[i % 10];
        hists[i]->SetLineColor(col);
        hists[i]->SetLineWidth(2);
        hists[i]->SetFillColor(col);
        hists[i]->SetFillStyle(fillStyle);

        hs->Add(hists[i], drawOpt);
        leg->AddEntry(hists[i], TString::Format("Slice JZ%d", i), "f");
    }
    if (firstIdx < 0) return;

    // Draw once to create the internal histogram/axes
    hs->Draw(drawOpt);
    gPad->Update();

    // --- Set axis titles on the STACK (not on each TH1) ---
    if (hs->GetXaxis()) hs->GetXaxis()->SetTitle(hists[firstIdx]->GetXaxis()->GetTitle());
    if (hs->GetYaxis()) hs->GetYaxis()->SetTitle(hists[firstIdx]->GetYaxis()->GetTitle());
    if (hs->GetXaxis()) { hs->GetXaxis()->SetTitleSize(0.045); hs->GetXaxis()->SetLabelSize(0.040); }
    if (hs->GetYaxis()) { hs->GetYaxis()->SetTitleSize(0.045); hs->GetYaxis()->SetLabelSize(0.040); }

    // --- Control y-range on the STACK (not the components) ---
    const double ymin = 1e-7;
    hs->SetMinimum(ymin);                 // this is the one that matters for THStack
    const double ymax = hs->GetMaximum(); // after Draw()
    hs->SetMaximum((ymax > ymin ? ymax : ymin*10.0) * 1.20);

    leg->Draw();
    gPad->Modified();                     // make ROOT re-compute the pad
    gPad->Update();

    c->SaveAs(pdfOut);
}


struct GlobalRateEffOut {
  TGraphErrors* gRate_vsEff_combined; // frontier only (best eff per rate)

  // total (all categories combined)
  double bestEff;   // global total efficiency
  double bestRate;  // global total rate

  // thresholds at best point
  double bestEtCut_0;
  double bestEtCut_1;
  double bestEtCut_2;
  double bestMassCut_2;

  // per-category conditional efficiencies at best point
  // (efficiency within each subjet category)
  double bestEff0_cat;
  double bestEff1_cat;
  double bestEff2_cat;

  // per-category *global* contributions to signal efficiency
  // (these sum to bestEff)
  double bestEff0_tot;
  double bestEff1_tot;
  double bestEff2_tot;

  // per-category rates
  double bestRate0;
  double bestRate1;
  double bestRate2;
};



GlobalRateEffOut MakeCombinedRateVsEff_AllSubjets(
    const RateEffOut&   out0,
    const RateEffOut&   out1,
    const RateEff2DOut& out2D,
    TH1* sig0,        // signal hist for 0 subjets
    TH1* sig1,        // signal hist for 1 subjet
    TH2* sig2D,       // signal hist for >=2 subjets
    double maxRateHz = 1.0e4) // e.g. 10 kHz constraint
{
  if (!sig0 || !sig1 || !sig2D) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllSubjets: null signal hist");
  }

  const int nb0  = out0.hEff_vsThr->GetNbinsX();
  const int nb1  = out1.hEff_vsThr->GetNbinsX();
  const int nb2x = out2D.hEff_vsThr_vsR->GetNbinsX();
  const int nb2y = out2D.hEff_vsThr_vsR->GetNbinsY();

  const double nSig0 = sig0->Integral(1, nb0);
  const double nSig1 = sig1->Integral(1, nb1);
  const double nSig2 = sig2D->Integral(1, nb2x, 1, nb2y);
  const double totalSig = nSig0 + nSig1 + nSig2;

  std::cout << "nSig0,1,2: " << nSig0 << " , " << nSig1 << " , " << nSig2 << "\n";
  std::cout << "totalSig: " << totalSig << "\n";
  if (totalSig != 10000) {
    std::cout << "ERROR: not all signal included in histograms scanned over!" << "\n";
  }

  if (totalSig <= 0.0) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllSubjets: totalSig <= 0");
  }

  const double frac0 = nSig0 / totalSig;
  const double frac1 = nSig1 / totalSig;
  const double frac2 = nSig2 / totalSig;

  struct GlobalPoint {
    // global total eff
    double eff;

    // per-category conditional effs (within each category)
    double eff0_cat;
    double eff1_cat;
    double eff2_cat;

    // per-category global contributions (eff_cat * frac_cat)
    double eff0_tot;
    double eff1_tot;
    double eff2_tot;

    // rates
    double rate;    // total
    double rate0;
    double rate1;
    double rate2;

    double rateErr; // total stat error

    // thresholds
    double etCut0;
    double etCut1;
    double etCut2;
    double massCut2;
  };

  std::vector<GlobalPoint> allPoints;
  allPoints.reserve(nb0 * nb1 * nb2x * nb2y);

  // ---- (1) Enumerate all combinations, apply rate cut, store raw points ----
  for (int i0 = 1; i0 <= nb0; ++i0) {
    const double eff0_cat = out0.hEff_vsThr->GetBinContent(i0); // conditional eff in cat 0
    const double rate0    = out0.hRate_vsThr->GetBinContent(i0);
    const double err0     = out0.hRate_vsThr->GetBinError(i0);
    const double etCut0   = out0.hEff_vsThr->GetXaxis()->GetBinLowEdge(i0);

    for (int i1 = 1; i1 <= nb1; ++i1) {
      const double eff1_cat = out1.hEff_vsThr->GetBinContent(i1);
      const double rate1    = out1.hRate_vsThr->GetBinContent(i1);
      const double err1     = out1.hRate_vsThr->GetBinError(i1);
      const double etCut1   = out1.hEff_vsThr->GetXaxis()->GetBinLowEdge(i1);

      for (int ix2 = 1; ix2 <= nb2x; ++ix2) {
        for (int iy2 = 1; iy2 <= nb2y; ++iy2) {
          const double eff2_cat = out2D.hEff_vsThr_vsR->GetBinContent(ix2, iy2);
          const double rate2    = out2D.hRate_vsThr_vsR->GetBinContent(ix2, iy2);
          const double err2     = out2D.hRate_vsThr_vsR->GetBinError(ix2, iy2);
          const double etCut2   = out2D.hEff_vsThr_vsR->GetXaxis()->GetBinLowEdge(ix2);
          const double massCut2 = out2D.hEff_vsThr_vsR->GetYaxis()->GetBinLowEdge(iy2);

          // per-category global contributions
          const double eff0_tot = eff0_cat * frac0;
          const double eff1_tot = eff1_cat * frac1;
          const double eff2_tot = eff2_cat * frac2;
          const double effTot   = eff0_tot + eff1_tot + eff2_tot;

          const double rateTot = rate0 + rate1 + rate2;
          const double errTot  = std::sqrt(err0*err0 + err1*err1 + err2*err2);

          if (rateTot > maxRateHz) continue;

          GlobalPoint gp;
          gp.eff      = effTot;

          gp.eff0_cat = eff0_cat;
          gp.eff1_cat = eff1_cat;
          gp.eff2_cat = eff2_cat;

          gp.eff0_tot = eff0_tot;
          gp.eff1_tot = eff1_tot;
          gp.eff2_tot = eff2_tot;

          gp.rate     = rateTot;
          gp.rate0    = rate0;
          gp.rate1    = rate1;
          gp.rate2    = rate2;

          gp.rateErr  = errTot;
          gp.etCut0   = etCut0;
          gp.etCut1   = etCut1;
          gp.etCut2   = etCut2;
          gp.massCut2 = massCut2;

          allPoints.push_back(gp);
        }
      }
    }
  }

  // ---- (2) Build "best efficiency per rate" frontier ----------------------
  std::sort(allPoints.begin(), allPoints.end(),
            [](const GlobalPoint& a, const GlobalPoint& b) {
              if (a.rate < b.rate) return true;
              if (a.rate > b.rate) return false;
              return a.eff > b.eff; // for same rate, keep higher eff first
            });

  std::vector<GlobalPoint> frontier;
  frontier.reserve(allPoints.size());

  double bestEffSoFar = -1.0;
  const double eps = 1e-8;

  for (const auto& gp : allPoints) {
    if (gp.eff > bestEffSoFar + eps) {
      frontier.push_back(gp);
      bestEffSoFar = gp.eff;
    }
  }

  // ---- (3) Build TGraphErrors only from frontier points & pick best -------

  auto* gCombined = new TGraphErrors(frontier.size());
  gCombined->SetName("gRate_vsEff_all_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency;"
                      "Signal (hh#rightarrow4b) Efficiency (all categories combined);"
                      "Total Estimated Background Rate [Hz]");

  double bestEff   = -1.0;
  double bestRate  =  0.0;
  double bestEt0   =  0.0;
  double bestEt1   =  0.0;
  double bestEt2   =  0.0;
  double bestMass2 =  0.0;

  double bestEff0_cat = 0.0;
  double bestEff1_cat = 0.0;
  double bestEff2_cat = 0.0;

  double bestEff0_tot = 0.0;
  double bestEff1_tot = 0.0;
  double bestEff2_tot = 0.0;

  double bestRate0 = 0.0;
  double bestRate1 = 0.0;
  double bestRate2 = 0.0;

  for (size_t i = 0; i < frontier.size(); ++i) {
    const auto& gp = frontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if (gp.eff > bestEff) {
      bestEff   = gp.eff;
      bestRate  = gp.rate;
      bestEt0   = gp.etCut0;
      bestEt1   = gp.etCut1;
      bestEt2   = gp.etCut2;
      bestMass2 = gp.massCut2;

      bestEff0_cat = gp.eff0_cat;
      bestEff1_cat = gp.eff1_cat;
      bestEff2_cat = gp.eff2_cat;

      bestEff0_tot = gp.eff0_tot;
      bestEff1_tot = gp.eff1_tot;
      bestEff2_tot = gp.eff2_tot;

      bestRate0 = gp.rate0;
      bestRate1 = gp.rate1;
      bestRate2 = gp.rate2;
    }
  }

  GlobalRateEffOut out;
  out.gRate_vsEff_combined = gCombined;

  out.bestEff   = bestEff;
  out.bestRate  = bestRate;

  out.bestEtCut_0   = bestEt0;
  out.bestEtCut_1   = bestEt1;
  out.bestEtCut_2   = bestEt2;
  out.bestMassCut_2 = bestMass2;

  out.bestEff0_cat = bestEff0_cat;
  out.bestEff1_cat = bestEff1_cat;
  out.bestEff2_cat = bestEff2_cat;

  out.bestEff0_tot = bestEff0_tot;
  out.bestEff1_tot = bestEff1_tot;
  out.bestEff2_tot = bestEff2_tot;

  out.bestRate0 = bestRate0;
  out.bestRate1 = bestRate1;
  out.bestRate2 = bestRate2;

  return out;
}



struct Cat1DPoint {
  double eff_cat;   // efficiency within this category
  double rate_cat;  // rate in Hz
  double err_cat;   // stat error on rate
  double thrEt;     // Et threshold
};

struct Cat2DPoint {
  double eff_cat;
  double rate_cat;
  double err_cat;
  double thrEt;     // Et threshold
  double thrMass;   // mass threshold
};

struct Cat3DPoint {
  double eff_cat;
  double rate_cat;
  double err_cat;
  double thrEtSub;      // subleading Et threshold
  double thrMassLead;   // leading mass threshold
  double thrMassSub;    // subleading mass threshold
};

// Build frontier for 1D rate-vs-eff (RateEffOut) selection
static std::vector<Cat1DPoint>
BuildFrontier1D(const RateEffOut& out, double maxRateHz)
{
  const int nb = out.hEff_vsThr->GetNbinsX();
  std::vector<Cat1DPoint> pts;
  pts.reserve(nb);

  for (int i = 1; i <= nb; ++i) {
    const double eff  = out.hEff_vsThr ->GetBinContent(i);
    const double rate = out.hRate_vsThr->GetBinContent(i);
    const double err  = out.hRate_vsThr->GetBinError(i);
    if (rate > maxRateHz) continue;  // hopeless on its own

    const double thrEt = out.hEff_vsThr->GetXaxis()->GetBinLowEdge(i);
    pts.push_back({eff, rate, err, thrEt});
  }

  // Sort by rate ascending, and for equal rate, by efficiency descending
  std::sort(pts.begin(), pts.end(),
            [](const Cat1DPoint& a, const Cat1DPoint& b) {
              if (a.rate_cat < b.rate_cat) return true;
              if (a.rate_cat > b.rate_cat) return false;
              return a.eff_cat > b.eff_cat;
            });

  // Keep only frontier (monotonic in efficiency)
  std::vector<Cat1DPoint> frontier;
  frontier.reserve(pts.size());
  double bestEffSoFar = -1.0;
  const double eps = 1e-8;

  for (const auto& p : pts) {
    if (p.eff_cat > bestEffSoFar + eps) {
      frontier.push_back(p);
      bestEffSoFar = p.eff_cat;
    }
  }
  return frontier;
}

// Build frontier for 2D (Et,Mass) selection
static std::vector<Cat2DPoint>
BuildFrontier2D(const RateEff2DOut& out2D, double maxRateHz)
{
  TH2* hEff  = out2D.hEff_vsThr_vsR;
  TH2* hRate = out2D.hRate_vsThr_vsR;

  const int nbx = hEff->GetNbinsX();
  const int nby = hEff->GetNbinsY();

  std::vector<Cat2DPoint> pts;
  pts.reserve(nbx * nby);

  for (int ix = 1; ix <= nbx; ++ix) {
    for (int iy = 1; iy <= nby; ++iy) {
      const double eff  = hEff ->GetBinContent(ix, iy);
      const double rate = hRate->GetBinContent(ix, iy);
      const double err  = hRate->GetBinError  (ix, iy);
      if (rate > maxRateHz) continue;

      const double thrEt   = hEff->GetXaxis()->GetBinLowEdge(ix);
      const double thrMass = hEff->GetYaxis()->GetBinLowEdge(iy);

      pts.push_back({eff, rate, err, thrEt, thrMass});
    }
  }

  std::sort(pts.begin(), pts.end(),
            [](const Cat2DPoint& a, const Cat2DPoint& b) {
              if (a.rate_cat < b.rate_cat) return true;
              if (a.rate_cat > b.rate_cat) return false;
              return a.eff_cat > b.eff_cat;
            });

  std::vector<Cat2DPoint> frontier;
  frontier.reserve(pts.size());
  double bestEffSoFar = -1.0;
  const double eps = 1e-8;

  for (const auto& p : pts) {
    if (p.eff_cat > bestEffSoFar + eps) {
      frontier.push_back(p);
      bestEffSoFar = p.eff_cat;
    }
  }
  return frontier;
}

// Build frontier for 3D (Et_sub, m_lead, m_sub) selection
static std::vector<Cat3DPoint>
BuildFrontier3D(const RateEff3DOut& out3D, double maxRateHz)
{
  TH3* hEff  = out3D.hEff_vsThr3D;
  TH3* hRate = out3D.hRate_vsThr3D;

  const int nbx = hEff->GetNbinsX();
  const int nby = hEff->GetNbinsY();
  const int nbz = hEff->GetNbinsZ();

  std::vector<Cat3DPoint> pts;
  pts.reserve(nbx * nby * nbz);

  for (int ix = 1; ix <= nbx; ++ix) {
    for (int iy = 1; iy <= nby; ++iy) {
      for (int iz = 1; iz <= nbz; ++iz) {
        const double eff  = hEff ->GetBinContent(ix, iy, iz);
        const double rate = hRate->GetBinContent(ix, iy, iz);
        const double err  = hRate->GetBinError  (ix, iy, iz);
        if (rate > maxRateHz) continue;

        const double thrEtSub    = hEff->GetXaxis()->GetBinLowEdge(ix);
        const double thrMassLead = hEff->GetYaxis()->GetBinLowEdge(iy);
        const double thrMassSub  = hEff->GetZaxis()->GetBinLowEdge(iz);

        pts.push_back({eff, rate, err, thrEtSub, thrMassLead, thrMassSub});
      }
    }
  }

  std::sort(pts.begin(), pts.end(),
            [](const Cat3DPoint& a, const Cat3DPoint& b) {
              if (a.rate_cat < b.rate_cat) return true;
              if (a.rate_cat > b.rate_cat) return false;
              return a.eff_cat > b.eff_cat;
            });

  std::vector<Cat3DPoint> frontier;
  frontier.reserve(pts.size());
  double bestEffSoFar = -1.0;
  const double eps = 1e-8;

  for (const auto& p : pts) {
    if (p.eff_cat > bestEffSoFar + eps) {
      frontier.push_back(p);
      bestEffSoFar = p.eff_cat;
    }
  }
  return frontier;
}



struct GlobalRateEffOut5 {
  TGraphErrors* gRate_vsEff_combined; // frontier only (best eff per rate)

  // total (all 5 categories combined)
  double bestEff;   // global total efficiency
  double bestRate;  // global total rate

  // thresholds at best point
  //  (0) 0/1-subjet selection, leading Et scan
  double bestEtCut_0_lead;
  double bestMassCut_0_lead = 0.0; // non-zero only in Cat0Mass variant
  //  (1) 0/1-subjet selection, subleading Et scan
  double bestEtCut_0_sub;
  //  (2) >=2 lead subjets, leading Et vs mass
  double bestEtCut_lead2;
  double bestMassCut_lead2;
  //  (3) >=2 subleading subjets, subleading Et vs mass
  double bestEtCut_sub2;
  double bestMassCut_sub2;
  //  (4) >=2 lead & >=2 subleading subjets, 3D Et_sub vs m_lead vs m_sub
  double bestEtCut_3D_sub;
  double bestMassCut_3D_lead;
  double bestMassCut_3D_sub;

  // per-category conditional efficiencies (within each category)
  double bestEff_cat[5]; // eff within that category only

  // per-category global contributions to efficiency (sum to bestEff)
  double bestEff_tot[5]; // eff_cat * frac_cat

  // fraction of total signal events in each category (sum to 1)
  double fractionEventsPerCat[5];

  // per-category rates
  double bestRate_cat[5]; // Hz
};

// Helper structs & functions for the 5-category combination
namespace {

  struct GlobalPoint {
    double eff;            // global total efficiency

    double eff_cat[5];     // per-category conditional efficiencies
    double eff_tot[5];     // per-category global contributions

    double rate;           // total rate
    double rate_cat[5];    // per-category rates

    double rateErr;        // total stat error on rate

    // thresholds
    double etCut0_lead;
    double massCut0_lead = 0.0; // non-zero only in Cat0Mass variant
    double etCut0_sub;

    double etCut_lead2;
    double massCut_lead2;

    double etCut_sub2;
    double massCut_sub2;

    double etCut_3D_sub;
    double massCut_3D_lead;
    double massCut_3D_sub;
  };

  // Maintain a global (rate,eff) frontier incrementally
  void UpdateGlobalFrontier(std::vector<GlobalPoint>& frontier,
                            const GlobalPoint& gp)
  {
    const double eps = 1e-8;

    // 1) If gp is dominated by an existing frontier point, drop it.
    // Dominated means: existing has <= rate and >= eff.
    for (const auto& f : frontier) {
      if (f.rate <= gp.rate + eps && f.eff >= gp.eff - eps) {
        return;  // gp adds nothing new
      }
    }

    // 2) Remove any frontier points dominated by gp:
    // gp has <= rate and >= eff.
    frontier.erase(
      std::remove_if(frontier.begin(), frontier.end(),
        [&](const GlobalPoint& f){
          return (gp.rate <= f.rate + eps && gp.eff >= f.eff - eps);
        }),
      frontier.end()
    );

    // 3) Insert gp in sorted order by rate (then eff desc).
    auto it = std::upper_bound(
        frontier.begin(), frontier.end(), gp,
        [](const GlobalPoint& a, const GlobalPoint& b) {
          if (a.rate < b.rate) return true;
          if (a.rate > b.rate) return false;
          return a.eff > b.eff;
        }
    );
    frontier.insert(it, gp);
  }

  // Generic helper: keep only frontier points with rate in [minRate, maxRate]
  template <typename T>
  std::vector<T> FilterFrontierByRate(const std::vector<T>& in,
                                      double                minRate,
                                      double                maxRate)
  {
    std::vector<T> out;
    out.reserve(in.size());
    for (const auto& p : in) {
      if (p.rate_cat >= minRate && p.rate_cat <= maxRate) {
        out.push_back(p);
      }
    }
    return out;
  }

} // anonymous namespace


// Designed for 5 separate selections depending on the number of subjets
GlobalRateEffOut5 MakeCombinedRateVsEff_AllFive(
    const RateEffOut&   out0_leadEt,   // 1D: leading Et (0/1 subjets)
    const RateEffOut&   out0_subEt,    // 1D: subleading Et (0/1 subjets)
    const RateEff2DOut& out2D_lead2,   // 2D: leading Et vs mass (>=2 lead subjets)
    const RateEff2DOut& out2D_sub2,    // 2D: subleading Et vs mass (>=2 subl subjets)
    const RateEff3DOut& out3D_both2,   // 3D: subleading Et vs m_lead vs m_sub (>=2 lead & subl)
    TH1* sig0_leadEt,                  // signal hist for 1D leading Et
    TH1* sig0_subEt,                   // signal hist for 1D subleading Et
    TH2* sig2D_lead2,                  // signal hist for 2D leading (Et,mass)
    TH2* sig2D_sub2,                   // signal hist for 2D subleading (Et,mass)
    TH3* sig3D_both2,                  // signal hist for 3D (Et_sub,m_lead,m_sub)
    double maxRateHz,                  // e.g. 10 kHz constraint
    double maxRateHzPrint                )
{
  // Only consider per-category frontier points with rate in [minRateHz, maxRateHz]
  const double minRateHz = 10.0;

  // Basic null checks
  if (!sig0_leadEt || !sig0_subEt || !sig2D_lead2 || !sig2D_sub2 || !sig3D_both2) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: null signal hist");
  }

  if (!out0_leadEt.hEff_vsThr || !out0_leadEt.hRate_vsThr ||
      !out0_subEt .hEff_vsThr || !out0_subEt .hRate_vsThr ||
      !out2D_lead2.hEff_vsThr_vsR || !out2D_lead2.hRate_vsThr_vsR ||
      !out2D_sub2 .hEff_vsThr_vsR || !out2D_sub2 .hRate_vsThr_vsR ||
      !out3D_both2.hEff_vsThr3D  || !out3D_both2.hRate_vsThr3D) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: one or more RateEff*Out hists are null");
  }

  // --- (0) Signal fractions per category -----------------------------------
  const int nb0L  = out0_leadEt.hEff_vsThr->GetNbinsX();
  const int nb0S  = out0_subEt .hEff_vsThr->GetNbinsX();
  const int nb2Lx = out2D_lead2.hEff_vsThr_vsR->GetNbinsX();
  const int nb2Ly = out2D_lead2.hEff_vsThr_vsR->GetNbinsY();
  const int nb2Sx = out2D_sub2 .hEff_vsThr_vsR->GetNbinsX();
  const int nb2Sy = out2D_sub2 .hEff_vsThr_vsR->GetNbinsY();
  const int nb3X  = out3D_both2.hEff_vsThr3D->GetNbinsX();
  const int nb3Y  = out3D_both2.hEff_vsThr3D->GetNbinsY();
  const int nb3Z  = out3D_both2.hEff_vsThr3D->GetNbinsZ();

  const double nSig0L = sig0_leadEt->Integral(1, nb0L);
  const double nSig0S = sig0_subEt ->Integral(1, nb0S);
  const double nSig2L = sig2D_lead2->Integral(1, nb2Lx, 1, nb2Ly);
  const double nSig2S = sig2D_sub2 ->Integral(1, nb2Sx, 1, nb2Sy);
  const double nSig3D = sig3D_both2->Integral(1, nb3X, 1, nb3Y, 1, nb3Z);

  const double totalSig = nSig0L + nSig0S + nSig2L + nSig2S + nSig3D;

  std::cout << "[MakeCombinedRateVsEff_AllFive] nSig0L,0S,2L,2S,3D: "
            << nSig0L << " , " << nSig0S << " , "
            << nSig2L << " , " << nSig2S << " , "
            << nSig3D << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive] totalSig: " << totalSig << "\n";

  if (totalSig <= 0.0) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: totalSig <= 0");
  }

  const double frac0L = nSig0L / totalSig;
  const double frac0S = nSig0S / totalSig;
  const double frac2L = nSig2L / totalSig;
  const double frac2S = nSig2S / totalSig;
  const double frac3D = nSig3D / totalSig;

  // --- (1) Build per-category frontiers -----------------------------------
  auto front0L_raw = BuildFrontier1D(out0_leadEt, maxRateHz);
  auto front0S_raw = BuildFrontier1D(out0_subEt , maxRateHz);
  auto front2L_raw = BuildFrontier2D(out2D_lead2, maxRateHz);
  auto front2S_raw = BuildFrontier2D(out2D_sub2 , maxRateHz);
  auto front3D_raw = BuildFrontier3D(out3D_both2, maxRateHz);

  // Further restrict to per-category rate in [minRateHz, maxRateHz]
  auto front0L = FilterFrontierByRate(front0L_raw, minRateHz, maxRateHz);
  auto front0S = FilterFrontierByRate(front0S_raw, minRateHz, maxRateHz);
  auto front2L = FilterFrontierByRate(front2L_raw, minRateHz, maxRateHz);
  auto front2S = FilterFrontierByRate(front2S_raw, minRateHz, maxRateHz);
  auto front3D = FilterFrontierByRate(front3D_raw, minRateHz, maxRateHz);

  std::cout << "[MakeCombinedRateVsEff_AllFive] raw frontier sizes: "
            << "0L=" << front0L_raw.size()
            << ", 0S=" << front0S_raw.size()
            << ", 2L=" << front2L_raw.size()
            << ", 2S=" << front2S_raw.size()
            << ", 3D=" << front3D_raw.size() << "\n";

  std::cout << "[MakeCombinedRateVsEff_AllFive] filtered ("
            << minRateHz << "–" << maxRateHz << " Hz) frontier sizes: "
            << "0L=" << front0L.size()
            << ", 0S=" << front0S.size()
            << ", 2L=" << front2L.size()
            << ", 2S=" << front2S.size()
            << ", 3D=" << front3D.size() << "\n";

    // -------------------------------------------------------------------------
    // OPTION: completely disable the (1) 0/1-subjets subleading Et category
    // in the *numerator* (rate/eff contributions), but KEEP its signal events
    // in the denominator via totalSig (i.e. keep frac0S as computed above).
    // -------------------------------------------------------------------------
    const bool disableCat1_subEt = true;

    if (disableCat1_subEt) {
      std::cerr << "[MakeCombinedRateVsEff_AllFive] INFO: disabling category (1) out0_subEt "
                << "in combination (eff/rate set to 0), but keeping its signal fraction in denominator.\n";

      // Force the category-1 frontier to a single dummy point (no contribution).
      front0S.clear();
      front0S.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
    }

  // If a category has *no* usable points after filtering, treat it as "not used":
  // give it a single dummy point with eff=0, rate=0 so it contributes nothing.
  if (front0L.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 0L frontier empty, using dummy point (no contribution).\n";
    front0L.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }
  if (front0S.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 0S frontier empty, using dummy point (no contribution).\n";
    front0S.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }
  if (front2L.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 2L frontier empty, using dummy point (no contribution).\n";
    front2L.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  }
  if (front2S.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 2S frontier empty, using dummy point (no contribution).\n";
    front2S.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  }
  if (front3D.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 3D frontier empty, using dummy point (no contribution).\n";
    front3D.push_back(Cat3DPoint{0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
  }

  // --- (2) Enumerate combinations over *filtered frontier* points only -----
  std::vector<GlobalPoint> globalFrontier;

  // We assume each frontier is sorted by rate ascending (as in BuildFrontier*).
  for (const auto& p0L : front0L) {
    const double eff0L_cat = p0L.eff_cat;
    const double rate0L    = p0L.rate_cat;
    const double err0L     = p0L.err_cat;
    const double etCut0L   = p0L.thrEt;

    for (const auto& p0S : front0S) {
      const double eff0S_cat = p0S.eff_cat;
      const double rate0S    = p0S.rate_cat;
      const double err0S     = p0S.err_cat;
      const double etCut0S   = p0S.thrEt;

      const double rate01 = rate0L + rate0S;
      if (rate01 > maxRateHz) break; // front0S sorted by rate

      for (const auto& p2L : front2L) {
        const double eff2L_cat = p2L.eff_cat;
        const double rate2L    = p2L.rate_cat;
        const double err2L     = p2L.err_cat;
        const double etCut2L   = p2L.thrEt;
        const double massCut2L = p2L.thrMass;

        const double rate012 = rate01 + rate2L;
        if (rate012 > maxRateHz) break; // front2L sorted by rate

        for (const auto& p2S : front2S) {
          const double eff2S_cat = p2S.eff_cat;
          const double rate2S    = p2S.rate_cat;
          const double err2S     = p2S.err_cat;
          const double etCut2S   = p2S.thrEt;
          const double massCut2S = p2S.thrMass;

          const double rate0123 = rate012 + rate2S;
          if (rate0123 > maxRateHz) break; // front2S sorted by rate

          for (const auto& p3D : front3D) {
            const double eff3D_cat = p3D.eff_cat;
            const double rate3D    = p3D.rate_cat;
            const double err3D     = p3D.err_cat;
            const double etCut3D_sub    = p3D.thrEtSub;
            const double massCut3D_lead = p3D.thrMassLead;
            const double massCut3D_sub  = p3D.thrMassSub;

            const double rateTot = rate0123 + rate3D;
            if (rateTot > maxRateHz) break; // front3D sorted by rate

            // per-category global contributions
            const double eff0L_tot = eff0L_cat * frac0L;
            const double eff0S_tot = eff0S_cat * frac0S;
            const double eff2L_tot = eff2L_cat * frac2L;
            const double eff2S_tot = eff2S_cat * frac2S;
            const double eff3D_tot = eff3D_cat * frac3D;

            const double effTot =
                eff0L_tot + eff0S_tot + eff2L_tot + eff2S_tot + eff3D_tot;

            const double errTot =
                std::sqrt(err0L*err0L + err0S*err0S +
                          err2L*err2L + err2S*err2S + err3D*err3D);

            GlobalPoint gp;
            gp.eff = effTot;

            gp.eff_cat[0] = eff0L_cat;
            gp.eff_cat[1] = eff0S_cat;
            gp.eff_cat[2] = eff2L_cat;
            gp.eff_cat[3] = eff2S_cat;
            gp.eff_cat[4] = eff3D_cat;

            gp.eff_tot[0] = eff0L_tot;
            gp.eff_tot[1] = eff0S_tot;
            gp.eff_tot[2] = eff2L_tot;
            gp.eff_tot[3] = eff2S_tot;
            gp.eff_tot[4] = eff3D_tot;

            gp.rate        = rateTot;
            gp.rate_cat[0] = rate0L;
            gp.rate_cat[1] = rate0S;
            gp.rate_cat[2] = rate2L;
            gp.rate_cat[3] = rate2S;
            gp.rate_cat[4] = rate3D;

            gp.rateErr = errTot;

            gp.etCut0_lead      = etCut0L;
            gp.etCut0_sub       = etCut0S;
            gp.etCut_lead2      = etCut2L;
            gp.massCut_lead2    = massCut2L;
            gp.etCut_sub2       = etCut2S;
            gp.massCut_sub2     = massCut2S;
            gp.etCut_3D_sub     = etCut3D_sub;
            gp.massCut_3D_lead  = massCut3D_lead;
            gp.massCut_3D_sub   = massCut3D_sub;

            UpdateGlobalFrontier(globalFrontier, gp);
          }
        }
      }
    }
  }

  std::cout << "[MakeCombinedRateVsEff_AllFive] global frontier size: "
            << globalFrontier.size() << "\n";

  // --- (3) Build TGraphErrors from globalFrontier & pick best point -------
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency;"
                      "Signal (hh#rightarrow4b) Efficiency (all 5 selections);"
                      "Total Estimated Background Rate [Hz]");

  GlobalRateEffOut5 out{};
  out.gRate_vsEff_combined = gCombined;

  // store signal fractions for legend
  out.fractionEventsPerCat[0] = frac0L;
  out.fractionEventsPerCat[1] = frac0S;
  out.fractionEventsPerCat[2] = frac2L;
  out.fractionEventsPerCat[3] = frac2S;
  out.fractionEventsPerCat[4] = frac3D;

  out.bestEff  = 0.0;  // default: no selection → eff=0
  out.bestRate = 0.0;  // default: rate=0

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if(gp.rate > maxRateHzPrint) continue; // ensure that the printed values are for a rate of the print value (10kHz)

    if (gp.eff > out.bestEff) {
      out.bestEff = gp.eff;
      out.bestRate = gp.rate;

      out.bestEtCut_0_lead    = gp.etCut0_lead;
      out.bestEtCut_0_sub     = gp.etCut0_sub;
      out.bestEtCut_lead2     = gp.etCut_lead2;
      out.bestMassCut_lead2   = gp.massCut_lead2;
      out.bestEtCut_sub2      = gp.etCut_sub2;
      out.bestMassCut_sub2    = gp.massCut_sub2;
      out.bestEtCut_3D_sub    = gp.etCut_3D_sub;
      out.bestMassCut_3D_lead = gp.massCut_3D_lead;
      out.bestMassCut_3D_sub  = gp.massCut_3D_sub;

      for (int c = 0; c < 5; ++c) {
        out.bestEff_cat[c]  = gp.eff_cat[c];
        out.bestEff_tot[c]  = gp.eff_tot[c];
        out.bestRate_cat[c] = gp.rate_cat[c];
      }
    }
  }

  return out;
}

// Designed for 5 separate selections depending on the number of subjets
GlobalRateEffOut5 MakeCombinedRateVsEff_AllFive_NSubjetiness(
    const RateEffOut&   out0_leadEt,   // 1D: leading Et (0/1 subjets)
    const RateEffOut&   out0_subEt,    // 1D: subleading Et (0/1 subjets)
    const RateEff2DOut& out2D_lead2,   // 2D: leading Et vs mass (>=2 lead subjets)
    const RateEff2DOut& out2D_sub2,    // 2D: subleading Et vs mass (>=2 subl subjets)
    const RateEff2DOut& out2D_both2,   // 3D: subleading Et vs m_lead vs m_sub (>=2 lead & subl)
    TH1* sig0_leadEt,                  // signal hist for 1D leading Et
    TH1* sig0_subEt,                   // signal hist for 1D subleading Et
    TH2* sig2D_lead2,                  // signal hist for 2D leading (Et,mass)
    TH2* sig2D_sub2,                   // signal hist for 2D subleading (Et,mass)
    TH2* sig2D_both2,                  // signal hist for 3D (Et_sub,m_lead,m_sub)
    double maxRateHz,                  // e.g. 10 kHz constraint
    double maxRateHzPrint                )
{
  // Only consider per-category frontier points with rate in [minRateHz, maxRateHz]
  const double minRateHz = 500.0;

  // Basic null checks
  if (!sig0_leadEt || !sig0_subEt || !sig2D_lead2 || !sig2D_sub2 || !sig2D_both2) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: null signal hist");
  }

  if (!out0_leadEt.hEff_vsThr || !out0_leadEt.hRate_vsThr ||
      !out0_subEt .hEff_vsThr || !out0_subEt .hRate_vsThr ||
      !out2D_lead2.hEff_vsThr_vsR || !out2D_lead2.hRate_vsThr_vsR ||
      !out2D_sub2 .hEff_vsThr_vsR || !out2D_sub2 .hRate_vsThr_vsR ||
      !out2D_both2.hEff_vsThr_vsR  || !out2D_both2.hRate_vsThr_vsR) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: one or more RateEff*Out hists are null");
  }

  // --- (0) Signal fractions per category -----------------------------------
  const int nb0L  = out0_leadEt.hEff_vsThr->GetNbinsX();
  const int nb0S  = out0_subEt .hEff_vsThr->GetNbinsX();
  const int nb2Lx = out2D_lead2.hEff_vsThr_vsR->GetNbinsX();
  const int nb2Ly = out2D_lead2.hEff_vsThr_vsR->GetNbinsY();
  const int nb2Sx = out2D_sub2 .hEff_vsThr_vsR->GetNbinsX();
  const int nb2Sy = out2D_sub2 .hEff_vsThr_vsR->GetNbinsY();
  const int nb2BX  = out2D_both2.hEff_vsThr_vsR->GetNbinsX();
  const int nb2BY  = out2D_both2.hEff_vsThr_vsR->GetNbinsY();


  const double nSig0L = sig0_leadEt->Integral(1, nb0L);
  const double nSig0S = sig0_subEt ->Integral(1, nb0S);
  const double nSig2L = sig2D_lead2->Integral(1, nb2Lx, 1, nb2Ly);

  const double nSig2S = sig2D_sub2 ->Integral(1, nb2Sx, 1, nb2Sy);
  const double nSig2Both = sig2D_both2->Integral(1, nb2BX, 1, nb2BY);

  const double totalSig = nSig0L + nSig0S + nSig2L + nSig2S + nSig2Both;

  std::cout << "[MakeCombinedRateVsEff_AllFive] nSig0L,0S,2L,2S,both: "
            << nSig0L << " , " << nSig0S << " , "
            << nSig2L << " , " << nSig2S << " , "
            << nSig2Both << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive] totalSig: " << totalSig << "\n";

  if (totalSig <= 0.0) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive: totalSig <= 0");
  }

  const double frac0L = nSig0L / totalSig;
  const double frac0S = nSig0S / totalSig;
  const double frac2L = nSig2L / totalSig;
  const double frac2S = nSig2S / totalSig;
  const double frac3D = nSig2Both / totalSig;

  // --- (1) Build per-category frontiers -----------------------------------
  auto front0L_raw = BuildFrontier1D(out0_leadEt, maxRateHz);
  auto front0S_raw = BuildFrontier1D(out0_subEt , maxRateHz);
  auto front2L_raw = BuildFrontier2D(out2D_lead2, maxRateHz);
  auto front2S_raw = BuildFrontier2D(out2D_sub2 , maxRateHz);
  auto front2D_raw = BuildFrontier2D(out2D_both2, maxRateHz);

  // Further restrict to per-category rate in [minRateHz, maxRateHz]
  auto front0L = FilterFrontierByRate(front0L_raw, minRateHz, maxRateHz);
  auto front0S = FilterFrontierByRate(front0S_raw, minRateHz, maxRateHz);
  auto front2L = FilterFrontierByRate(front2L_raw, minRateHz, maxRateHz);
  auto front2S = FilterFrontierByRate(front2S_raw, minRateHz, maxRateHz);
  auto front2D = FilterFrontierByRate(front2D_raw, minRateHz, maxRateHz);

  std::cout << "[MakeCombinedRateVsEff_AllFive] raw frontier sizes: "
            << "0L=" << front0L_raw.size()
            << ", 0S=" << front0S_raw.size()
            << ", 2L=" << front2L_raw.size()
            << ", 2S=" << front2S_raw.size()
            << ", 3D=" << front2D_raw.size() << "\n";

  std::cout << "[MakeCombinedRateVsEff_AllFive] filtered ("
            << minRateHz << "–" << maxRateHz << " Hz) frontier sizes: "
            << "0L=" << front0L.size()
            << ", 0S=" << front0S.size()
            << ", 2L=" << front2L.size()
            << ", 2S=" << front2S.size()
            << ", 3D=" << front2D.size() << "\n";

    // -------------------------------------------------------------------------
    // OPTION: completely disable the (1) 0/1-subjets subleading Et category
    // in the *numerator* (rate/eff contributions), but KEEP its signal events
    // in the denominator via totalSig (i.e. keep frac0S as computed above).
    // -------------------------------------------------------------------------
    const bool disableCat1_subEt = true;

    if (disableCat1_subEt) {
      std::cerr << "[MakeCombinedRateVsEff_AllFive] INFO: disabling category (1) out0_subEt "
                << "in combination (eff/rate set to 0), but keeping its signal fraction in denominator.\n";

      // Force the category-1 frontier to a single dummy point (no contribution).
      front0S.clear();
      front0S.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
    }

  // If a category has *no* usable points after filtering, treat it as "not used":
  // give it a single dummy point with eff=0, rate=0 so it contributes nothing.
  if (front0L.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 0L frontier empty, using dummy point (no contribution).\n";
    front0L.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }
  if (front0S.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 0S frontier empty, using dummy point (no contribution).\n";
    front0S.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }
  if (front2L.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 2L frontier empty, using dummy point (no contribution).\n";
    front2L.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  }
  if (front2S.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 2S frontier empty, using dummy point (no contribution).\n";
    front2S.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  }
  if (front2D.empty()) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive] WARNING: 3D frontier empty, using dummy point (no contribution).\n";
    front2D.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  }

  // --- (2) Enumerate combinations over *filtered frontier* points only -----
  std::vector<GlobalPoint> globalFrontier;

  // We assume each frontier is sorted by rate ascending (as in BuildFrontier*).
  for (const auto& p0L : front0L) {
    const double eff0L_cat = p0L.eff_cat;
    const double rate0L    = p0L.rate_cat;
    const double err0L     = p0L.err_cat;
    const double etCut0L   = p0L.thrEt;

    for (const auto& p0S : front0S) {
      const double eff0S_cat = p0S.eff_cat;
      const double rate0S    = p0S.rate_cat;
      const double err0S     = p0S.err_cat;
      const double etCut0S   = p0S.thrEt;

      const double rate01 = rate0L + rate0S;
      if (rate01 > maxRateHz) break; // front0S sorted by rate

      for (const auto& p2L : front2L) {
        const double eff2L_cat = p2L.eff_cat;
        const double rate2L    = p2L.rate_cat;
        const double err2L     = p2L.err_cat;
        const double etCut2L   = p2L.thrEt;
        const double massCut2L = p2L.thrMass;

        const double rate012 = rate01 + rate2L;
        if (rate012 > maxRateHz) break; // front2L sorted by rate

        for (const auto& p2S : front2S) {
          const double eff2S_cat = p2S.eff_cat;
          const double rate2S    = p2S.rate_cat;
          const double err2S     = p2S.err_cat;
          const double etCut2S   = p2S.thrEt;
          const double massCut2S = p2S.thrMass;

          const double rate0123 = rate012 + rate2S;
          if (rate0123 > maxRateHz) break; // front2S sorted by rate

          for (const auto& p3D : front2D) {
            const double eff3D_cat = p3D.eff_cat;
            const double rate3D    = p3D.rate_cat;
            const double err3D     = p3D.err_cat;
            const double etCut3D_sub    = p3D.thrEt;
            const double massCut3D_lead = p3D.thrMass;

            const double rateTot = rate0123 + rate3D;
            if (rateTot > maxRateHz) break; // front3D sorted by rate

            // per-category global contributions
            const double eff0L_tot = eff0L_cat * frac0L;
            const double eff0S_tot = eff0S_cat * frac0S;
            const double eff2L_tot = eff2L_cat * frac2L;
            const double eff2S_tot = eff2S_cat * frac2S;
            const double eff3D_tot = eff3D_cat * frac3D;

            const double effTot =
                eff0L_tot + eff0S_tot + eff2L_tot + eff2S_tot + eff3D_tot;

            const double errTot =
                std::sqrt(err0L*err0L + err0S*err0S +
                          err2L*err2L + err2S*err2S + err3D*err3D);

            GlobalPoint gp;
            gp.eff = effTot;

            gp.eff_cat[0] = eff0L_cat;
            gp.eff_cat[1] = eff0S_cat;
            gp.eff_cat[2] = eff2L_cat;
            gp.eff_cat[3] = eff2S_cat;
            gp.eff_cat[4] = eff3D_cat;

            gp.eff_tot[0] = eff0L_tot;
            gp.eff_tot[1] = eff0S_tot;
            gp.eff_tot[2] = eff2L_tot;
            gp.eff_tot[3] = eff2S_tot;
            gp.eff_tot[4] = eff3D_tot;

            gp.rate        = rateTot;
            gp.rate_cat[0] = rate0L;
            gp.rate_cat[1] = rate0S;
            gp.rate_cat[2] = rate2L;
            gp.rate_cat[3] = rate2S;
            gp.rate_cat[4] = rate3D;

            gp.rateErr = errTot;

            gp.etCut0_lead      = etCut0L;
            gp.etCut0_sub       = etCut0S;
            gp.etCut_lead2      = etCut2L;
            gp.massCut_lead2    = massCut2L;
            gp.etCut_sub2       = etCut2S;
            gp.massCut_sub2     = massCut2S;
            gp.etCut_3D_sub     = etCut3D_sub;

            UpdateGlobalFrontier(globalFrontier, gp);
          }
        }
      }
    }
  }

  std::cout << "[MakeCombinedRateVsEff_AllFive] global frontier size: "
            << globalFrontier.size() << "\n";

  // --- (3) Build TGraphErrors from globalFrontier & pick best point -------
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency;"
                      "Signal (hh#rightarrow4b) Efficiency (all 5 selections);"
                      "Total Estimated Background Rate [Hz]");

  GlobalRateEffOut5 out{};
  out.gRate_vsEff_combined = gCombined;

  // store signal fractions for legend
  out.fractionEventsPerCat[0] = frac0L;
  out.fractionEventsPerCat[1] = frac0S;
  out.fractionEventsPerCat[2] = frac2L;
  out.fractionEventsPerCat[3] = frac2S;
  out.fractionEventsPerCat[4] = frac3D;

  out.bestEff  = 0.0;  // default: no selection → eff=0
  out.bestRate = 0.0;  // default: rate=0

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if(gp.rate > maxRateHzPrint) continue; // ensure that the printed values are for a rate of the print value (10kHz)

    if (gp.eff > out.bestEff) {
      out.bestEff = gp.eff;
      out.bestRate = gp.rate;

      out.bestEtCut_0_lead    = gp.etCut0_lead;
      out.bestEtCut_0_sub     = gp.etCut0_sub;
      out.bestEtCut_lead2     = gp.etCut_lead2;
      out.bestMassCut_lead2   = gp.massCut_lead2;
      out.bestEtCut_sub2      = gp.etCut_sub2;
      out.bestMassCut_sub2    = gp.massCut_sub2;
      out.bestEtCut_3D_sub    = gp.etCut_3D_sub;
      out.bestMassCut_3D_lead = gp.massCut_3D_lead;
      out.bestMassCut_3D_sub  = gp.massCut_3D_sub;

      for (int c = 0; c < 5; ++c) {
        out.bestEff_cat[c]  = gp.eff_cat[c];
        out.bestEff_tot[c]  = gp.eff_tot[c];
        out.bestRate_cat[c] = gp.rate_cat[c];
      }
    }
  }

  return out;
}

// Variant of MakeCombinedRateVsEff_AllFive_NSubjetiness that also applies a
// 2D (ET + constituent mass) scan to category 0 (1 cone subjet on both LRJs).
GlobalRateEffOut5 MakeCombinedRateVsEff_AllFive_NSubjetiness_Cat0Mass(
    const RateEff2DOut& out2D_cat0,  // 2D: leading Et vs constituent mass (cat0: 1 lead & 1 subl subjet)
    const RateEffOut&   out1_subEt,  // 1D: subleading Et (cat1: 0/1 subjets) — disabled in combination
    const RateEff2DOut& out2D_cat2,  // 2D: leading Et vs mass  (cat2: lead>=2, subl<2)
    const RateEff2DOut& out2D_cat3,  // 2D: subleading Et vs mass (cat3: subl>=2, lead<2)
    const RateEff2DOut& out2D_cat4,  // 2D: subleading Et vs avg mass (cat4: both>=2)
    TH2* sig2D_cat0,                 // signal hist for cat0 (Et, constituent mass)
    TH1* sig1_subEt,                 // signal hist for cat1 (disabled)
    TH2* sig2D_cat2,                 // signal hist for cat2 (Et, mass)
    TH2* sig2D_cat3,                 // signal hist for cat3 (Et, mass)
    TH2* sig2D_cat4,                 // signal hist for cat4 (Et, avg mass)
    double maxRateHz,
    double maxRateHzPrint)
{
  const double minRateHz = 500.0;

  if (!sig2D_cat0 || !sig1_subEt || !sig2D_cat2 || !sig2D_cat3 || !sig2D_cat4)
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_NSubjetiness_Cat0Mass: null signal hist");

  if (!out2D_cat0.hEff_vsThr_vsR || !out2D_cat0.hRate_vsThr_vsR ||
      !out1_subEt.hEff_vsThr      || !out1_subEt.hRate_vsThr      ||
      !out2D_cat2.hEff_vsThr_vsR  || !out2D_cat2.hRate_vsThr_vsR  ||
      !out2D_cat3.hEff_vsThr_vsR  || !out2D_cat3.hRate_vsThr_vsR  ||
      !out2D_cat4.hEff_vsThr_vsR  || !out2D_cat4.hRate_vsThr_vsR)
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_NSubjetiness_Cat0Mass: null RateEff hist");

  // --- Signal fractions -------------------------------------------------------
  const int nb0x = out2D_cat0.hEff_vsThr_vsR->GetNbinsX();
  const int nb0y = out2D_cat0.hEff_vsThr_vsR->GetNbinsY();
  const int nb1  = out1_subEt.hEff_vsThr->GetNbinsX();
  const int nb2x = out2D_cat2.hEff_vsThr_vsR->GetNbinsX();
  const int nb2y = out2D_cat2.hEff_vsThr_vsR->GetNbinsY();
  const int nb3x = out2D_cat3.hEff_vsThr_vsR->GetNbinsX();
  const int nb3y = out2D_cat3.hEff_vsThr_vsR->GetNbinsY();
  const int nb4x = out2D_cat4.hEff_vsThr_vsR->GetNbinsX();
  const int nb4y = out2D_cat4.hEff_vsThr_vsR->GetNbinsY();

  const double nSig0 = sig2D_cat0->Integral(1, nb0x, 1, nb0y);
  const double nSig1 = sig1_subEt ->Integral(1, nb1);
  const double nSig2 = sig2D_cat2 ->Integral(1, nb2x, 1, nb2y);
  const double nSig3 = sig2D_cat3 ->Integral(1, nb3x, 1, nb3y);
  const double nSig4 = sig2D_cat4 ->Integral(1, nb4x, 1, nb4y);
  const double totalSig = nSig0 + nSig1 + nSig2 + nSig3 + nSig4;

  std::cout << "[Cat0Mass] nSig cat0,1,2,3,4: "
            << nSig0 << " , " << nSig1 << " , "
            << nSig2 << " , " << nSig3 << " , " << nSig4 << "\n"
            << "[Cat0Mass] totalSig: " << totalSig << "\n";

  if (totalSig <= 0.0)
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_NSubjetiness_Cat0Mass: totalSig <= 0");

  const double frac0 = nSig0 / totalSig;
  const double frac1 = nSig1 / totalSig;
  const double frac2 = nSig2 / totalSig;
  const double frac3 = nSig3 / totalSig;
  const double frac4 = nSig4 / totalSig;

  // --- Build per-category frontiers -------------------------------------------
  auto front0_raw = BuildFrontier2D(out2D_cat0, maxRateHz); // 2D for cat0
  auto front1_raw = BuildFrontier1D(out1_subEt, maxRateHz);
  auto front2_raw = BuildFrontier2D(out2D_cat2, maxRateHz);
  auto front3_raw = BuildFrontier2D(out2D_cat3, maxRateHz);
  auto front4_raw = BuildFrontier2D(out2D_cat4, maxRateHz);

  auto front0 = FilterFrontierByRate(front0_raw, minRateHz, maxRateHz);
  auto front1 = FilterFrontierByRate(front1_raw, minRateHz, maxRateHz);
  auto front2 = FilterFrontierByRate(front2_raw, minRateHz, maxRateHz);
  auto front3 = FilterFrontierByRate(front3_raw, minRateHz, maxRateHz);
  auto front4 = FilterFrontierByRate(front4_raw, minRateHz, maxRateHz);

  std::cout << "[Cat0Mass] filtered (" << minRateHz << "–" << maxRateHz << " Hz) frontier sizes: "
            << "cat0=" << front0.size() << ", cat1=" << front1.size()
            << ", cat2=" << front2.size() << ", cat3=" << front3.size()
            << ", cat4=" << front4.size() << "\n";

  // Disable cat1 (same convention as original function)
  front1.clear();
  front1.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});

  if (front0.empty()) front0.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  if (front2.empty()) front2.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  if (front3.empty()) front3.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});
  if (front4.empty()) front4.push_back(Cat2DPoint{0.0, 0.0, 0.0, 0.0, 0.0});

  // --- Enumerate combinations -------------------------------------------------
  std::vector<GlobalPoint> globalFrontier;

  for (const auto& p0 : front0) {
    const double eff0   = p0.eff_cat;
    const double rate0  = p0.rate_cat;
    const double err0   = p0.err_cat;
    const double etCut0 = p0.thrEt;
    const double mCut0  = p0.thrMass;

    for (const auto& p1 : front1) {
      const double eff1   = p1.eff_cat;
      const double rate1  = p1.rate_cat;
      const double err1   = p1.err_cat;
      const double etCut1 = p1.thrEt;

      const double rate01 = rate0 + rate1;
      if (rate01 > maxRateHz) break;

      for (const auto& p2 : front2) {
        const double eff2   = p2.eff_cat;
        const double rate2  = p2.rate_cat;
        const double err2   = p2.err_cat;
        const double etCut2 = p2.thrEt;
        const double mCut2  = p2.thrMass;

        const double rate012 = rate01 + rate2;
        if (rate012 > maxRateHz) break;

        for (const auto& p3 : front3) {
          const double eff3   = p3.eff_cat;
          const double rate3  = p3.rate_cat;
          const double err3   = p3.err_cat;
          const double etCut3 = p3.thrEt;
          const double mCut3  = p3.thrMass;

          const double rate0123 = rate012 + rate3;
          if (rate0123 > maxRateHz) break;

          for (const auto& p4 : front4) {
            const double eff4   = p4.eff_cat;
            const double rate4  = p4.rate_cat;
            const double err4   = p4.err_cat;
            const double etCut4 = p4.thrEt;
            const double mCut4  = p4.thrMass;

            const double rateTot = rate0123 + rate4;
            if (rateTot > maxRateHz) break;

            const double eff0_tot = eff0 * frac0;
            const double eff1_tot = eff1 * frac1;
            const double eff2_tot = eff2 * frac2;
            const double eff3_tot = eff3 * frac3;
            const double eff4_tot = eff4 * frac4;

            const double effTot = eff0_tot + eff1_tot + eff2_tot + eff3_tot + eff4_tot;
            const double errTot = std::sqrt(err0*err0 + err1*err1 +
                                            err2*err2 + err3*err3 + err4*err4);

            GlobalPoint gp;
            gp.eff = effTot;

            gp.eff_cat[0] = eff0; gp.eff_cat[1] = eff1;
            gp.eff_cat[2] = eff2; gp.eff_cat[3] = eff3; gp.eff_cat[4] = eff4;

            gp.eff_tot[0] = eff0_tot; gp.eff_tot[1] = eff1_tot;
            gp.eff_tot[2] = eff2_tot; gp.eff_tot[3] = eff3_tot; gp.eff_tot[4] = eff4_tot;

            gp.rate        = rateTot;
            gp.rate_cat[0] = rate0; gp.rate_cat[1] = rate1;
            gp.rate_cat[2] = rate2; gp.rate_cat[3] = rate3; gp.rate_cat[4] = rate4;

            gp.rateErr = errTot;

            gp.etCut0_lead   = etCut0; gp.massCut0_lead = mCut0;
            gp.etCut0_sub    = etCut1;
            gp.etCut_lead2   = etCut2; gp.massCut_lead2   = mCut2;
            gp.etCut_sub2    = etCut3; gp.massCut_sub2    = mCut3;
            gp.etCut_3D_sub  = etCut4; gp.massCut_3D_lead = mCut4;

            UpdateGlobalFrontier(globalFrontier, gp);
          }
        }
      }
    }
  }

  std::cout << "[Cat0Mass] global frontier size: " << globalFrontier.size() << "\n";

  // --- Build output -----------------------------------------------------------
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5_cat0mass_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency (Cat0 ET+mass);"
                      "Signal Efficiency;Total Estimated Background Rate [Hz]");

  GlobalRateEffOut5 out{};
  out.gRate_vsEff_combined    = gCombined;
  out.fractionEventsPerCat[0] = frac0;
  out.fractionEventsPerCat[1] = frac1;
  out.fractionEventsPerCat[2] = frac2;
  out.fractionEventsPerCat[3] = frac3;
  out.fractionEventsPerCat[4] = frac4;

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if (gp.rate > maxRateHzPrint) continue;

    if (gp.eff > out.bestEff) {
      out.bestEff  = gp.eff;
      out.bestRate = gp.rate;

      out.bestEtCut_0_lead   = gp.etCut0_lead;
      out.bestMassCut_0_lead = gp.massCut0_lead;
      out.bestEtCut_0_sub    = gp.etCut0_sub;
      out.bestEtCut_lead2    = gp.etCut_lead2;  out.bestMassCut_lead2   = gp.massCut_lead2;
      out.bestEtCut_sub2     = gp.etCut_sub2;   out.bestMassCut_sub2    = gp.massCut_sub2;
      out.bestEtCut_3D_sub   = gp.etCut_3D_sub; out.bestMassCut_3D_lead = gp.massCut_3D_lead;

      for (int c = 0; c < 5; ++c) {
        out.bestEff_cat[c]  = gp.eff_cat[c];
        out.bestEff_tot[c]  = gp.eff_tot[c];
        out.bestRate_cat[c] = gp.rate_cat[c];
      }
    }
  }

  return out;
}

struct BestPoint5_EtOnly {
  double bestEff  = 0.0;
  double bestRate = 0.0;
  double bestEtCut[5]    = {0,0,0,0,0};
  double bestEff_cat[5]  = {0,0,0,0,0};
  double bestEff_tot[5]  = {0,0,0,0,0};
  double bestRate_cat[5] = {0,0,0,0,0};
  double plateauEt[2]    = {-1.0, -1.0};   // efficiency-plateau start in offline lead. / subl. LRJ E_T [GeV]; -1 = none or not computed
};

// One point of the 100%-efficiency frontier: cuts at this total rate with the lowest offline LRJ E_T above which every
// selected signal event passes
struct FullEffPoint5 {
  double rate = 0.0;
  double xEt  = -1.0;   // largest offline E_T among failing selected events; -1 = none fail
  double eff  = 0.0;    // integrated efficiency, all signal events
  double etCut[5]    = {0,0,0,0,0};
  double rate_cat[5] = {0,0,0,0,0};
};

struct GlobalRateEffOut5_EtOnly {
  TGraphErrors* gRate_vsEff_combined = nullptr;

  // signal fractions (from signal hist integrals)
  double fractionEventsPerCat[5] = {0,0,0,0,0};

  // best points per rate target (indexed parallel to rateTargets vector)
  std::vector<BestPoint5_EtOnly> bestPoints;

  // Per plateau metric (0 = offline lead. LRJ E_T, 1 = subl.), per rate target: the cuts with the lowest plateau start,
  // ties to the higher efficiency. Empty without a PlateauScanInput
  std::vector<BestPoint5_EtOnly> bestPlateauPoints[2];

  // Per metric (0 = offline lead., 1 = subl. LRJ E_T): lowest 100%-efficiency E_T vs total rate, rate ascending and xEt
  // strictly decreasing. Empty without a FullEffScanInput
  std::vector<FullEffPoint5> fullEffFrontier[2];
  // The same metric along the max-efficiency frontier (gRate_vsEff_combined points, rate ascending)
  std::vector<FullEffPoint5> maxEffFullEt[2];
};

// ----------------------------------------------------------------------
// Plateau metric for the E_T-only five-category scan: the offline LRJ E_T (metric 0: leading, 1: subleading) from which
// the signal efficiency never drops below effMin. Offline bins are fineWidth wide, merged from the top down until each
// holds >= minBinEvents signal events, so a sparse high-E_T bin cannot end the plateau on a fluctuation.
// ----------------------------------------------------------------------
struct PlateauScanInput {
  double effMin    = 0.95;
  double fineWidth = 10.0;
  int    nB[2]     = {0, 0};          // merged offline bins per metric
  std::vector<int>    fineToMerged[2];
  std::vector<double> lo[2];          // merged-bin lower edges [GeV], ascending
  std::vector<double> den[2];         // signal events per merged bin
  std::vector<double> need[2];        // effMin x den
  // [m][c], flat [thrBin * nB + b]: category-c events in merged bin b whose cut E_T passes threshold bin thrBin
  // (1-based on the category's RateEffOut axis; row nThr + 1 is zero)
  std::vector<double> cum[2][5];
  const TAxis* thrAxis[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};

  int bin(int m, double x) const {
    if (x < 0.0 || nB[m] == 0) return -1;
    const int f = std::min((int)fineToMerged[m].size() - 1, (int)(x / fineWidth));
    return fineToMerged[m][f];
  }
  // Threshold bin of a cut, clamped to the axis as the category fills clamp E_T
  int thrBin(int c, double cut) const {
    const TAxis* ax = thrAxis[c];
    const int j = ax->FindFixBin(cut + 1e-6 * (ax->GetXmax() - ax->GetXmin()));
    return std::max(1, std::min(ax->GetNbins(), j));
  }
  // Lowest merged bin from which every bin passes; nB[m] = no plateau
  template <typename RowSum>
  int plateauBin(int m, RowSum sum) const {
    int P = nB[m];
    while (P > 0 && sum(P - 1) >= need[m][P - 1]) --P;
    return P;
  }
  double plateauEt(int m, int P) const { return (P < nB[m]) ? lo[m][P] : -1.0; }
};

// cat[e]: category 0-4 (-1: none); cutEt[e]: the tagger E_T its category cuts on; offEt[m][e]: offline LRJ E_T (< 0: absent).
// outs: the five category RateEffOuts, whose threshold axes the counts follow
inline PlateauScanInput BuildPlateauScanInput(const std::vector<int>& cat, const std::vector<double>& cutEt,
                                             const std::vector<double> offEt[2], const RateEffOut* const outs[5],
                                             double effMin, double minBinEvents,
                                             double fineWidth = 10.0, double fineMax = 2000.0)
{
  PlateauScanInput in;
  in.effMin = effMin;
  in.fineWidth = fineWidth;
  for (int c = 0; c < 5; ++c) in.thrAxis[c] = outs[c]->hEff_vsThr->GetXaxis();
  const int nFine = std::max(1, (int)std::lround(fineMax / fineWidth));
  const size_t nEvt = cat.size();
  for (int m = 0; m < 2; ++m) {
    // Fine denominator, overflow folded into the last bin
    std::vector<double> fine(nFine, 0.0);
    for (size_t e = 0; e < nEvt; ++e)
      if (offEt[m][e] >= 0.0) fine[std::min(nFine - 1, (int)(offEt[m][e] / fineWidth))] += 1.0;
    // Merge from the top; a bottom remainder below minBinEvents joins the lowest merged bin
    std::vector<int> fromTop(nFine, 0);
    std::vector<double> loTop, denTop;
    double acc = 0.0;
    for (int f = nFine - 1; f >= 0; --f) {
      acc += fine[f];
      fromTop[f] = (int)loTop.size();
      if (acc >= minBinEvents) { loTop.push_back(f * fineWidth); denTop.push_back(acc); acc = 0.0; }
    }
    if (loTop.empty()) { if (acc <= 0.0) continue; loTop.push_back(0.0); denTop.push_back(acc); }
    else if (fromTop[0] == (int)loTop.size()) {   // remainder at the bottom
      for (int f = 0; f < nFine && fromTop[f] == (int)loTop.size(); ++f) fromTop[f] = (int)loTop.size() - 1;
      loTop.back() = 0.0; denTop.back() += acc;
    }
    const int nB = (int)loTop.size();
    in.nB[m] = nB;
    in.fineToMerged[m].resize(nFine);
    for (int f = 0; f < nFine; ++f) in.fineToMerged[m][f] = nB - 1 - fromTop[f];
    in.lo[m].assign(loTop.rbegin(), loTop.rend());
    in.den[m].assign(denTop.rbegin(), denTop.rend());
    in.need[m].resize(nB);
    for (int b = 0; b < nB; ++b) in.need[m][b] = effMin * in.den[m][b];
    // Pass counts per category and threshold bin, cumulative from the top threshold down
    for (int c = 0; c < 5; ++c) in.cum[m][c].assign((size_t)(in.thrAxis[c]->GetNbins() + 2) * nB, 0.0);
    for (size_t e = 0; e < nEvt; ++e) {
      const int c = cat[e], b = in.bin(m, offEt[m][e]);
      if (c < 0 || c > 4 || b < 0) continue;
      const TAxis* ax = in.thrAxis[c];   // E_T past the axis clamps to the last bin, as the category fills
      const int j = std::max(1, std::min(ax->GetNbins(), ax->FindFixBin(cutEt[e])));
      in.cum[m][c][(size_t)j * nB + b] += 1.0;
    }
    for (int c = 0; c < 5; ++c)
      for (int j = in.thrAxis[c]->GetNbins(); j >= 1; --j)
        for (int b = 0; b < nB; ++b) in.cum[m][c][(size_t)j * nB + b] += in.cum[m][c][(size_t)(j + 1) * nB + b];
  }
  return in;
}

// 100%-efficiency metric for the five-category scan: the offline LRJ E_T (metric 0: leading, 1: subleading) above which
// every selected signal event passes = the largest offline E_T among failing selected events
struct FullEffScanInput {
  double floorEt[2] = {-1.0, -1.0};   // selected events in no category: always fail
  // [m][c][thrBin]: largest offline E_T among selected category-c events failing threshold bin thrBin (1-based on the
  // category's RateEffOut axis; nThr + 1 = category off, all fail); -1 = none
  std::vector<double> maxFail[2][5];
  const TAxis* thrAxis[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};

  int thrBin(int c, double cut) const {   // as PlateauScanInput::thrBin
    const TAxis* ax = thrAxis[c];
    const int j = ax->FindFixBin(cut + 1e-6 * (ax->GetXmax() - ax->GetXmin()));
    return std::max(1, std::min(ax->GetNbins(), j));
  }
  double xEt(int m, int c, double cut, bool on) const {
    return maxFail[m][c][on ? thrBin(c, cut) : thrAxis[c]->GetNbins() + 1];
  }
};

// sel[e]: the event enters the metric (offline mass cuts); offEt[m][e] < 0: absent. Otherwise as BuildPlateauScanInput
inline FullEffScanInput BuildFullEffScanInput(const std::vector<int>& cat, const std::vector<double>& cutEt,
                                             const std::vector<double> offEt[2], const std::vector<char>& sel,
                                             const RateEffOut* const outs[5])
{
  FullEffScanInput in;
  for (int c = 0; c < 5; ++c) in.thrAxis[c] = outs[c]->hEff_vsThr->GetXaxis();
  for (int m = 0; m < 2; ++m) {
    std::vector<double> top[5];   // largest offline E_T per event threshold bin
    for (int c = 0; c < 5; ++c) top[c].assign(in.thrAxis[c]->GetNbins() + 2, -1.0);
    for (size_t e = 0; e < cat.size(); ++e) {
      const double x = offEt[m][e];
      if (!sel[e] || x < 0.0) continue;
      const int c = cat[e];
      if (c < 0 || c > 4) { in.floorEt[m] = std::max(in.floorEt[m], x); continue; }
      const TAxis* ax = in.thrAxis[c];   // clamped as the category fills
      const int j = std::max(1, std::min(ax->GetNbins(), ax->FindFixBin(cutEt[e])));
      top[c][j] = std::max(top[c][j], x);
    }
    // An event in bin j fails every threshold bin above j
    for (int c = 0; c < 5; ++c) {
      const int n = in.thrAxis[c]->GetNbins();
      in.maxFail[m][c].assign(n + 2, -1.0);
      for (int k = 1; k <= n + 1; ++k) in.maxFail[m][c][k] = std::max(in.maxFail[m][c][k - 1], top[c][k - 1]);
    }
  }
  return in;
}

// Pareto update: keep only points that are not dominated
// Dominated meaning: (eff <= other.eff AND rate >= other.rate) with at least one strict.
static inline bool Dominates(double effA, double rateA, double effB, double rateB) {
  const bool notWorse = (effA >= effB) && (rateA <= rateB);
  const bool strict   = (effA >  effB) || (rateA <  rateB);
  return notWorse && strict;
}

struct GlobalPoint1D {
  double eff = 0.0;
  double rate = 0.0;
  double rateErr = 0.0;

  double eff_cat[5]  = {0,0,0,0,0};
  double eff_tot[5]  = {0,0,0,0,0};
  double rate_cat[5] = {0,0,0,0,0};
  double etCut[5]    = {0,0,0,0,0};
};

static void UpdateGlobalFrontier1D(std::vector<GlobalPoint1D>& frontier,
                                   const GlobalPoint1D& cand)
{
  // If cand is dominated by any existing point, drop it.
  for (const auto& p : frontier) {
    if (Dominates(p.eff, p.rate, cand.eff, cand.rate)) return;
  }

  // Remove any points dominated by cand.
  frontier.erase(
    std::remove_if(frontier.begin(), frontier.end(),
                   [&](const GlobalPoint1D& p){
                     return Dominates(cand.eff, cand.rate, p.eff, p.rate);
                   }),
    frontier.end()
  );

  frontier.push_back(cand);

  // Optional: keep it tidy by sorting by rate ascending
  std::sort(frontier.begin(), frontier.end(),
            [](const GlobalPoint1D& a, const GlobalPoint1D& b){
              if (a.rate != b.rate) return a.rate < b.rate;
              return a.eff > b.eff;
            });
}

// ----------------------------------------------------------------------
// Et-only version: 5 categories, each category has ONLY an Et threshold.
// ----------------------------------------------------------------------
GlobalRateEffOut5_EtOnly MakeCombinedRateVsEff_AllFive_EtOnly(
    const RateEffOut& outCat0,
    const RateEffOut& outCat1,
    const RateEffOut& outCat2,
    const RateEffOut& outCat3,
    const RateEffOut& outCat4,
    TH1* sigCat0,
    TH1* sigCat1,
    TH1* sigCat2,
    TH1* sigCat3,
    TH1* sigCat4,
    double maxRateHzDraw,
    const std::vector<double>& rateTargets,
    const PlateauScanInput* plateau = nullptr,   // non-null: also find the lowest-plateau cuts per target, same pass
    const FullEffScanInput* fullEff = nullptr)   // non-null: also the lowest 100%-efficiency E_T vs rate, same pass
{
  const double minRateHz = 10.0;
  const auto tScanStart = std::chrono::steady_clock::now();

  // Null checks (signal hists only used for fractions)
  if (!sigCat0 || !sigCat1 || !sigCat2 || !sigCat3 || !sigCat4) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_EtOnly: null signal hist");
  }

  const RateEffOut* outs[5] = {&outCat0,&outCat1,&outCat2,&outCat3,&outCat4};
  for (int c = 0; c < 5; ++c) {
    if (!outs[c]->hEff_vsThr || !outs[c]->hRate_vsThr) {
      throw std::runtime_error("MakeCombinedRateVsEff_AllFive_EtOnly: null RateEffOut hists");
    }
  }

  // --- (0) Signal fractions per category -----------------------------------
  TH1* sigH[5] = {sigCat0,sigCat1,sigCat2,sigCat3,sigCat4};

  double nSig[5] = {0,0,0,0,0};
  double totalSig = 0.0;

  for (int c = 0; c < 5; ++c) {
    const int nb = sigH[c]->GetNbinsX();
    nSig[c] = sigH[c]->Integral(1, nb);
    totalSig += nSig[c];
  }

  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] nSig per cat: "
            << nSig[0] << ", " << nSig[1] << ", " << nSig[2] << ", "
            << nSig[3] << ", " << nSig[4] << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] totalSig: " << totalSig << "\n";

  if (totalSig <= 0.0) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_EtOnly: totalSig <= 0");
  }

  double frac[5] = {0,0,0,0,0};
  for (int c = 0; c < 5; ++c) frac[c] = nSig[c] / totalSig;

  // --- (1) Build per-category 1D frontiers ---------------------------------
  auto front_raw0 = BuildFrontier1D(outCat0, maxRateHzDraw);
  auto front_raw1 = BuildFrontier1D(outCat1, maxRateHzDraw);
  auto front_raw2 = BuildFrontier1D(outCat2, maxRateHzDraw);
  auto front_raw3 = BuildFrontier1D(outCat3, maxRateHzDraw);
  auto front_raw4 = BuildFrontier1D(outCat4, maxRateHzDraw);

  auto front0 = FilterFrontierByRate(front_raw0, minRateHz, maxRateHzDraw);
  auto front1 = FilterFrontierByRate(front_raw1, minRateHz, maxRateHzDraw);
  auto front2 = FilterFrontierByRate(front_raw2, minRateHz, maxRateHzDraw);
  auto front3 = FilterFrontierByRate(front_raw3, minRateHz, maxRateHzDraw);
  auto front4 = FilterFrontierByRate(front_raw4, minRateHz, maxRateHzDraw);

  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] raw frontier sizes: "
            << "c0=" << front_raw0.size()
            << ", c1=" << front_raw1.size()
            << ", c2=" << front_raw2.size()
            << ", c3=" << front_raw3.size()
            << ", c4=" << front_raw4.size() << "\n";

  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] filtered ("
            << minRateHz << "–" << maxRateHzDraw << " Hz) frontier sizes: "
            << "c0=" << front0.size()
            << ", c1=" << front1.size()
            << ", c2=" << front2.size()
            << ", c3=" << front3.size()
            << ", c4=" << front4.size() << "\n";
  
  // -------------------------------------------------------------------------
  // OPTION: completely disable the (1) category (outCat1) in the *numerator*
  // (rate/eff contributions), but KEEP its signal events in the denominator
  // via totalSig (i.e. keep frac[1] as computed above).
  // -------------------------------------------------------------------------
  const bool disableCat1 = true;

  if (disableCat1) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive_EtOnly] INFO: disabling category 1 contribution "
              << "(eff/rate set to 0), but keeping its signal fraction in denominator.\n";

    // Force category-1 frontier to a single dummy point (no contribution).
    front1.clear();
    front1.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }

  // If any category has no usable points, give it a dummy point (no contribution).
  auto ensure_nonempty = [&](std::vector<Cat1DPoint>& f, int c){
    if (f.empty()) {
      std::cerr << "[MakeCombinedRateVsEff_AllFive_EtOnly] WARNING: cat " << c
                << " frontier empty, using dummy point.\n";
      f.push_back(Cat1DPoint{0.0,0.0,0.0,0.0});
    }
  };
  ensure_nonempty(front0,0);
  ensure_nonempty(front1,1);
  ensure_nonempty(front2,2);
  ensure_nonempty(front3,3);
  ensure_nonempty(front4,4);

  // --- (2) Enumerate combinations over filtered frontier points -------------
  // One pass serves both optimizations:
  //   integrated efficiency: the (rate, eff) Pareto frontier, kept as a staircase (rate ascending, eff strictly
  //     increasing) in a std::map. The dominance test is one O(log F) lookup, where UpdateGlobalFrontier1D scanned the
  //     whole frontier and re-sorted it on every insert. Same frontier; an exact duplicate point is kept once.
  //   plateau (with a PlateauScanInput): per metric and rate target, the cuts with the lowest plateau start, ties to the
  //     higher efficiency, then the lower rate. A combination is first tested on the bin the current best starts at
  //     (the likeliest to fail), so most are rejected after five additions.
  const std::vector<Cat1DPoint>* fronts[5] = {&front0, &front1, &front2, &front3, &front4};
  std::vector<double> effW[5];   // eff_cat x frac, summed in category order as before
  for (int c = 0; c < 5; ++c)
    for (const auto& p : *fronts[c]) effW[c].push_back(p.eff_cat * frac[c]);

  const bool doPl = plateau && (plateau->nB[0] > 0 || plateau->nB[1] > 0);
  std::vector<double> zeroRow[2];
  std::vector<const double*> rows[2][5];   // per frontier point: its passing counts per offline bin
  if (doPl) {
    for (int m = 0; m < 2; ++m) {
      const int nB = plateau->nB[m];
      zeroRow[m].assign(std::max(1, nB), 0.0);
      for (int c = 0; c < 5; ++c)
        for (const auto& p : *fronts[c])   // dummy points (rate 0) contribute nothing
          rows[m][c].push_back((nB > 0 && p.rate_cat > 0.0)
                               ? plateau->cum[m][c].data() + (size_t)plateau->thrBin(c, p.thrEt) * nB
                               : zeroRow[m].data());
    }
  }
  const size_t nTg = rateTargets.size();
  double maxTarget = 0.0;
  for (double r : rateTargets) maxTarget = std::max(maxTarget, r);
  std::vector<int> plBin[2];              // best plateau bin per target; nB = none yet
  std::vector<GlobalPoint1D> plGp[2];
  for (int m = 0; m < 2; ++m) {
    plBin[m].assign(nTg, doPl ? plateau->nB[m] : 0);
    plGp[m].resize(nTg);
  }

  size_t idx[5];
  auto makeGP = [&](double eff, double rate, double err) {
    GlobalPoint1D gp;
    gp.eff = eff; gp.rate = rate; gp.rateErr = err;
    for (int c = 0; c < 5; ++c) {
      const Cat1DPoint& p = (*fronts[c])[idx[c]];
      gp.eff_cat[c]  = p.eff_cat;
      gp.eff_tot[c]  = p.eff_cat * frac[c];
      gp.rate_cat[c] = p.rate_cat;
      gp.etCut[c]    = p.thrEt;
    }
    return gp;
  };

  // 100% efficiency: per frontier point, its largest failing offline E_T (dummy points: category off); per metric a
  // staircase of the lowest E_T vs rate (rate ascending, xEt strictly decreasing)
  const bool doFE = fullEff != nullptr;
  std::vector<double> feX[2][5];
  std::map<double, FullEffPoint5> feStair[2];
  if (doFE)
    for (int m = 0; m < 2; ++m)
      for (int c = 0; c < 5; ++c)
        for (const auto& p : *fronts[c]) feX[m][c].push_back(fullEff->xEt(m, c, p.thrEt, p.rate_cat > 0.0));
  auto makeFE = [&](double x, double eff, double rate) {
    FullEffPoint5 fp;
    fp.rate = rate; fp.xEt = x; fp.eff = eff;
    for (int c = 0; c < 5; ++c) {
      const Cat1DPoint& p = (*fronts[c])[idx[c]];
      fp.etCut[c] = p.thrEt; fp.rate_cat[c] = p.rate_cat;
    }
    return fp;
  };

  std::map<double, GlobalPoint1D> stair;
  long long nComb = 0;
  for (idx[0] = 0; idx[0] < front0.size(); ++idx[0]) {
    const double rate0 = front0[idx[0]].rate_cat, err0 = front0[idx[0]].err_cat, s0 = effW[0][idx[0]];

    for (idx[1] = 0; idx[1] < front1.size(); ++idx[1]) {
      const Cat1DPoint& p1 = front1[idx[1]];
      const double rate01 = rate0 + p1.rate_cat;
      if (rate01 > maxRateHzDraw) break; // assumes front1 sorted by rate asc
      const double err01 = std::sqrt(err0*err0 + p1.err_cat*p1.err_cat), s01 = s0 + effW[1][idx[1]];

      for (idx[2] = 0; idx[2] < front2.size(); ++idx[2]) {
        const Cat1DPoint& p2 = front2[idx[2]];
        const double rate012 = rate01 + p2.rate_cat;
        if (rate012 > maxRateHzDraw) break;
        const double err012 = std::sqrt(err01*err01 + p2.err_cat*p2.err_cat), s012 = s01 + effW[2][idx[2]];

        for (idx[3] = 0; idx[3] < front3.size(); ++idx[3]) {
          const Cat1DPoint& p3 = front3[idx[3]];
          const double rate0123 = rate012 + p3.rate_cat;
          if (rate0123 > maxRateHzDraw) break;
          const double err0123 = std::sqrt(err012*err012 + p3.err_cat*p3.err_cat), s0123 = s012 + effW[3][idx[3]];

          for (idx[4] = 0; idx[4] < front4.size(); ++idx[4]) {
            const Cat1DPoint& p4 = front4[idx[4]];
            const double rateTot = rate0123 + p4.rate_cat;
            if (rateTot > maxRateHzDraw) break;
            const double effTot = s0123 + effW[4][idx[4]];
            ++nComb;

            // Integrated efficiency: dominated iff the frontier point at the largest rate <= rateTot is at least as efficient
            auto up = stair.upper_bound(rateTot);
            if (up == stair.begin() || std::prev(up)->second.eff < effTot) {
              auto pos = stair.lower_bound(rateTot);
              while (pos != stair.end() && pos->second.eff <= effTot) pos = stair.erase(pos);
              stair.emplace_hint(pos, rateTot, makeGP(effTot, rateTot, std::sqrt(err0123*err0123 + p4.err_cat*p4.err_cat)));
            }

            // 100% efficiency: dominated iff the staircase point at the largest rate <= rateTot is at least as low
            if (doFE)
              for (int m = 0; m < 2; ++m) {
                const double x = std::max({fullEff->floorEt[m], feX[m][0][idx[0]], feX[m][1][idx[1]],
                                           feX[m][2][idx[2]], feX[m][3][idx[3]], feX[m][4][idx[4]]});
                auto& st = feStair[m];
                auto upF = st.upper_bound(rateTot);
                if (upF != st.begin() && std::prev(upF)->second.xEt <= x) continue;
                auto posF = st.lower_bound(rateTot);
                while (posF != st.end() && posF->second.xEt >= x) posF = st.erase(posF);
                st.emplace_hint(posF, rateTot, makeFE(x, effTot, rateTot));
              }

            if (!doPl || rateTot > maxTarget) continue;
            for (int m = 0; m < 2; ++m) {
              const int nB = plateau->nB[m];
              if (nB == 0) continue;
              // Loosest requirement among the targets this rate fits: plateau <= Pneed
              int Pneed = -1;
              for (size_t t = 0; t < nTg; ++t) if (rateTot <= rateTargets[t]) Pneed = std::max(Pneed, plBin[m][t]);
              if (Pneed < 0) continue;
              const double* r0 = rows[m][0][idx[0]];
              const double* r1 = rows[m][1][idx[1]];
              const double* r2 = rows[m][2][idx[2]];
              const double* r3 = rows[m][3][idx[3]];
              const double* r4 = rows[m][4][idx[4]];
              const double* need = plateau->need[m].data();
              bool ok = true;
              for (int b = Pneed; b < nB && ok; ++b) ok = (r0[b] + r1[b] + r2[b] + r3[b] + r4[b] >= need[b]);
              if (!ok) continue;
              int P = Pneed;
              while (P > 0 && r0[P-1] + r1[P-1] + r2[P-1] + r3[P-1] + r4[P-1] >= need[P-1]) --P;
              if (P >= nB) continue;   // top bin below effMin: no plateau
              for (size_t t = 0; t < nTg; ++t) {
                if (rateTot > rateTargets[t]) continue;
                const GlobalPoint1D& cur = plGp[m][t];
                const bool better = plBin[m][t] >= nB || P < plBin[m][t] ||
                                    (P == plBin[m][t] && (effTot > cur.eff || (effTot == cur.eff && rateTot < cur.rate)));
                if (better) {
                  plBin[m][t] = P;
                  plGp[m][t]  = makeGP(effTot, rateTot, std::sqrt(err0123*err0123 + p4.err_cat*p4.err_cat));
                }
              }
            }
          }
        }
      }
    }
  }

  std::vector<GlobalPoint1D> globalFrontier;   // rate ascending, as the old sorted frontier
  globalFrontier.reserve(stair.size());
  for (const auto& kv : stair) globalFrontier.push_back(kv.second);

  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] global frontier size: "
            << globalFrontier.size() << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive_EtOnly] " << nComb << " combinations in "
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - tScanStart).count() << " s"
            << (doPl ? " (with the plateau search)" : "") << (doFE ? " (with the 100% eff. frontier)" : "") << "\n";

  // --- (3) Make graph + pick best point ------------------------------------
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5_EtOnly_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency (E_{T}-only);"
                      "Signal Efficiency ;"
                      "Total Estimated Background Rate [Hz]");

  GlobalRateEffOut5_EtOnly out;
  out.gRate_vsEff_combined = gCombined;

  for (int c = 0; c < 5; ++c) out.fractionEventsPerCat[c] = frac[c];
  for (int m = 0; m < 2; ++m)
    for (const auto& kv : feStair[m]) out.fullEffFrontier[m].push_back(kv.second);
  if (doFE)
    for (int m = 0; m < 2; ++m)
      for (const auto& gp : globalFrontier) {
        FullEffPoint5 fp;
        fp.rate = gp.rate; fp.eff = gp.eff; fp.xEt = fullEff->floorEt[m];
        for (int c = 0; c < 5; ++c) {
          fp.etCut[c] = gp.etCut[c]; fp.rate_cat[c] = gp.rate_cat[c];
          fp.xEt = std::max(fp.xEt, fullEff->xEt(m, c, gp.etCut[c], gp.rate_cat[c] > 0.0));
        }
        out.maxEffFullEt[m].push_back(fp);
      }

  out.bestPoints.resize(rateTargets.size());

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    for (size_t t = 0; t < rateTargets.size(); ++t) {
      if (gp.rate > rateTargets[t]) continue;
      if (gp.eff > out.bestPoints[t].bestEff) {
        out.bestPoints[t].bestEff  = gp.eff;
        out.bestPoints[t].bestRate = gp.rate;
        for (int c = 0; c < 5; ++c) {
          out.bestPoints[t].bestEtCut[c]    = gp.etCut[c];
          out.bestPoints[t].bestEff_cat[c]  = gp.eff_cat[c];
          out.bestPoints[t].bestEff_tot[c]  = gp.eff_tot[c];
          out.bestPoints[t].bestRate_cat[c] = gp.rate_cat[c];
        }
      }
    }
  }

  if (doPl) {
    // Plateau start of a cut set per metric; categories with zero rate (the dummy points) are off
    auto plateauOf = [&](int m, const double cut[5], const double rate_cat[5]) -> double {
      const int nB = plateau->nB[m];
      if (nB == 0) return -1.0;
      const double* r[5];
      for (int c = 0; c < 5; ++c)
        r[c] = (rate_cat[c] > 0.0) ? plateau->cum[m][c].data() + (size_t)plateau->thrBin(c, cut[c]) * nB : zeroRow[m].data();
      return plateau->plateauEt(m, plateau->plateauBin(m, [&](int b) { return r[0][b] + r[1][b] + r[2][b] + r[3][b] + r[4][b]; }));
    };
    for (auto& bp : out.bestPoints)
      if (bp.bestEff > 0.0 || bp.bestRate > 0.0)
        for (int m = 0; m < 2; ++m) bp.plateauEt[m] = plateauOf(m, bp.bestEtCut, bp.bestRate_cat);
    for (int m = 0; m < 2; ++m) {
      out.bestPlateauPoints[m].resize(nTg);
      for (size_t t = 0; t < nTg; ++t) {
        if (plBin[m][t] >= plateau->nB[m]) continue;   // no cuts reach effMin at this rate
        const GlobalPoint1D& gp = plGp[m][t];
        BestPoint5_EtOnly& bp = out.bestPlateauPoints[m][t];
        bp.bestEff = gp.eff; bp.bestRate = gp.rate;
        for (int c = 0; c < 5; ++c) {
          bp.bestEtCut[c] = gp.etCut[c]; bp.bestEff_cat[c] = gp.eff_cat[c];
          bp.bestEff_tot[c] = gp.eff_tot[c]; bp.bestRate_cat[c] = gp.rate_cat[c];
        }
        for (int mm = 0; mm < 2; ++mm) bp.plateauEt[mm] = plateauOf(mm, bp.bestEtCut, bp.bestRate_cat);
      }
    }
  }

  return out;
}


// ----------------------------------------------------------------------
// Et-only version: 5 mutually-exclusive subjet-based categories OR'd with
// a 4th-leading-cone-jet Et selection (cat 5).
//
// Signal efficiency:
//   eff_OR = eff_5cat + (1 – eff_5cat) × eff_4cone
// where eff_5cat = Σ_c(eff_cat[c]×frac[c]) for the 5 exclusive cats,
// and eff_4cone is the total signal efficiency of the 4th cone jet cut
// (sigCat5 histogram covers ALL signal events).
//
// Background rate is additive (OR trigger overlap negligible):
//   rate_OR = rate_5cat + rate_4cone
// ----------------------------------------------------------------------

struct GlobalPoint1D_6 {
  double eff = 0.0;
  double rate = 0.0;
  double rateErr = 0.0;
  // cats 0–4: mutually-exclusive subjet-based; cat 5: 4th leading cone jet
  double eff_cat[6]  = {0,0,0,0,0,0};
  double eff_tot[6]  = {0,0,0,0,0,0};
  double rate_cat[6] = {0,0,0,0,0,0};
  double etCut[6]    = {0,0,0,0,0,0};
};

struct GlobalRateEffOut6_EtOnly {
  TGraphErrors* gRate_vsEff_combined = nullptr;
  double fractionEventsPerCat[6] = {0,0,0,0,0,0};
  double bestEff  = 0.0;
  double bestRate = 0.0;
  double bestOverlapRate = 0.0;  // overlap rate subtracted (0 if additive approx used)
  double bestEtCut[6]    = {0,0,0,0,0,0};
  double bestEff_cat[6]  = {0,0,0,0,0,0};
  double bestEff_tot[6]  = {0,0,0,0,0,0};
  double bestRate_cat[6] = {0,0,0,0,0,0};
};

static void UpdateGlobalFrontier1D_6(std::vector<GlobalPoint1D_6>& frontier,
                                     const GlobalPoint1D_6& cand)
{
  for (const auto& p : frontier) {
    if (Dominates(p.eff, p.rate, cand.eff, cand.rate)) return;
  }
  frontier.erase(
    std::remove_if(frontier.begin(), frontier.end(),
                   [&](const GlobalPoint1D_6& p){
                     return Dominates(cand.eff, cand.rate, p.eff, p.rate);
                   }),
    frontier.end()
  );
  frontier.push_back(cand);
  std::sort(frontier.begin(), frontier.end(),
            [](const GlobalPoint1D_6& a, const GlobalPoint1D_6& b){
              if (a.rate != b.rate) return a.rate < b.rate;
              return a.eff > b.eff;
            });
}

GlobalRateEffOut6_EtOnly MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly(
    const RateEffOut& outCat0,
    const RateEffOut& outCat1,
    const RateEffOut& outCat2,
    const RateEffOut& outCat3,
    const RateEffOut& outCat4,
    const RateEffOut& outCat5,   // 4th leading cone jet
    TH1* sigCat0,
    TH1* sigCat1,
    TH1* sigCat2,
    TH1* sigCat3,
    TH1* sigCat4,
    TH1* sigCat5,                // sig_h_4th_leading_WtaCone_Et (all events)
    double maxRateHzDraw,
    double maxRateHzPrint)
{
  const double minRateHz = 10.0;

  if (!sigCat0 || !sigCat1 || !sigCat2 || !sigCat3 || !sigCat4 || !sigCat5) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly: null signal hist");
  }
  const RateEffOut* outs[6] = {&outCat0,&outCat1,&outCat2,&outCat3,&outCat4,&outCat5};
  for (int c = 0; c < 6; ++c) {
    if (!outs[c]->hEff_vsThr || !outs[c]->hRate_vsThr) {
      throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly: null RateEffOut hists");
    }
  }

  // --- (0) Signal fractions ---
  // Cats 0–4 partition all signal events; cat 5 covers all events (filled at 0 when < 4 cone jets).
  TH1* sigH[6] = {sigCat0,sigCat1,sigCat2,sigCat3,sigCat4,sigCat5};
  double nSig[6] = {0,0,0,0,0,0};
  for (int c = 0; c < 6; ++c) {
    const int nb = sigH[c]->GetNbinsX();
    nSig[c] = sigH[c]->Integral(1, nb);
  }
  double totalSig = 0.0;
  for (int c = 0; c < 5; ++c) totalSig += nSig[c];

  std::cout << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] nSig per cat: "
            << nSig[0] << ", " << nSig[1] << ", " << nSig[2] << ", "
            << nSig[3] << ", " << nSig[4] << " | 4thCone: " << nSig[5] << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] totalSig (cats 0-4): "
            << totalSig << "\n";

  if (totalSig <= 0.0) {
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly: totalSig <= 0");
  }

  double frac[6] = {0,0,0,0,0,0};
  for (int c = 0; c < 5; ++c) frac[c] = nSig[c] / totalSig;
  frac[5] = nSig[5] / totalSig;  // ~1; stored for reporting

  // --- (1) Build per-category 1D frontiers ---
  auto front_raw0 = BuildFrontier1D(outCat0, maxRateHzDraw);
  auto front_raw1 = BuildFrontier1D(outCat1, maxRateHzDraw);
  auto front_raw2 = BuildFrontier1D(outCat2, maxRateHzDraw);
  auto front_raw3 = BuildFrontier1D(outCat3, maxRateHzDraw);
  auto front_raw4 = BuildFrontier1D(outCat4, maxRateHzDraw);
  auto front_raw5 = BuildFrontier1D(outCat5, maxRateHzDraw);

  auto front0 = FilterFrontierByRate(front_raw0, minRateHz, maxRateHzDraw);
  auto front1 = FilterFrontierByRate(front_raw1, minRateHz, maxRateHzDraw);
  auto front2 = FilterFrontierByRate(front_raw2, minRateHz, maxRateHzDraw);
  auto front3 = FilterFrontierByRate(front_raw3, minRateHz, maxRateHzDraw);
  auto front4 = FilterFrontierByRate(front_raw4, minRateHz, maxRateHzDraw);
  auto front5 = FilterFrontierByRate(front_raw5, minRateHz, maxRateHzDraw);

  std::cout << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] raw frontier sizes: "
            << "c0=" << front_raw0.size() << ", c1=" << front_raw1.size()
            << ", c2=" << front_raw2.size() << ", c3=" << front_raw3.size()
            << ", c4=" << front_raw4.size() << ", c5=" << front_raw5.size() << "\n";
  std::cout << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] filtered ("
            << minRateHz << "–" << maxRateHzDraw << " Hz) frontier sizes: "
            << "c0=" << front0.size() << ", c1=" << front1.size()
            << ", c2=" << front2.size() << ", c3=" << front3.size()
            << ", c4=" << front4.size() << ", c5=" << front5.size() << "\n";

  // Disable cat1 in numerator (match AllFive_EtOnly behavior)
  const bool disableCat1 = true;
  if (disableCat1) {
    std::cerr << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] INFO: disabling category 1 "
              << "(eff/rate set to 0), keeping its signal fraction in denominator.\n";
    front1.clear();
    front1.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});
  }

  auto ensure_nonempty = [&](std::vector<Cat1DPoint>& f, int c){
    if (f.empty()) {
      std::cerr << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] WARNING: cat " << c
                << " frontier empty, using dummy point.\n";
      f.push_back(Cat1DPoint{0.0,0.0,0.0,0.0});
    }
  };
  ensure_nonempty(front0,0); ensure_nonempty(front1,1); ensure_nonempty(front2,2);
  ensure_nonempty(front3,3); ensure_nonempty(front4,4); ensure_nonempty(front5,5);

  // --- (2) Enumerate combinations ------------------------------------------
  std::vector<GlobalPoint1D_6> globalFrontier;

  for (const auto& p0 : front0) {
    const double rate0 = p0.rate_cat, eff0 = p0.eff_cat, err0 = p0.err_cat, cut0 = p0.thrEt;

    for (const auto& p1 : front1) {
      const double rate01 = rate0 + p1.rate_cat;
      if (rate01 > maxRateHzDraw) break;
      const double err01 = std::sqrt(err0*err0 + p1.err_cat*p1.err_cat);

      for (const auto& p2 : front2) {
        const double rate012 = rate01 + p2.rate_cat;
        if (rate012 > maxRateHzDraw) break;
        const double err012 = std::sqrt(err01*err01 + p2.err_cat*p2.err_cat);

        for (const auto& p3 : front3) {
          const double rate0123 = rate012 + p3.rate_cat;
          if (rate0123 > maxRateHzDraw) break;
          const double err0123 = std::sqrt(err012*err012 + p3.err_cat*p3.err_cat);

          for (const auto& p4 : front4) {
            const double rate01234 = rate0123 + p4.rate_cat;
            if (rate01234 > maxRateHzDraw) break;
            const double err01234 = std::sqrt(err0123*err0123 + p4.err_cat*p4.err_cat);

            // 5-category combined efficiency (mutually exclusive cats)
            const double eff_cat5[5]  = {eff0, p1.eff_cat, p2.eff_cat, p3.eff_cat, p4.eff_cat};
            const double rate_cat5[5] = {rate0, p1.rate_cat, p2.rate_cat, p3.rate_cat, p4.rate_cat};
            const double cut5[5]      = {cut0, p1.thrEt, p2.thrEt, p3.thrEt, p4.thrEt};

            double eff_tot5[5] = {0,0,0,0,0};
            double effTot5 = 0.0;
            for (int c = 0; c < 5; ++c) {
              eff_tot5[c] = eff_cat5[c] * frac[c];
              effTot5 += eff_tot5[c];
            }

            // --- 6th dimension: 4th leading cone jet OR ---
            for (const auto& p5 : front5) {
              const double rate4cone = p5.rate_cat;
              const double rateOR = rate01234 + rate4cone;
              if (rateOR > maxRateHzDraw) break;
              const double errOR = std::sqrt(err01234*err01234 + p5.err_cat*p5.err_cat);

              // eff_4cone: fraction of ALL signal passing 4th cone cut (p5.eff_cat is
              // already relative to the full sample since sigCat5 covers all events).
              const double eff4cone  = p5.eff_cat;
              const double effOR     = effTot5 + (1.0 - effTot5) * eff4cone;
              const double eff_extra = (1.0 - effTot5) * eff4cone;  // added by OR

              GlobalPoint1D_6 gp;
              gp.eff     = effOR;
              gp.rate    = rateOR;
              gp.rateErr = errOR;
              for (int c = 0; c < 5; ++c) {
                gp.eff_cat[c]  = eff_cat5[c];
                gp.eff_tot[c]  = eff_tot5[c];
                gp.rate_cat[c] = rate_cat5[c];
                gp.etCut[c]    = cut5[c];
              }
              gp.eff_cat[5]  = eff4cone;   // 4th cone jet efficiency (total signal)
              gp.eff_tot[5]  = eff_extra;  // additional efficiency from OR
              gp.rate_cat[5] = rate4cone;
              gp.etCut[5]    = p5.thrEt;

              UpdateGlobalFrontier1D_6(globalFrontier, gp);
            }
          }
        }
      }
    }
  }

  std::cout << "[MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly] global frontier size: "
            << globalFrontier.size() << "\n";

  // --- (3) Make graph + pick best point ------------------------------------
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5plus4thCone_EtOnly_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency (5-cat OR 4th Cone Jet, E_{T}-only);"
                      "Signal Efficiency;"
                      "Total Estimated Background Rate [Hz]");

  GlobalRateEffOut6_EtOnly out6;
  out6.gRate_vsEff_combined = gCombined;
  for (int c = 0; c < 6; ++c) out6.fractionEventsPerCat[c] = frac[c];
  out6.bestEff  = 0.0;
  out6.bestRate = 0.0;

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if (gp.rate > maxRateHzPrint) continue;

    if (gp.eff > out6.bestEff) {
      out6.bestEff  = gp.eff;
      out6.bestRate = gp.rate;
      for (int c = 0; c < 6; ++c) {
        out6.bestEtCut[c]    = gp.etCut[c];
        out6.bestEff_cat[c]  = gp.eff_cat[c];
        out6.bestEff_tot[c]  = gp.eff_tot[c];
        out6.bestRate_cat[c] = gp.rate_cat[c];
      }
    }
  }

  return out6;
}


// ----------------------------------------------------------------------
// Overlap-subtracted OR rate: helpers and new function variant.
//
// For a given operating point (Et thresholds for cats 0–4 and the 4th cone
// jet), the true OR rate is:
//   rate_OR = rate_5cat + rate_4cone - rate_AND
// where rate_AND is the rate of events that pass BOTH the 5-cat selection
// AND the 4th-cone-jet cut.
//
// Each per-category overlap TH2F (filled with background event weights, so
// its integral is directly in Hz) has:
//   x-axis: category LRJ Et  (same 104 bins, 0–1040 GeV as the 1D hists)
//   y-axis: 4th leading cone jet Et  (160 bins, 0–800 GeV)
//
// MakeSurvivalTH2F converts a raw TH2F into a 2D suffix-sum histogram where
// bin (ix, iy) = integral of the raw histogram over [ix..nX] x [iy..nY].
// This makes the per-combination overlap lookup O(1).
// ----------------------------------------------------------------------

static TH2F* MakeSurvivalTH2F(const TH2F* h2)
{
  if (!h2) return nullptr;
  const int nx = h2->GetNbinsX();
  const int ny = h2->GetNbinsY();
  auto* s = (TH2F*)h2->Clone((std::string(h2->GetName()) + "_survival").c_str());
  s->Reset();
  // Compute 2D suffix sum (inclusion-exclusion), sweeping from top-right to bottom-left
  for (int ix = nx; ix >= 1; --ix) {
    for (int iy = ny; iy >= 1; --iy) {
      double val = h2->GetBinContent(ix, iy);
      if (ix < nx) val += s->GetBinContent(ix + 1, iy);
      if (iy < ny) val += s->GetBinContent(ix, iy + 1);
      if (ix < nx && iy < ny) val -= s->GetBinContent(ix + 1, iy + 1);
      s->SetBinContent(ix, iy, val);
    }
  }
  return s;
}

// O(1) lookup: rate of events with catEt >= etCatCut AND 4th cone Et >= et4thCut
static inline double LookupSurvivalRate(const TH2F* s, double etCatCut, double et4thCut)
{
  if (!s) return 0.0;
  int ix = s->GetXaxis()->FindBin(etCatCut);
  int iy = s->GetYaxis()->FindBin(et4thCut);
  // Clamp to valid bin range (overflow → no events pass)
  if (ix > s->GetNbinsX() || iy > s->GetNbinsY()) return 0.0;
  ix = std::max(ix, 1);
  iy = std::max(iy, 1);
  return s->GetBinContent(ix, iy);
}

// ----------------------------------------------------------------------
// MakeORRateVsEff_2Way
// Computes the Pareto-frontier ROC for (selection A OR selection B) with
// proper overlap subtraction:
//   rateOR = rateA + rateB - rate(A AND B)
//   effOR  = effA  + effB  - eff(A AND B)
//
// sigH2 / backH2: 2D histograms with x = Et_A, y = Et_B.
//   backH2 must be rate-weighted (integral in Hz).
//   sigH2 must be unweighted event counts.
// totalSig: total signal count — must match the normalisation used in
//   outA.hEff_vsThr (i.e. sig_h_leading_LRJ_Et->Integral(1, nb)).
// ----------------------------------------------------------------------

struct ORRateEffOut2Way {
    TGraph* gRate_vsEff = nullptr;
    double  bestEff     = 0.0;
    double  bestRate    = 0.0;
    double  bestThrA    = 0.0;  // threshold for selection A (leading LRJ Et)
    double  bestThrB    = 0.0;  // threshold for selection B (4th cone jet Et)
};

static ORRateEffOut2Way MakeORRateVsEff_2Way(
    const RateEffOut& outA,
    const RateEffOut& outB,
    TH2F* sigH2,
    TH2F* backH2,
    double totalSig,
    double maxRateHz    = 5.0e4,
    double minRateHz    = 10.0,
    double targetRateHz = 1.0e4)
{
    ORRateEffOut2Way res;
    if (!sigH2 || !backH2 || totalSig <= 0.0) {
        std::cerr << "[MakeORRateVsEff_2Way] null input or totalSig <= 0.\n";
        res.gRate_vsEff = new TGraphErrors();
        return res;
    }

    TH2F* sigSurv2  = MakeSurvivalTH2F(sigH2);
    TH2F* backSurv2 = MakeSurvivalTH2F(backH2);

    const TH1* hRateA = outA.hRate_vsThr;
    const TH1* hEffA  = outA.hEff_vsThr;
    const TH1* hRateB = outB.hRate_vsThr;
    const TH1* hEffB  = outB.hEff_vsThr;
    const int nA = hRateA->GetNbinsX();
    const int nB = hRateB->GetNbinsX();

    struct ORPoint { double eff; double rate; double thrA; double thrB; };
    std::vector<ORPoint> pts;
    pts.reserve(nA * nB);

    for (int ia = 1; ia <= nA; ++ia) {
        const double thrA  = hRateA->GetXaxis()->GetBinLowEdge(ia);
        const double rateA = hRateA->GetBinContent(ia);
        const double effA  = hEffA ->GetBinContent(ia);

        for (int ib = 1; ib <= nB; ++ib) {
            const double thrB  = hRateB->GetXaxis()->GetBinLowEdge(ib);
            const double rateB = hRateB->GetBinContent(ib);
            const double effB  = hEffB ->GetBinContent(ib);

            const double rateAND = LookupSurvivalRate(backSurv2, thrA, thrB);
            const double sigAND  = LookupSurvivalRate(sigSurv2,  thrA, thrB);

            const double rateOR = std::max(0.0, rateA + rateB - rateAND);
            const double effOR  = std::min(1.0, effA  + effB  - sigAND / totalSig);

            if (rateOR >= minRateHz && rateOR <= maxRateHz)
                pts.push_back({effOR, rateOR, thrA, thrB});
        }
    }

    // Pareto frontier: sort by eff descending, keep only points with strictly lower rate
    std::sort(pts.begin(), pts.end(),
              [](const ORPoint& a, const ORPoint& b) { return a.eff > b.eff; });

    std::vector<ORPoint> frontier;
    double minRateSoFar = std::numeric_limits<double>::infinity();
    for (auto& p : pts) {
        if (p.rate < minRateSoFar) {
            frontier.push_back(p);
            minRateSoFar = p.rate;
        }
    }

    auto* g = new TGraphErrors((int)frontier.size());
    g->SetName("gRate_vsEff_leadingLRJ_OR_4thCone");
    g->GetXaxis()->SetTitle("Signal Efficiency");
    g->GetYaxis()->SetTitle("Estimated Background Rate [Hz]");
    for (int i = 0; i < (int)frontier.size(); ++i)
        g->SetPoint(i, frontier[i].eff, frontier[i].rate);

    res.gRate_vsEff = g;

    // Best point at or below targetRateHz
    for (auto& p : frontier) {
        if (p.rate <= targetRateHz && p.eff > res.bestEff) {
            res.bestEff  = p.eff;
            res.bestRate = p.rate;
            res.bestThrA = p.thrA;
            res.bestThrB = p.thrB;
        }
    }

    std::cout << "[MakeORRateVsEff_2Way] frontier size: " << frontier.size() << "\n"
              << "  best point (rate <= " << targetRateHz << " Hz):"
              << " eff=" << res.bestEff
              << ", rate=" << res.bestRate << " Hz"
              << ", thrA=" << res.bestThrA << " GeV"
              << ", thrB=" << res.bestThrB << " GeV\n";

    return res;
}

// ----------------------------------------------------------------------
// Same as MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly but with
// OR-rate overlap subtraction:
//   rateOR = rate_5cat + rate_4cone - rate_AND
// Pass nullptr for any category's h2_overlap to skip that category's
// overlap contribution (e.g. cat1 is disabled so pass nullptr).
// Pre-compute survival TH2Fs outside (via MakeSurvivalTH2F) for efficiency.
// ----------------------------------------------------------------------

GlobalRateEffOut6_EtOnly MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly_WithOverlapSubtraction(
    const RateEffOut& outCat0,
    const RateEffOut& outCat1,
    const RateEffOut& outCat2,
    const RateEffOut& outCat3,
    const RateEffOut& outCat4,
    const RateEffOut& outCat5,        // 4th leading cone jet
    TH1* sigCat0,
    TH1* sigCat1,
    TH1* sigCat2,
    TH1* sigCat3,
    TH1* sigCat4,
    TH1* sigCat5,                     // sig_h_4th_leading_WtaCone_Et (all events)
    const TH2F* h2_surv_cat0,        // background survival TH2F for cat0 (nullptr = no overlap)
    const TH2F* h2_surv_cat1,        // background survival TH2F for cat1 (nullptr, cat1 disabled)
    const TH2F* h2_surv_cat2,
    const TH2F* h2_surv_cat3,
    const TH2F* h2_surv_cat4,
    const TH2F* sig_surv_cat0,       // signal survival TH2F for cat0 (nullptr = no correction)
    const TH2F* sig_surv_cat1,       // signal survival TH2F for cat1 (nullptr, cat1 disabled)
    const TH2F* sig_surv_cat2,
    const TH2F* sig_surv_cat3,
    const TH2F* sig_surv_cat4,
    double maxRateHzDraw,
    double maxRateHzPrint)
{
  const double minRateHz = 10.0;

  if (!sigCat0 || !sigCat1 || !sigCat2 || !sigCat3 || !sigCat4 || !sigCat5)
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly_WithOverlapSubtraction: null signal hist");
  const RateEffOut* outs[6] = {&outCat0,&outCat1,&outCat2,&outCat3,&outCat4,&outCat5};
  for (int c = 0; c < 6; ++c)
    if (!outs[c]->hEff_vsThr || !outs[c]->hRate_vsThr)
      throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly_WithOverlapSubtraction: null RateEffOut hists");

  // --- Signal fractions (same logic as base function) ---
  TH1* sigH[6] = {sigCat0,sigCat1,sigCat2,sigCat3,sigCat4,sigCat5};
  double nSig[6] = {0,0,0,0,0,0};
  for (int c = 0; c < 6; ++c) nSig[c] = sigH[c]->Integral(1, sigH[c]->GetNbinsX());
  double totalSig = 0.0;
  for (int c = 0; c < 5; ++c) totalSig += nSig[c];

  std::cout << "[AllFive_Plus4thCone_WithOverlapSubtraction] nSig per cat: "
            << nSig[0]<<", "<<nSig[1]<<", "<<nSig[2]<<", "<<nSig[3]<<", "<<nSig[4]
            <<" | 4thCone: "<<nSig[5]<<"\n";
  std::cout << "[AllFive_Plus4thCone_WithOverlapSubtraction] totalSig: "<<totalSig<<"\n";

  if (totalSig <= 0.0)
    throw std::runtime_error("MakeCombinedRateVsEff_AllFive_Plus4thCone_EtOnly_WithOverlapSubtraction: totalSig <= 0");

  double frac[6] = {};
  for (int c = 0; c < 5; ++c) frac[c] = nSig[c] / totalSig;
  frac[5] = nSig[5] / totalSig;

  // --- Per-category 1D frontiers ---
  auto front0 = FilterFrontierByRate(BuildFrontier1D(outCat0, maxRateHzDraw), minRateHz, maxRateHzDraw);
  auto front1 = FilterFrontierByRate(BuildFrontier1D(outCat1, maxRateHzDraw), minRateHz, maxRateHzDraw);
  auto front2 = FilterFrontierByRate(BuildFrontier1D(outCat2, maxRateHzDraw), minRateHz, maxRateHzDraw);
  auto front3 = FilterFrontierByRate(BuildFrontier1D(outCat3, maxRateHzDraw), minRateHz, maxRateHzDraw);
  auto front4 = FilterFrontierByRate(BuildFrontier1D(outCat4, maxRateHzDraw), minRateHz, maxRateHzDraw);
  auto front5 = FilterFrontierByRate(BuildFrontier1D(outCat5, maxRateHzDraw), minRateHz, maxRateHzDraw);

  // Disable cat1 in numerator (match base function behavior)
  front1.clear();
  front1.push_back(Cat1DPoint{0.0, 0.0, 0.0, 0.0});

  auto ensure_nonempty = [&](std::vector<Cat1DPoint>& f, int c) {
    if (f.empty()) {
      std::cerr << "[AllFive_Plus4thCone_WithOverlapSubtraction] WARNING: cat "<<c<<" frontier empty.\n";
      f.push_back(Cat1DPoint{0.0,0.0,0.0,0.0});
    }
  };
  ensure_nonempty(front0,0); ensure_nonempty(front1,1); ensure_nonempty(front2,2);
  ensure_nonempty(front3,3); ensure_nonempty(front4,4); ensure_nonempty(front5,5);

  // --- Enumerate combinations with overlap-subtracted OR rate ---
  std::vector<GlobalPoint1D_6> globalFrontier;

  for (const auto& p0 : front0) {
    const double rate0=p0.rate_cat, eff0=p0.eff_cat, err0=p0.err_cat, cut0=p0.thrEt;
    for (const auto& p1 : front1) {
      const double rate01=rate0+p1.rate_cat;
      if (rate01 > maxRateHzDraw) break;
      const double err01=std::sqrt(err0*err0+p1.err_cat*p1.err_cat);
      for (const auto& p2 : front2) {
        const double rate012=rate01+p2.rate_cat;
        if (rate012 > maxRateHzDraw) break;
        const double err012=std::sqrt(err01*err01+p2.err_cat*p2.err_cat);
        for (const auto& p3 : front3) {
          const double rate0123=rate012+p3.rate_cat;
          if (rate0123 > maxRateHzDraw) break;
          const double err0123=std::sqrt(err012*err012+p3.err_cat*p3.err_cat);
          for (const auto& p4 : front4) {
            const double rate01234=rate0123+p4.rate_cat;
            if (rate01234 > maxRateHzDraw) break;
            const double err01234=std::sqrt(err0123*err0123+p4.err_cat*p4.err_cat);

            const double eff_cat5[5]  = {eff0, p1.eff_cat, p2.eff_cat, p3.eff_cat, p4.eff_cat};
            const double rate_cat5[5] = {rate0, p1.rate_cat, p2.rate_cat, p3.rate_cat, p4.rate_cat};
            const double cut5[5]      = {cut0, p1.thrEt, p2.thrEt, p3.thrEt, p4.thrEt};

            double eff_tot5[5] = {};
            double effTot5 = 0.0;
            for (int c = 0; c < 5; ++c) { eff_tot5[c]=eff_cat5[c]*frac[c]; effTot5+=eff_tot5[c]; }

            for (const auto& p5 : front5) {
              const double rate4cone=p5.rate_cat;
              const double errOR=std::sqrt(err01234*err01234+p5.err_cat*p5.err_cat);

              // Overlap rate: sum over active categories of events passing BOTH
              // their category Et cut AND the 4th cone jet Et cut.
              const double rateOverlap =
                LookupSurvivalRate(h2_surv_cat0, cut5[0], p5.thrEt) +
                // cat1 disabled: LookupSurvivalRate(h2_surv_cat1, cut5[1], p5.thrEt)
                LookupSurvivalRate(h2_surv_cat2, cut5[2], p5.thrEt) +
                LookupSurvivalRate(h2_surv_cat3, cut5[3], p5.thrEt) +
                LookupSurvivalRate(h2_surv_cat4, cut5[4], p5.thrEt);

              // Corrected OR rate (clamp to zero in case of small negative fluctuations)
              const double rateOR = std::max(0.0, rate01234 + rate4cone - rateOverlap);
              if (rateOR > maxRateHzDraw) continue;

              const double eff4cone = p5.eff_cat;

              // Signal efficiency overlap: fraction of events passing BOTH a 5-cat cut
              // AND the 4th cone cut — must be subtracted to avoid double-counting.
              const double sigOverlap =
                LookupSurvivalRate(sig_surv_cat0, cut5[0], p5.thrEt) / totalSig +
                // cat1 disabled: LookupSurvivalRate(sig_surv_cat1, cut5[1], p5.thrEt) / totalSig
                LookupSurvivalRate(sig_surv_cat2, cut5[2], p5.thrEt) / totalSig +
                LookupSurvivalRate(sig_surv_cat3, cut5[3], p5.thrEt) / totalSig +
                LookupSurvivalRate(sig_surv_cat4, cut5[4], p5.thrEt) / totalSig;

              const double effOR     = std::min(1.0, std::max(0.0, effTot5 + eff4cone - sigOverlap));
              const double eff_extra = std::max(0.0, eff4cone - sigOverlap);

              GlobalPoint1D_6 gp;
              gp.eff     = effOR;
              gp.rate    = rateOR;
              gp.rateErr = errOR;
              for (int c = 0; c < 5; ++c) {
                gp.eff_cat[c]  = eff_cat5[c];
                gp.eff_tot[c]  = eff_tot5[c];
                gp.rate_cat[c] = rate_cat5[c];
                gp.etCut[c]    = cut5[c];
              }
              gp.eff_cat[5]  = eff4cone;
              gp.eff_tot[5]  = eff_extra;
              gp.rate_cat[5] = rate4cone;
              gp.etCut[5]    = p5.thrEt;

              UpdateGlobalFrontier1D_6(globalFrontier, gp);
            }
          }
        }
      }
    }
  }

  std::cout << "[AllFive_Plus4thCone_WithOverlapSubtraction] global frontier size: "
            << globalFrontier.size() << "\n";

  // --- Build graph + pick best point ---
  auto* gCombined = new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all5plus4thCone_EtOnly_overlapSub_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency "
                      "(5-cat OR 4th Cone Jet, E_{T}-only, overlap-subtracted);"
                      "Signal Efficiency;"
                      "Total Estimated Background Rate [Hz]");

  GlobalRateEffOut6_EtOnly out6;
  out6.gRate_vsEff_combined = gCombined;
  for (int c = 0; c < 6; ++c) out6.fractionEventsPerCat[c] = frac[c];
  out6.bestEff  = 0.0;
  out6.bestRate = 0.0;
  out6.bestOverlapRate = 0.0;

  for (size_t i = 0; i < globalFrontier.size(); ++i) {
    const auto& gp = globalFrontier[i];
    gCombined->SetPoint(i, gp.eff, gp.rate);
    gCombined->SetPointError(i, 0.0, gp.rateErr);

    if (gp.rate > maxRateHzPrint) continue;
    if (gp.eff > out6.bestEff) {
      out6.bestEff  = gp.eff;
      out6.bestRate = gp.rate;
      // Back-compute the overlap at the best point
      out6.bestOverlapRate =
        LookupSurvivalRate(h2_surv_cat0, gp.etCut[0], gp.etCut[5]) +
        LookupSurvivalRate(h2_surv_cat2, gp.etCut[2], gp.etCut[5]) +
        LookupSurvivalRate(h2_surv_cat3, gp.etCut[3], gp.etCut[5]) +
        LookupSurvivalRate(h2_surv_cat4, gp.etCut[4], gp.etCut[5]);
      for (int c = 0; c < 6; ++c) {
        out6.bestEtCut[c]    = gp.etCut[c];
        out6.bestEff_cat[c]  = gp.eff_cat[c];
        out6.bestEff_tot[c]  = gp.eff_tot[c];
        out6.bestRate_cat[c] = gp.rate_cat[c];
      }
    }
  }

  return out6;
}


// ----------------------------------------------------------------------
// Et-only version: 8 categories, each category has ONLY an Et threshold.
// - Disables category 0 in the numerator (eff/rate contributions set to 0)
//   BUT keeps its signal events in the efficiency denominator via frac[0].
// ----------------------------------------------------------------------

struct GlobalPoint1D_8 {
  double eff=0.0;
  double rate=0.0;
  double rateErr=0.0;
  double eff_cat[8]={0,0,0,0,0,0,0,0};
  double eff_tot[8]={0,0,0,0,0,0,0,0};
  double rate_cat[8]={0,0,0,0,0,0,0,0};
  double etCut[8]={0,0,0,0,0,0,0,0};
};

struct GlobalRateEffOut8_EtOnly {
  TGraphErrors* gRate_vsEff_combined=nullptr;

  double fractionEventsPerCat[8]={0,0,0,0,0,0,0,0};

  double bestEff=0.0;
  double bestRate=0.0;

  double bestEtCut[8]={0,0,0,0,0,0,0,0};

  double bestEff_cat[8]={0,0,0,0,0,0,0,0};
  double bestEff_tot[8]={0,0,0,0,0,0,0,0};
  double bestRate_cat[8]={0,0,0,0,0,0,0,0};
};

// Pareto update: keep only non-dominated points (higher eff, lower rate).
static inline void UpdateGlobalFrontier1D_8(std::vector<GlobalPoint1D_8>& frontier,const GlobalPoint1D_8& cand){
  // Reject if dominated by an existing point
  for(const auto& p:frontier){
    if(p.eff>=cand.eff && p.rate<=cand.rate) return;
  }
  // Remove points dominated by candidate
  frontier.erase(std::remove_if(frontier.begin(),frontier.end(),
    [&](const GlobalPoint1D_8& p){return (cand.eff>=p.eff && cand.rate<=p.rate);}),
    frontier.end());
  frontier.push_back(cand);
}

GlobalRateEffOut8_EtOnly MakeCombinedRateVsEff_AllEight_EtOnly(
  const RateEffOut& outCat0,
  const RateEffOut& outCat1,
  const RateEffOut& outCat2,
  const RateEffOut& outCat3,
  const RateEffOut& outCat4,
  const RateEffOut& outCat5,
  const RateEffOut& outCat6,
  const RateEffOut& outCat7,
  TH1* sigCat0,
  TH1* sigCat1,
  TH1* sigCat2,
  TH1* sigCat3,
  TH1* sigCat4,
  TH1* sigCat5,
  TH1* sigCat6,
  TH1* sigCat7,
  double maxRateHzDraw,
  double maxRateHzPrint)
{
  const double minRateHz=10.0;

  // ---- null checks ----
  TH1* sigH[8]={sigCat0,sigCat1,sigCat2,sigCat3,sigCat4,sigCat5,sigCat6,sigCat7};
  for(int c=0;c<8;++c){
    if(!sigH[c]) throw std::runtime_error("MakeCombinedRateVsEff_AllEight_EtOnly: null signal hist");
  }

  const RateEffOut* outs[8]={&outCat0,&outCat1,&outCat2,&outCat3,&outCat4,&outCat5,&outCat6,&outCat7};
  for(int c=0;c<8;++c){
    if(!outs[c]->hEff_vsThr||!outs[c]->hRate_vsThr){
      throw std::runtime_error("MakeCombinedRateVsEff_AllEight_EtOnly: null RateEffOut hists");
    }
  }

  // ---- (0) signal fractions per category ----
  double nSig[8]={0,0,0,0,0,0,0,0};
  double totalSig=0.0;
  for(int c=0;c<8;++c){
    const int nb=sigH[c]->GetNbinsX();
    nSig[c]=sigH[c]->Integral(1,nb);
    totalSig+=nSig[c];
  }

  std::cout<<"[MakeCombinedRateVsEff_AllEight_EtOnly] nSig per cat: "
           <<nSig[0]<<", "<<nSig[1]<<", "<<nSig[2]<<", "<<nSig[3]<<", "
           <<nSig[4]<<", "<<nSig[5]<<", "<<nSig[6]<<", "<<nSig[7]<<"\n";
  std::cout<<"[MakeCombinedRateVsEff_AllEight_EtOnly] totalSig: "<<totalSig<<"\n";

  if(totalSig<=0.0) throw std::runtime_error("MakeCombinedRateVsEff_AllEight_EtOnly: totalSig <= 0");

  double frac[8]={0,0,0,0,0,0,0,0};
  for(int c=0;c<8;++c) frac[c]=nSig[c]/totalSig;

  // ---- (1) build per-category 1D frontiers ----
  auto raw0=BuildFrontier1D(outCat0,maxRateHzDraw);
  auto raw1=BuildFrontier1D(outCat1,maxRateHzDraw);
  auto raw2=BuildFrontier1D(outCat2,maxRateHzDraw);
  auto raw3=BuildFrontier1D(outCat3,maxRateHzDraw);
  auto raw4=BuildFrontier1D(outCat4,maxRateHzDraw);
  auto raw5=BuildFrontier1D(outCat5,maxRateHzDraw);
  auto raw6=BuildFrontier1D(outCat6,maxRateHzDraw);
  auto raw7=BuildFrontier1D(outCat7,maxRateHzDraw);

  auto f0=FilterFrontierByRate(raw0,10,11);
  auto f1=FilterFrontierByRate(raw1,10,7500);
  auto f2=FilterFrontierByRate(raw2,10,7500);
  auto f3=FilterFrontierByRate(raw3,10,7500);
  auto f4=FilterFrontierByRate(raw4,10,7500);
  auto f5=FilterFrontierByRate(raw5,10,500);
  auto f6=FilterFrontierByRate(raw6,10,500);
  auto f7=FilterFrontierByRate(raw7,0,500);

  auto sort_by_rate=[](std::vector<Cat1DPoint>& f){
    std::sort(f.begin(),f.end(),[](const Cat1DPoint& a,const Cat1DPoint& b){return a.rate_cat<b.rate_cat;});
  };
  sort_by_rate(f0);sort_by_rate(f1);sort_by_rate(f2);sort_by_rate(f3);
  sort_by_rate(f4);sort_by_rate(f5);sort_by_rate(f6);sort_by_rate(f7);

  std::cout<<"[MakeCombinedRateVsEff_AllEight_EtOnly] raw frontier sizes: "
           <<"c0="<<raw0.size()<<", c1="<<raw1.size()<<", c2="<<raw2.size()<<", c3="<<raw3.size()
           <<", c4="<<raw4.size()<<", c5="<<raw5.size()<<", c6="<<raw6.size()<<", c7="<<raw7.size()<<"\n";
  std::cout<<"[MakeCombinedRateVsEff_AllEight_EtOnly] filtered ("<<minRateHz<<"–"<<maxRateHzDraw<<" Hz) frontier sizes: "
           <<"c0="<<f0.size()<<", c1="<<f1.size()<<", c2="<<f2.size()<<", c3="<<f3.size()
           <<", c4="<<f4.size()<<", c5="<<f5.size()<<", c6="<<f6.size()<<", c7="<<f7.size()<<"\n";

  // -------------------------------------------------------------------------
  // Disable category 0 in the *numerator* (rate/eff contributions), but keep
  // its signal fraction in denominator via frac[0].
  // -------------------------------------------------------------------------
  const bool disableCat0=true;
  if(disableCat0){
    std::cerr<<"[MakeCombinedRateVsEff_AllEight_EtOnly] INFO: disabling category 0 contribution "
             <<"(eff/rate set to 0), but keeping its signal fraction in denominator.\n";
    f0.clear();
    f0.push_back(Cat1DPoint{0.0,0.0,0.0,0.0});
  }

  auto ensure_nonempty=[&](std::vector<Cat1DPoint>& f,int c){
    if(f.empty()){
      std::cerr<<"[MakeCombinedRateVsEff_AllEight_EtOnly] WARNING: category "<<c<<" frontier empty, using dummy point.\n";
      f.push_back(Cat1DPoint{0.0,0.0,0.0,0.0});
    }
  };
  ensure_nonempty(f0,0);ensure_nonempty(f1,1);ensure_nonempty(f2,2);ensure_nonempty(f3,3);
  ensure_nonempty(f4,4);ensure_nonempty(f5,5);ensure_nonempty(f6,6);ensure_nonempty(f7,7);

  // ---- (2) enumerate combinations (recursive, prunes by rate) ----
  std::vector<GlobalPoint1D_8> globalFrontier;

  std::vector<Cat1DPoint> F[8]={f0,f1,f2,f3,f4,f5,f6,f7};

  double eff_cat[8]={0,0,0,0,0,0,0,0};
  double eff_tot[8]={0,0,0,0,0,0,0,0};
  double rate_cat[8]={0,0,0,0,0,0,0,0};
  double cut[8]={0,0,0,0,0,0,0,0};

  std::function<void(int,double,double,double)> dfs;
  dfs=[&](int c,double rate,double err2,double effSum){
    if(rate>maxRateHzDraw) return;
    if(c==8){
      GlobalPoint1D_8 gp;
      gp.eff=effSum;
      gp.rate=rate;
      gp.rateErr=std::sqrt(err2);
      for(int i=0;i<8;++i){
        gp.eff_cat[i]=eff_cat[i];
        gp.eff_tot[i]=eff_tot[i];
        gp.rate_cat[i]=rate_cat[i];
        gp.etCut[i]=cut[i];
      }
      UpdateGlobalFrontier1D_8(globalFrontier,gp);
      return;
    }

    for(const auto& p:F[c]){
      const double newRate=rate+p.rate_cat;
      if(newRate>maxRateHzDraw) break; // relies on sorted-by-rate
      const double newErr2=err2+p.err_cat*p.err_cat;

      eff_cat[c]=p.eff_cat;
      rate_cat[c]=p.rate_cat;
      cut[c]=p.thrEt;

      eff_tot[c]=eff_cat[c]*frac[c];
      dfs(c+1,newRate,newErr2,effSum+eff_tot[c]);
    }
  };

  dfs(0,0.0,0.0,0.0);

  std::cout<<"[MakeCombinedRateVsEff_AllEight_EtOnly] global frontier size: "<<globalFrontier.size()<<"\n";

  // ---- (3) make graph + pick best point (max eff with rate <= maxRateHzPrint) ----
  auto* gCombined=new TGraphErrors(globalFrontier.size());
  gCombined->SetName("gRate_vsEff_all8_EtOnly_frontier");
  gCombined->SetTitle("Combined Trigger Rate vs Signal Efficiency (E_{T}-only);Signal Efficiency;Total Estimated Background Rate [Hz]");

  GlobalRateEffOut8_EtOnly out;
  out.gRate_vsEff_combined=gCombined;

  for(int c=0;c<8;++c) out.fractionEventsPerCat[c]=frac[c];

  out.bestEff=0.0;
  out.bestRate=0.0;

  for(size_t i=0;i<globalFrontier.size();++i){
    const auto& gp=globalFrontier[i];
    gCombined->SetPoint(i,gp.eff,gp.rate);
    gCombined->SetPointError(i,0.0,gp.rateErr);

    if(gp.rate>maxRateHzPrint) continue;
    if(gp.eff>out.bestEff){
      out.bestEff=gp.eff;
      out.bestRate=gp.rate;
      for(int c=0;c<8;++c){
        out.bestEtCut[c]=gp.etCut[c];
        out.bestEff_cat[c]=gp.eff_cat[c];
        out.bestEff_tot[c]=gp.eff_tot[c];
        out.bestRate_cat[c]=gp.rate_cat[c];
      }
    }
  }

  return out;
}



constexpr unsigned int nJZSlices_ = 10;


// Constants for Event Display Generation
constexpr unsigned int evDisplayMinSig_ = 15;
constexpr unsigned int evDisplay0Sig_ = evDisplayMinSig_ + 1;
constexpr unsigned int evDisplay1Sig_ = evDisplay0Sig_ + 1;
constexpr unsigned int evDisplay2Sig_ = evDisplay1Sig_ + 1;
constexpr unsigned int evDisplay3Sig_ = evDisplay2Sig_ + 1;
constexpr unsigned int evDisplay4Sig_ = evDisplay3Sig_ + 1;
constexpr unsigned int evDisplayMaxSig_ = evDisplay4Sig_;

constexpr unsigned int evDisplayMinBack_ = 10;
constexpr unsigned int evDisplay0Back_ = evDisplayMinBack_ + 1;
constexpr unsigned int evDisplay1Back_ = evDisplay0Back_ + 1;
constexpr unsigned int evDisplay2Back_ = evDisplay1Back_ + 1;
constexpr unsigned int evDisplay3Back_ = evDisplay2Back_ + 1;
constexpr unsigned int evDisplay4Back_ = evDisplay3Back_ + 1;
constexpr unsigned int evDisplayMaxBack_ = evDisplay4Back_;

bool displayEv0Sig_ = false;
bool displayEv1Sig_ = false;
bool displayEv2Sig_ = false;
bool displayEv3Sig_ = false;
bool displayEv4Sig_ = false;

bool displayEv0Back_ = false;
bool displayEv1Back_ = false;
bool displayEv2Back_ = false;
bool displayEv3Back_ = false;
bool displayEv4Back_ = false;

const double mH_ = 125.0;

// ---------------------------------------------------------------------------
// Digitization grid.
//
// Both algorithm versions describe the *same* physical grid -- the GEP tower
// grid, 98 eta towers of 0.1 spanning |eta| < 4.9 and 64 phi towers of pi/32
// spanning the full 2*pi. They differ only in the width of the fields the codes
// are packed into (v2 keeps the wider standard TOB fields, 10b eta / 9b phi),
// so the dynamic range and the granularity are set by the code counts
// eta_range_ / phi_range_, never by the field widths; the unused high bits of
// the v2 fields are just zero padding.
//
// eta_min_ / phi_min_ are the *first tower centre* and *_max_ one LSB past the
// last, so digitizing a tower centre lands exactly on an integer code (no
// round-half ties) and undigitizing a code returns the tower centre it came
// from. Same tower centres as the Athena tower grid, CaloTowerContainer::configureGrid
// (98, -4.9, 4.9, 64), with the phi codes counted from phi = 0 (index 0 = [0, pi/32)):
//   eta centre(k) = -4.9 + (k + 0.5) * 0.1    = -4.85    + k * 0.1
//   phi centre(k) =        (k + 0.5) * pi/32  =  pi/64    + k * pi/32, reported in (-pi, pi]
constexpr double et_granularity_ = 0.25; // 250 MeV LSB
constexpr unsigned int et_bit_length_ = 13;
constexpr unsigned int et_min_ = 0;
constexpr unsigned int et_max_ = 2048; // = et_granularity_ * (1 << et_bit_length_)

constexpr unsigned int eta_bit_length_ = 10; // v2 TOB field width
//constexpr unsigned int eta_bit_length_ = 7;
constexpr unsigned int eta_range_ = 98; // 98 towers of 0.1 -> |eta| < 4.9, both versions
constexpr double eta_granularity_ = 0.1;
constexpr double eta_min_ = -4.85;
constexpr double eta_max_ = eta_min_ + eta_range_ * eta_granularity_; // 4.95

constexpr unsigned int phi_bit_length_ = 9; // v2 TOB field width
//constexpr unsigned int phi_bit_length_ = 6;
constexpr unsigned int phi_range_ = 64; // 64 towers of pi/32 -> exactly 2*pi, both versions
constexpr double phi_granularity_ = M_PI / 32.0;
constexpr double phi_min_ = M_PI / 64.0;
constexpr double phi_max_ = phi_min_ + phi_range_ * phi_granularity_;
constexpr unsigned int pi_digitized_in_phi_ = phi_range_ / 2; // 32 codes = pi

constexpr unsigned int padded_zeroes_length_ = 64 - eta_bit_length_ - et_bit_length_ - phi_bit_length_;
const bool useMax_ = false;
const unsigned nSeeds_ = 2;

// Digitize phi onto the tower grid.
//
// Kept separate from digitize() because phi is periodic while eta/Et are not:
// the generic function saturates at range - 1, which is wrong at both ends of
// the phi axis. Codes count from phi = 0 (index 0 = [0, pi/32)), so a negative
// phi wraps to the top of the range rather than clamping to code 0. The code count is phi_range_ (64) rather than
// 1 << phi_bit_length_ so that the wider v2 phi field keeps the same pi/32
// granularity and the same dynamic range, with its top 3 bits left as padding.
inline unsigned int digitize_phi(double phi) {
    const int nPhi = static_cast<int>(phi_range_);
    const int code = static_cast<int>(std::lround((phi - phi_min_) / phi_granularity_));
    return static_cast<unsigned int>(((code % nPhi) + nPhi) % nPhi);
}

// Inverse of digitize_phi: returns the centre of the phi tower a code refers to, in (-pi, pi].
inline double undigitize_phi_value(unsigned int phi_code) {
    const double phi = phi_min_ + phi_code * phi_granularity_;
    return (phi > M_PI) ? phi - 2.0 * M_PI : phi;
}

// Jet TOB eta/phi encoding, twin of algorithm/emulation/jetTOBEncoding.h (keep the two in step).
// Eta: 10b two's complement, LSB 0.0125, code k covers [k, k+1) * 0.0125, so "00 0000 0000" is [0, 0.0125).
// Phi: 9b, LSB 2pi/512, code k covers [k, k+1) * 2pi/512 from phi = 0; a tower-grid phi index i is code i << 3.
// Input jets (WTACone, gFEX/jFEX): false = tower-grid indices, true = jet TOB eta/phi codes.
// Output large-R jets always carry the jet TOB codes.
constexpr bool input_jets_use_jet_tob_encoding_ = false;

constexpr unsigned int jet_eta_bit_length_ = 10;
constexpr unsigned int jet_eta_mask_ = (1u << jet_eta_bit_length_) - 1;
constexpr double jet_eta_granularity_ = 0.0125;
constexpr int jet_eta_code_min_ = -(1 << (jet_eta_bit_length_ - 1)); // -512 = -6.39375
constexpr int jet_eta_code_max_ = (1 << (jet_eta_bit_length_ - 1)) - 1; // 511 = 6.39375
constexpr unsigned int jet_to_tower_eta_shift_ = 3; // 8 jet codes per 0.1 tower

constexpr unsigned int jet_phi_bit_length_ = 9;
constexpr unsigned int jet_phi_mask_ = (1u << jet_phi_bit_length_) - 1;
constexpr unsigned int jet_to_tower_phi_shift_ = 3; // 8 jet codes per pi/32 tower

// Tower centres sit exactly on jet bin edges (eta tower i -> code 8i - 388); the nudge, in LSBs, keeps a
// float and a double copy of the same centre from landing either side of the edge
constexpr double jet_tob_edge_nudge_ = 1e-3;

// Phi in (-pi, pi]
inline double wrap_phi_pm_pi(double phi) {
    phi = std::fmod(phi, 2.0 * M_PI);
    if (phi > M_PI) phi -= 2.0 * M_PI;
    if (phi <= -M_PI) phi += 2.0 * M_PI;
    return phi;
}

// Jet eta -> 10b two's complement code
inline unsigned int digitize_jet_eta(double eta) {
    const int code = static_cast<int>(std::floor(eta / jet_eta_granularity_ + jet_tob_edge_nudge_));
    return static_cast<unsigned int>(std::clamp(code, jet_eta_code_min_, jet_eta_code_max_)) & jet_eta_mask_;
}

// Signed value of a jet eta code
inline int jet_eta_signed(unsigned int code) {
    code &= jet_eta_mask_;
    return (code >> (jet_eta_bit_length_ - 1)) ? static_cast<int>(code) - (1 << jet_eta_bit_length_) : static_cast<int>(code);
}

// Centre of the bin a jet eta code refers to
inline double undigitize_jet_eta(unsigned int code) {
    return (jet_eta_signed(code) + 0.5) * jet_eta_granularity_;
}

// Jet eta code -> tower index, clamped to the tower grid
inline unsigned int jet_eta_to_tower_index(unsigned int code) {
    const int index = (jet_eta_signed(code) >> jet_to_tower_eta_shift_) + static_cast<int>(eta_range_ / 2);
    return static_cast<unsigned int>(std::clamp(index, 0, static_cast<int>(eta_range_) - 1));
}

// Tower index -> jet eta code of that tower's centre, 8 * (index - eta_range_ / 2) + 4
inline unsigned int tower_index_to_jet_eta(unsigned int index) {
    const int code = (static_cast<int>(index) - static_cast<int>(eta_range_ / 2)) * (1 << jet_to_tower_eta_shift_)
                   + (1 << (jet_to_tower_eta_shift_ - 1));
    return static_cast<unsigned int>(code) & jet_eta_mask_;
}

// Jet phi -> 9b code
inline unsigned int digitize_jet_phi(double phi) {
    const double lsb = 2.0 * M_PI / (1 << jet_phi_bit_length_);
    double phi02pi = wrap_phi_pm_pi(phi);
    if (phi02pi < 0) phi02pi += 2.0 * M_PI;
    return static_cast<unsigned int>(std::floor(phi02pi / lsb + jet_tob_edge_nudge_)) & jet_phi_mask_;
}

// Jet phi code -> tower index
inline unsigned int jet_phi_to_tower_index(unsigned int code) {
    return ((code & jet_phi_mask_) >> jet_to_tower_phi_shift_) % phi_range_;
}

// Tower index -> jet phi code, the index with jet_to_tower_phi_shift_ zero LSBs
inline unsigned int tower_index_to_jet_phi(unsigned int index) {
    return (index << jet_to_tower_phi_shift_) & jet_phi_mask_;
}

// Jet phi code -> centre of its tower, in (-pi, pi]
inline double undigitize_jet_phi(unsigned int code) {
    return wrap_phi_pm_pi((jet_phi_to_tower_index(code) + 0.5) * (2.0 * M_PI / phi_range_));
}

// Function to scale and digitize a value, returning the result as a binary string
/*template <int bit_length>
inline std::bitset<bit_length > digitize(double value, double min_val, double max_val, unsigned int altRange = 0) {
    // Ensure the value is within range
    if (value < min_val || value > max_val) {
        std::cerr << "Value is out of range" << "\n";
    }
    //std::cout << "value : " << value << "\n";

    // Calculate scale factor
    unsigned int range = (altRange == 0) ? (1u << bit_length) : altRange;
    double scale = double(range) / (max_val - min_val);

    //std::cout << "scale: " << scale << "\n";
    
    // Calculate the digitized value and round it
    int digitized_value = static_cast<int>(std::round((value - min_val) * scale));

    //std::cout << "digitized value: " << digitized_value << "\n";
    
    // Return the digitized value as a binary string (with leading zeros to fit the bit length)
    std::bitset<bit_length > bin(digitized_value);
    //std::pair<std::bitset<bit_length >, unsigned int> string_dig_pair(bin, digitized_value);
    return bin; // Extract only the relevant bits
}*/

double calcDeltaR2(double eta1, double phi1, double eta2, double phi2) {
    //std::cout << "eta1: " << eta1 << " eta2: " << eta2 << " phi1: " << phi1 << " phi2: " << phi2 << "\n";
    double dEta = eta1 - eta2;
    double dPhi = std::abs(phi1 - phi2);
    
    // Ensure Δφ is within [-π, π] range
    if (dPhi > M_PI) {
        dPhi = 2 * M_PI - dPhi;
    }
    //std::cout << "dr2: " << dEta * dEta + dPhi * dPhi << "\n";
    return dEta * dEta + dPhi * dPhi;
}

bool energyMax(double et, double et_cutoff){
    return et <= et_cutoff;
}

bool energyMin(double et, double et_cutoff){
    return et >= et_cutoff;
}

inline void redirect_output_to_file() {
    // Open the file in write mode
    freopen("output.txt", "w", stdout);  // This will redirect stdout to output.txt
}

#include <TLatex.h>
#include <TH2.h>

void DrawBinValues(TH2* h, bool sciNot, double textSize = 0.03) {
    TLatex lat;
    lat.SetTextAlign(22);   // center horizontally & vertically
    lat.SetTextSize(textSize);
    lat.SetTextFont(42);
    lat.SetTextColor(kBlack);

    for (int ix = 1; ix <= h->GetNbinsX(); ++ix) {
        for (int iy = 1; iy <= h->GetNbinsY(); ++iy) {

            double val = h->GetBinContent(ix, iy);
            if (val == 0) continue;  // skip empty bins (optional)

            double x = h->GetXaxis()->GetBinCenter(ix);
            double y = h->GetYaxis()->GetBinCenter(iy);
            if(sciNot) lat.DrawLatex(x, y, Form("%.1e", val));  // scientific notation
            else lat.DrawLatex(x, y, Form("%.3f", val));  // scientific notation
        
        }
    }
}


void SetPlotStyle();
void mySmallText(Double_t x, Double_t y, Color_t color, char* text);

void SetPlotStyle() {
    // from ATLAS plot style macro

    // use plain black on white colors
    gStyle->SetFrameBorderMode(0);
    gStyle->SetFrameFillColor(0);
    gStyle->SetCanvasBorderMode(0);
    gStyle->SetCanvasColor(0);
    gStyle->SetPadBorderMode(0);
    gStyle->SetPadColor(0);
    gStyle->SetStatColor(0);
    gStyle->SetHistLineColor(1);

    gStyle->SetPalette(1);

    // set the paper & margin sizes
    gStyle->SetPaperSize(20, 26);
    gStyle->SetPadTopMargin(0.05);
    gStyle->SetPadRightMargin(0.15);
    gStyle->SetPadBottomMargin(0.16);
    gStyle->SetPadLeftMargin(0.16);

    // set title offsets (for axis label)
    gStyle->SetTitleXOffset(1.4);
    gStyle->SetTitleYOffset(1.4);

    // use large fonts
    gStyle->SetTextFont(42);
    gStyle->SetTextSize(0.07);
    gStyle->SetLabelFont(42, "x");
    gStyle->SetTitleFont(42, "x");
    gStyle->SetLabelFont(42, "y");
    gStyle->SetTitleFont(42, "y");
    gStyle->SetLabelFont(42, "z");
    gStyle->SetTitleFont(42, "z");
    gStyle->SetLabelSize(0.05, "x");
    gStyle->SetTitleSize(0.05, "x");
    gStyle->SetLabelSize(0.05, "y");
    gStyle->SetTitleSize(0.05, "y");
    gStyle->SetLabelSize(0.05, "z");
    gStyle->SetTitleSize(0.05, "z");

    // use bold lines and markers
    gStyle->SetMarkerStyle(20);
    gStyle->SetMarkerSize(1.2);
    gStyle->SetHistLineWidth(2.);
    gStyle->SetLineStyleString(2, "[12 12]");

    // get rid of error bar caps
    gStyle->SetEndErrorSize(0.);

    // do not display any of the standard histogram decorations
    gStyle->SetOptTitle(0);
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    // put tick marks on top and RHS of plots
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
}

void mySmallText(Double_t x, Double_t y, Color_t color, char* text) {
    Double_t tsize = 0.044;
    TLatex l;
    l.SetTextSize(tsize);
    l.SetNDC();
    l.SetTextColor(color);
    l.DrawLatex(x, y, text);
}

//#include "../algorithm/constants.h"

// Per-JZ-slice rescale of the stored background eventWeights so each slice is normalized to the
// sum of mcEventWeight over every event actually in the inputs (HERNTupler writes all events, HSTP
// failures included): w = eventWeights[0] * factor[sampleJZSlice]. factor = HERNTupler's per-slice
// sumOfWeightsForSample / that sum, so it is exact whatever constant HERNTupler divided by.
// Call before the caller binds its own branch addresses: it resets them on the tree.
inline std::array<double, 10> backgroundWeightRescaleByJZSlice(TTree* eventInfoTree) {
    std::array<double, 10> factor;
    factor.fill(1.0);
    if (!eventInfoTree) return factor;
    std::array<double, 10> sumMcWeight{}, storedSumOfWeights{};
    int jz = -1;
    double storedSoW = 0.0;
    std::vector<double>* mcWeight = nullptr;
    eventInfoTree->SetBranchStatus("*", 0);
    for (const char* b : {"sampleJZSlice", "sumOfWeightsForSample", "mcEventWeight"}) eventInfoTree->SetBranchStatus(b, 1);
    eventInfoTree->SetBranchAddress("sampleJZSlice", &jz);
    eventInfoTree->SetBranchAddress("sumOfWeightsForSample", &storedSoW);
    eventInfoTree->SetBranchAddress("mcEventWeight", &mcWeight);
    const Long64_t n = eventInfoTree->GetEntries();
    for (Long64_t i = 0; i < n; ++i) {
        eventInfoTree->GetEntry(i);
        if (jz < 0 || jz >= 10 || !mcWeight || mcWeight->empty()) continue;
        sumMcWeight[jz] += mcWeight->at(0);
        storedSumOfWeights[jz] = storedSoW;
    }
    eventInfoTree->ResetBranchAddresses();
    eventInfoTree->SetBranchStatus("*", 1);
    delete mcWeight;
    std::cout << "[norm] background sum of mcEventWeight per JZ slice (all events) and weight rescale:\n";
    for (int s = 0; s < 10; ++s) {
        if (sumMcWeight[s] != 0.0) factor[s] = storedSumOfWeights[s] / sumMcWeight[s];
        if (sumMcWeight[s] != 0.0)
            std::cout << "  JZ" << s << ": sum = " << sumMcWeight[s] << ", stored = " << storedSumOfWeights[s]
                      << ", factor = " << factor[s] << "\n";
    }
    return factor;
}

// Stored background weight times its slice's rescale (unchanged outside JZ0-JZ9)
inline double rescaledBackgroundWeight(double storedWeight, const std::array<double, 10>& factor, int jzSlice) {
    return (jzSlice >= 0 && jzSlice < 10) ? storedWeight * factor[jzSlice] : storedWeight;
}
