#include <string>
#include <sstream>
#include <iomanip>  // for std::setprecision
#include <fstream>
#include <iostream>
#include <cmath>
#include "UsedConstantsLUTs/constants.h"
#include "jetTOBEncoding.h"

inline double undigitize_phi(const std::bitset<phi_bit_length_>& phi_bits) { // FIXME these functions should be templated instead of having 4 copies..
    return wrap_phi_pm_pi(phi_min_ + phi_bits.to_ulong() * phi_granularity_); // codes from phi = 0, physical phi in (-pi, pi]
}

inline double undigitize_eta(const std::bitset<eta_bit_length_>& eta_bits) {
    //std::cout << "eta_min_: " << eta_min_ << " , eta_bits.to_ulong(): " << eta_bits.to_ulong() << " ,  eta_granularity_: " <<  eta_granularity_ << "\n";
    //std::cout << "returns: " << eta_min_ + eta_bits.to_ulong() * eta_granularity_ << "\n";
    return eta_min_ + eta_bits.to_ulong() * eta_granularity_;
}

inline double undigitize_et(const std::bitset<et_bit_length_>& et_bits) {
    return et_bits.to_ulong() * et_granularity_;
}

inline double undigitize_psi_R(const std::bitset<psi_R_bit_length_>& psi_R_bits) {
    return psi_R_bits.to_ulong() * psi_R_granularity_; // FIXME shouldn't be hard-coded
}

inline double undigitize_mass_approx(const std::bitset<mass_approx_bit_length_>& mass_approx_bits) {
    return mass_approx_bits.to_ulong() * mass_approx_granularity_; // FIXME shouldn't be hard-coded
}

inline double undigitize_N_subjetiness(const std::bitset<N_subjetiness_bit_length_>& N_subjetiness_bits) {
    return N_subjetiness_bits.to_ulong() * N_subjetiness_granularity_; // FIXME shouldn't be hard-coded
}


int wrapSym(int phi){
    int phiWrapped = phi;
    if(phi > PI_D) phiWrapped = phi - TWO_PI_D;
    if(phi < - PI_D) phiWrapped = phi + TWO_PI_D;
    return phiWrapped;
}

double wrapSym_dbl(double deltaPhi){
    double deltaPhiWrapped = deltaPhi; 
    if(deltaPhi > M_PI) deltaPhiWrapped -= 2 * M_PI;
    else if(deltaPhi < -M_PI) deltaPhiWrapped += 2 * M_PI;
    return deltaPhiWrapped;
}

// Compute digitized deltaR^2 between two (eta, phi) coordinates, with phi wrap
inline unsigned int digitizedDeltaR2(unsigned int eta1, unsigned int phi1, unsigned int eta2, unsigned int phi2) {
    unsigned int uDeltaEta = static_cast<unsigned int>(std::abs(int(eta1) - int(eta2)));
    unsigned int uDeltaPhi = static_cast<unsigned int>(std::abs(int(phi1) - int(phi2)));
    if (uDeltaPhi >= pi_digitized_in_phi_) uDeltaPhi = (2 * pi_digitized_in_phi_) - uDeltaPhi;
    return uDeltaEta * uDeltaEta + uDeltaPhi * uDeltaPhi;
}

// Compute LUT index from wrapped absolute (deltaEta, deltaPhi) components.
// The row stride is the number of distinct |deltaPhi| codes, phi_range_ / 2 (a
// wrapped deltaPhi never exceeds pi), which is what the LUT writer lays the
// table out with. It is deliberately not 1 << (phi_bit_length_ - 1): that only
// coincides with the row stride when every code of the phi field is used, which
// is false for the wider v2 phi field.
inline unsigned int calcLutIndex(unsigned int uDeltaEta, unsigned int uDeltaPhi) {
    constexpr unsigned int nDeltaPhiCodes = phi_range_ / 2;
    // deltaPhi == pi exactly (code phi_range_/2) is the one wrapped value with no
    // row of its own; it shares the last entry. Nothing that far apart passes any
    // radius cut, so the LSB of slack there is irrelevant -- unlike running off
    // the end of the row, which would return a neighbouring deltaEta's distance.
    if (uDeltaPhi >= nDeltaPhiCodes) uDeltaPhi = nDeltaPhiCodes - 1;
    return uDeltaEta * nDeltaPhiCodes + uDeltaPhi;
}

// Digitize phi onto the tower grid.
//
// Kept separate from digitize() because phi is periodic while eta/Et are not:
// the generic function saturates at range - 1, which is wrong at both ends of
// the phi axis. Codes count from phi = 0 (index 0 = [0, pi/32)), so a negative
// phi wraps to the top of the range rather than clamping to code 0. The code count is phi_range_ rather than
// 1 << phi_bit_length_ so that the wider v2 phi field keeps the same pi/32
// granularity and the same dynamic range, with its top 3 bits left as padding.
inline unsigned int digitize_phi(double phi) {
    const int nPhi = static_cast<int>(phi_range_);
    const int code = static_cast<int>(std::lround((phi - phi_min_) / phi_granularity_));
    return static_cast<unsigned int>(((code % nPhi) + nPhi) % nPhi);
}

unsigned int digitize(double value, int bit_length, double min_val, double max_val, unsigned int altRange = 0) {
    unsigned int range = (altRange == 0) ? (1u << bit_length) : altRange;
    double scale = double(range) / (max_val - min_val);
    //std::cout << "max_val - scale; " << max_val - (1/scale) << "\n";
    // Check if value is in range
    if (value < min_val) {
        value = min_val;
        //std::cout << "Warning: Value " << value
        //  << " is out of range (" << min_val
        //  << ", " << max_val << ")\n";
    }
    if (value >= max_val){
        return range - 1;
    }

    return static_cast<unsigned int>(std::round((value - min_val) * scale));
}

double calcDeltaR2(double eta1, double phi1, double eta2, double phi2) {
    //std::cout << "eta1: " << eta1 << " eta2: " << eta2 << " phi1: " << phi1 << " phi2: " << phi2 << "\n";
    double dEta = eta1 - eta2;
    double dPhi = std::abs(phi1 - phi2);
    
    // Ensure Δφ is within [-π, π] range
    if (dPhi > M_PI) {
        dPhi = 2 * M_PI - dPhi;
    }

    return dEta * dEta + dPhi * dPhi;
}

unsigned int index_of_min(unsigned int (&in)[nPreSeeds_]) { // FIXME can't use ap_uint anymore...

    unsigned int min_val = in[0];
    unsigned int min_idx = 0;

    if (in[1] < min_val) {
        min_val = in[1];
        min_idx = 1;
    }
    return min_idx;
}

// Size of the truncated (deltaEta, deltaPhi) LUTs: the index just past the last
// pair that can pass the cut. Indexed exactly like the tables it sizes -- rows of
// eta_range code counts, each phi_range / 2 wide, since a wrapped |deltaPhi|
// never exceeds pi. Driven by the code counts and not by the field widths, so
// the wider v2 fields do not inflate the tables past what the grid can produce.
unsigned int calculate_lut_max_size(double cut,
                                    unsigned int eta_range,
                                    unsigned int phi_range,
                                    double eta_granularity,
                                    double phi_granularity,
                                    bool deltaR2orDeltaRBool // true == computing for DeltaR2, false for DeltaR
                                    )
{
    unsigned int last_one_index = 0;
    unsigned int idx = 0;

    for (unsigned int etaIt = 0; etaIt < eta_range; ++etaIt) {
        for (unsigned int phiIt = 0; phiIt < (phi_range / 2); ++phiIt) {
            //std::cout << "etaIt: " << etaIt << " , phiIt: " << phiIt << "\n";
            double deltaPhiWrapped = wrapSym_dbl(phiIt * phi_granularity);
            double etaSquared = std::pow(etaIt * eta_granularity, 2);
            double phiSquared = std::pow(deltaPhiWrapped, 2);
            //std::cout << "etaSquared: " << etaSquared << " , phiSquared: " << phiSquared << "\n";
            double deltaR2orR = 0; 
            if(deltaR2orDeltaRBool) deltaR2orR = etaSquared + phiSquared;
            else deltaR2orR = std::sqrt(etaSquared + phiSquared);
            //std::cout << "deltaR2orR:  "<< deltaR2orR << "\n";
            //std::cout << "last_one_index: " << last_one_index << "\n";
            if (deltaR2orR < cut) {
                //std::cout << "less than cut" << "\n";
                last_one_index = idx;
                if(cut == 0.001){
                    std::cout << "idx: " << idx << " and last_one_index: " << last_one_index << "\n";
                }
            }
            ++idx;
        }
    }
    
    unsigned int lut_max_size = last_one_index + 1;
    if(cut == 0.001){
        std::cout << "lut_max_size: " << lut_max_size << "\n";
    }
    
    return lut_max_size;
}

// The reconstruction tag encodes the pileup scenario: PU200 samples are r16130,
// PU140 samples r16129 (HERNTupler stamps this into the ntuple names). Carrying it
// through to the emulation outputs is what keeps the two scenarios distinguishable
// by file name alone, since both land in the same output directory.
// For the makeInputFileName fallback the ntuple directory is switched as well,
// PU140 ntuples living in the parallel ntuples_PU140 tree.
inline std::string applyPileupTags(std::string path, unsigned int pileup) {
    if (pileup != 140) return path;
    auto replaceFirst = [&path](const std::string& from, const std::string& to) {
        size_t pos = path.find(from);
        if (pos != std::string::npos) path.replace(pos, from.size(), to);
    };
    replaceFirst("_r16130_", "_r16129_");
    replaceFirst("/ntuples/", "/ntuples_PU140/");
    return path;
}

// mc23 ntuples carry their sample name (HERNTupler.C makeOutputFileNameMC23), so for those inputs the output is
// <outputDir>mc23_13p6TeV_<process>_<tags>_<config>: the sample part comes from the input file, not from the
// signalString table below, and new samples need no entry there. JZ<n> becomes JZ: the slices share one output
// name and are told apart by _file<N>, as for mc21. firstConfigTag is where <config> starts in outputPath.
// Inputs without an mc23 name leave outputPath as it is.
inline std::string applyMC23SampleTag(const std::string& outputPath, const std::string& inputPath, const std::string& outputDir, const std::string& firstConfigTag) {
    const size_t start  = inputPath.rfind("mc23_13p6TeV_");
    const size_t end    = inputPath.rfind("DAOD_NTUPLE_GEP");
    const size_t config = outputPath.rfind(firstConfigTag);
    if (start == std::string::npos || end == std::string::npos || end < start || config == std::string::npos) return outputPath;
    std::string sample = inputPath.substr(start, end - start);
    const size_t jz = sample.find("_JZ");
    if (jz != std::string::npos) sample.erase(jz + 3, 1);
    return outputDir + sample + outputPath.substr(config);
}

// Returns input NTuple file name given parameters
std::string makeInputFileName(bool signalBool, std::string signalString,
                              std::string inputRootFilePath = "/home/larsonma/GEPHadronicEventReconstruction/data/inputNTuples/",
                              unsigned int pileup = 200) {
    std::ostringstream ss;

    if (signalBool) {
        if(signalString == "VBF_hh_bbbb_cvv0") ss << inputRootFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv0_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if(signalString == "VBF_hh_bbbb_cvv1") ss << inputRootFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv1_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "ggF_hh_bbbb") ss << inputRootFilePath << "mc21_14TeV_HHbbbb_HLLHC_e8564_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "ZvvHbb") ss << inputRootFilePath << "mc21_14TeV_ZvvH125_bb_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "ttbar_had") ss << inputRootFilePath << "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "Zprime_ttbar") ss << inputRootFilePath << "mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "VBF_HHbbbb") ss << inputRootFilePath << "VBF_HHbbbb_v4/mc21_14TeV_HHbbbb_HLLHC_VBF_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "Zprime_ttbar_allhad_flatpT") ss << inputRootFilePath << "Zprime_ttbar_allhad_flatpT_v4/mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
        else if (signalString == "ttbar_allhad") ss << inputRootFilePath << "ttbar_allhad_v4/mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
    } else {
        ss << inputRootFilePath << "mc21_14TeV_jj_JZ_e8557_s4422_r16130_DAOD_NTUPLE_GEP.root";
    }
    return applyPileupTags(ss.str(), pileup);
}

// Returns output NTuple file name given parameters
std::string makeOutputFileName(double rMergeCut,
                               unsigned int NIOs,
                               unsigned int nSeeds,
                               double RSquaredCut,
                               bool signalBool,
                               std::string signalString,
                               std::string inputObjectType,
                               std::string seedObjectType,
                               bool useSKObjects,
                               unsigned int algoVersion,
                               double subjetEtThreshold = 25.0,
                               bool enableEtWeightedMidpoint = false,
                               bool minEtSeedPosOptimization = true,
                               double minEtSeedPosOptimizationCut = 20.0,
                               // Default kept for direct callers only; jetTaggerEmulation.cc passes
                               // output_ntuple_dir_ explicitly and that constant is authoritative.
                               std::string outputRootFilePath = "/data/larsonma/LargeRadiusJets/outputNTuplesDev_gjTowerSamples/",
                               bool useEtaSKObjects = false,
                               unsigned int pileup = 200,
                               // E_T threshold [GeV] applied to the INPUT towers fed to the
                               // algorithm; tagged _T<n> in the name. 2 = the original
                               // production, 0 = no cut. Without this in the filename the two
                               // productions are indistinguishable by basename, which collides
                               // their analysis state files (keyed on basename).
                               double inputTowerEtThreshold = 0.0) {
    gSystem->mkdir(outputRootFilePath.c_str());
    std::string usePUSuppress;
    if(useEtaSKObjects){
        usePUSuppress = "EtaSK";
    }
    else if(useSKObjects){
        usePUSuppress = "SK";
    }
    else{
        usePUSuppress = "NoSK";
    }
    std::ostringstream ss;
    if (signalBool) {
        if(signalString == "VBF_hh_bbbb_cvv0") ss << outputRootFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv0_e8557_s4422_r16130_";
        else if(signalString == "VBF_hh_bbbb_cvv1") ss << outputRootFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv1_e8557_s4422_r16130_";
        else if (signalString == "ggF_hh_bbbb") ss << outputRootFilePath << "mc21_14TeV_HHbbbb_HLLHC_e8564_s4422_r16130_";
        else if (signalString == "ZvvHbb") ss << outputRootFilePath << "mc21_14TeV_ZvvH125_bb_e8557_s4422_r16130_";
        else if (signalString == "ttbar_had") ss << outputRootFilePath << "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_";
        else if (signalString == "Zprime_ttbar") ss << outputRootFilePath << "mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_";
        else if (signalString == "VBF_HHbbbb") ss << outputRootFilePath << "mc21_14TeV_HHbbbb_HLLHC_VBF_e8557_s4422_r16130_";
        else if (signalString == "Zprime_ttbar_allhad_flatpT") ss << outputRootFilePath << "mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_";
        else if (signalString == "ttbar_allhad") ss << outputRootFilePath << "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_";
    } else {
        ss << outputRootFilePath << "mc21_14TeV_jj_JZ_e8557_s4422_r16130_";
    }

    ss << "rMerge_" << std::setprecision(3) << rMergeCut << "_"
       << "IOs_" << NIOs << "_"
       << "Seeds_" << nSeeds << "_"
       << "R2_" << std::setprecision(3) << RSquaredCut << "_IO_" << inputObjectType << "_Seed_" << seedObjectType << "_" << usePUSuppress
       << "_T" << static_cast<int>(inputTowerEtThreshold)
       << "_subjetEt" << static_cast<int>(subjetEtThreshold) << "GeV"
       << "_ewm" << static_cast<int>(enableEtWeightedMidpoint)
       << "_mep" << static_cast<int>(minEtSeedPosOptimization)
       << "_mec" << static_cast<int>(minEtSeedPosOptimizationCut) << "GeV"
       << "_v" << algoVersion << ".root";

    return applyPileupTags(ss.str(), pileup);
}

std::string makeOutputTextFileName(double rMergeCut,
                               unsigned int NIOs,
                               unsigned int nSeeds,
                               double RSquaredCut,
                               bool signalBool,
                               std::string signalString,
                               std::string inputObjectType,
                               std::string seedObjectType,
                               bool useSKObjects,
                               unsigned int algoVersion,
                               std::string outputTextFilePath = "/home/larsonma/GEPHadronicEventReconstruction/data/MemPrintsEmulation/",
                               bool useEtaSKObjects = false,
                               unsigned int pileup = 200) {
    std::string usePUSuppress;
    if(useEtaSKObjects){
        usePUSuppress = "EtaSK";
    }
    else if(useSKObjects){
        usePUSuppress = "SK";
    }
    else{
        usePUSuppress = "NoSK";
    }                            
    std::ostringstream ss;
    if (signalBool) {
        if(signalString == "VBF_hh_bbbb_cvv0") ss << outputTextFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv0_e8557_s4422_r16130_";
        else if(signalString == "VBF_hh_bbbb_cvv1") ss << outputTextFilePath << "mc21_14TeV_hh_bbbb_vbf_novhh_cvv1_e8557_s4422_r16130_";
        else if (signalString == "ggF_hh_bbbb") ss << outputTextFilePath << "mc21_14TeV_HHbbbb_HLLHC_e8564_s4422_r16130_";
        else if (signalString == "ZvvHbb") ss << outputTextFilePath << "mc21_14TeV_ZvvH125_bb_e8557_s4422_r16130_";
        else if (signalString == "ttbar_had") ss << outputTextFilePath << "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_";
        else if (signalString == "Zprime_ttbar") ss << outputTextFilePath << "mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_";
        else if (signalString == "VBF_HHbbbb") ss << outputTextFilePath << "mc21_14TeV_HHbbbb_HLLHC_VBF_e8557_s4422_r16130_";
        else if (signalString == "Zprime_ttbar_allhad_flatpT") ss << outputTextFilePath << "mc21_14TeV_flatpT_Zprime_tthad_e8557_s4422_r16130_";
        else if (signalString == "ttbar_allhad") ss << outputTextFilePath << "mc21_14TeV_ttbar_hdamp258p75_allhad_e8557_s4422_r16130_";
    } else {
        ss << outputTextFilePath << "mc21_14TeV_jj_JZ_e8557_s4422_r16130_";
    }
    ss << "rMerge_" << std::setprecision(3) << rMergeCut << "_"
       << "IOs_" << NIOs << "_"
       << "Seeds_" << nSeeds << "_"
       << "R2_" << std::setprecision(3) << RSquaredCut << "_IO_" << inputObjectType << "_Seed_" << seedObjectType << "_" << usePUSuppress << "_v" << algoVersion << ".dat";

    return applyPileupTags(ss.str(), pileup);
}

// Returns LUT file name given parameters. Files are split into a per-algoVersion subdirectory
// (v2 == basic, v3 == advanced) so the two algorithms' LUTs -- which use different bit widths --
// can't be mixed up when pointing HLS synthesis at them.
std::string makeInputLUTFileName(double rMergeCut,
                                 double RSquaredCut,
                                 std::string LUTType,
                                 unsigned int algoVersion,
                                 std::string inputLUTFilePath = "LUTs/") {
    std::ostringstream ss;
    ss << inputLUTFilePath << "v" << algoVersion << "/"
       << "LUT_" << LUTType << "_rMerge_" << std::setprecision(4) << rMergeCut << "_"
       << "R2_" << std::setprecision(3) << RSquaredCut << ".h";

    return ss.str();
}

// Returns Constants.h file name given parameters
std::string makeInputConstantsFileName(double rMergeCut,
                                       unsigned int NIOs,
                                       unsigned int nSeeds,
                                       double RSquaredCut,
                                       unsigned int algoVersion,
                                       std::string constantsFilePath = "/home/larsonma/GEPHadronicEventReconstruction/algorithm/emulation/LUT_Constants_Generation/constants/") {
    std::ostringstream ss;
    ss << constantsFilePath << "constants_rMerge_" << std::setprecision(4) << rMergeCut << "_"
       << "R2_" << std::setprecision(3) << RSquaredCut << "_IOs_" << NIOs << "_"
       << "Seeds_" << nSeeds << "_v" << algoVersion << ".h";

    return ss.str();
}


void write_constants_header(const std::string& header_path,
                            double r2Cut, // nominally 1.21 (R_jet = 1.1) - needs to be re-optimized
                            double rMergeCut, // 0.001 for basic (disables this), between 1.25 - 2.0 for adv 
                            unsigned int maxObjectsConsidered, // nominally 8 for basic, 8 (cone jets) or 128 (towers) for adv 
                            unsigned int nSeedsOutput, // assumed to be always 2 - 2 large-R jets should capture all relevant information in the event based on existing studies, changing it from 2 will likely break things! 
                            unsigned int nSeedsInput, // up to 10, used for subjet finding
                            unsigned int nProtoSeeds, // up to 6, used for seed position optimization
                            unsigned int total_bits_, // 64 for basic, adv for now.. 
                            unsigned int et_bit_length_, // 13 for basic & adv
                            unsigned int eta_bit_length_, // 10 for both (standard TOB format) - field width only, see eta_range_
                            unsigned int eta_range_, // 98 for both: the GEP tower grid, (4.9 - -4.9) / 0.1
                            unsigned int phi_bit_length_, // 9 for both (standard TOB format) - field width only, see phi_range_
                            unsigned int phi_range_, // 64 for both: the GEP tower grid, 2*pi / (pi/32)
                            unsigned int max_R_8b_lut_size_, // 8, only needed for advanced algorithm, provides 2 * R_cut / 256 = ~0.09 granularity in deltaR
                            unsigned int substruct_0_bit_length_, // number of subjets for large-R jet - ALREADY IMPLEMENTED IN HLS
                            unsigned int substruct_1_bit_length_, // TBD - for now LRJ 1 subjetiness (tau_1)
                            unsigned int substruct_2_bit_length_, // TBD - for now LRJ 2 subjetiness (tau_2)
                            unsigned int substruct_3_bit_length_, // TBD - for now LRJ Mass approx (deltaR subjets * E_T subjets)
                            unsigned int substruct_4_bit_length_, // TBD - for now  LRJ Psi_R
                            unsigned int algoVersion) // 2 (basic) or 3 (advanced) following naming convention of US ATLAS timeline
{
    std::ofstream out(header_path);
    if (!out) {
        std::cerr << "Failed to open " << header_path << " for writing.\n";
        return;
    }

    // choose a stable formatting for floating-point values in the header
    out.setf(std::ios::fixed);
    out << std::setprecision(4);

    // ---- file begins ----
    out << "// Constants used by JetTagger Emulation\n\n";
    out << "#include <cmath>\n";

    // Fixed (from your template)
    out << "static inline uint32_t maskN(unsigned n) { return (n >= 32) ? 0xFFFFFFFFu : ((1u << n) - 1u); }\n";
    out << "constexpr unsigned int algoVersion_ = " << algoVersion << ";\n";
    out << "constexpr unsigned int nSeedsInput_ = " << nSeedsInput << ";\n";
    out << "constexpr unsigned int nProtoSeeds_ = " << nProtoSeeds << ";\n";
    out << "constexpr unsigned int nSeedsOutput_ = " << nSeedsOutput << ";\n";
    out << "constexpr unsigned int max_R_8b_lut_size_ = " << max_R_8b_lut_size_ << ";\n";
    out << "constexpr unsigned int maxObjectsConsidered_ = " << maxObjectsConsidered << ";\n";
    out << "constexpr double r2Cut_ = " << r2Cut << ";\n";
    out << "constexpr double rCut_ = " << sqrt(r2Cut) << ";\n";
    out << "constexpr double rMergeCut_ = " << rMergeCut << ";\n";
    out << "constexpr unsigned int et_bit_length_ = " << et_bit_length_ << ";\n";
    out << "constexpr unsigned int eta_bit_length_ = " << eta_bit_length_ << ";\n";
    out << "constexpr unsigned int phi_bit_length_ = " << phi_bit_length_ << ";\n";
    out << "constexpr unsigned int num_subjets_length_ = " << substruct_0_bit_length_ << ";\n";
    out << "constexpr unsigned int mass_approx_bit_length_ = " << substruct_3_bit_length_ << ";\n";
    out << "constexpr unsigned int N_subjetiness_bit_length_ = " << substruct_1_bit_length_ << ";\n";
    out << "constexpr unsigned int psi_R_bit_length_ = " << substruct_4_bit_length_ << ";\n";
    out << "constexpr unsigned int deltaR_lut_length_ = 8;\n"; // maybe this shouldn't be hard-coded? 
    out << "constexpr unsigned int padded_zeroes_length_ = 64 - et_bit_length_ - eta_bit_length_ - phi_bit_length_ - num_subjets_length_;\n"; // For now only include substruct 0 - only this is included in HLS currently!
    out << "constexpr unsigned int total_bits_output_ = padded_zeroes_length_ + num_subjets_length_ + et_bit_length_ + eta_bit_length_ + phi_bit_length_;\n";
    // ---- digitization grid ----
    // Both versions describe the same physical grid, the GEP tower grid: 98 eta
    // towers of 0.1 spanning |eta| < 4.9 and 64 phi towers of pi/32 spanning the
    // full 2*pi. They differ only in the width of the fields the codes are packed
    // into, so the dynamic range and granularity come from the code counts
    // eta_range_ / phi_range_, never from eta_bit_length_ / phi_bit_length_; the
    // unused high bits of the wider v2 fields are zero padding.
    // eta_min_ / phi_min_ are the first tower centre and *_max_ one LSB past the
    // last, on the tower centres of Athena's CaloTowerContainer::configureGrid(98,-4.9,4.9,64),
    // so a tower centre digitizes to an integer code with no round-half tie and
    // undigitize_eta / undigitize_phi return the centre it came from. Phi codes
    // count from phi = 0 (index 0 = [0, pi/32)); undigitized phi is wrapped to (-pi, pi].
    out << "constexpr unsigned int eta_range_ = " << eta_range_ << ";\n";
    out << "constexpr unsigned int phi_range_ = " << phi_range_ << ";\n";
    out << "constexpr double eta_granularity_ = 0.1;\n";
    out << "constexpr double eta_min_ = -4.85;\n";
    out << "constexpr double eta_max_ = eta_min_ + eta_range_ * eta_granularity_;\n";
    out << "constexpr double phi_granularity_ = (2 * M_PI) / double(phi_range_);\n"; // pi/32
    out << "constexpr double phi_min_ = phi_granularity_ / 2;\n"; // phi index 0 = [0, pi/32)
    out << "constexpr double phi_max_ = phi_min_ + phi_range_ * phi_granularity_;\n";
    out << "constexpr unsigned int pi_digitized_in_phi_ = phi_range_ / 2;\n"; // 32
    out << "const int PI_D     =  int(pi_digitized_in_phi_);\n"; // 32
    out << "const int TWO_PI_D =  int(phi_range_);\n"; // wrap period: the full circle is phi_range_ codes
    out << "constexpr unsigned int et_min_ = 0;\n";
    out << "constexpr unsigned int et_max_ = 2048;\n";
    out << "constexpr double et_granularity_ = (et_max_ - et_min_) / double((1 << et_bit_length_));\n"; // 0.25 GeV
    out << "constexpr double deltaR_granularity_ = (2 * rCut_) / double((1 << deltaR_lut_length_));\n"; 
    out << "constexpr double psi_R_granularity_ = (2 * rCut_) / double((1 << deltaR_lut_length_)) ;\n";
    out << "constexpr double massApproxRawLSB_GeV_  = et_granularity_ * deltaR_granularity_ ;\n";
    out << "constexpr double massApprox_max_  = 512;\n"; // in GeV
    out << "constexpr double massApproxNewLSB_GeV_ = massApprox_max_ / (1 << mass_approx_bit_length_);\n";
    out << "constexpr double massApproxScaleFactor_ = massApproxNewLSB_GeV_ / massApproxRawLSB_GeV_;\n"; 
    out << "constexpr unsigned int massApproxDivisor_ = static_cast<unsigned int>(massApproxScaleFactor_ + 0.5);\n"; // rounded
    out << "constexpr double mass_approx_granularity_ = massApprox_max_ / (1 << mass_approx_bit_length_);\n"; // 2 GeV
    out << "constexpr double N_subjetiness_granularity_ = (1.0) / (1 << N_subjetiness_bit_length_) ;\n"; // FIXME replace these with correct values! 
    // The arithmetic (non-LUT) deltaR^2 path adds deltaEta and deltaPhi code
    // counts in quadrature, so it has to assume one LSB for both axes. On the
    // real tower grid they differ by 1.9% (0.1 vs pi/32), which makes that path
    // read the cone as 1.9% tighter in phi than in eta. The deltaR2Cut / deltaR
    // LUTs use the two granularities separately and do not have this bias.
    out << "constexpr double deltaR2_granularity_ = eta_granularity_ * eta_granularity_;\n";
    out << "constexpr unsigned int digitized_delta_R2Cut_ = static_cast<unsigned int>(r2Cut_/deltaR2_granularity_ + 0.5);\n";
    out << "constexpr unsigned int digitized_d_search_squared_ = static_cast<unsigned int>(((rMergeCut_) * (rMergeCut_))/deltaR2_granularity_ + 0.5);\n";
    out << "constexpr unsigned int total_bits_ = padded_zeroes_length_ + num_subjets_length_ + et_bit_length_ + eta_bit_length_ + phi_bit_length_;\n";
    out << "// MSB -> LSB word order is substruct_0 | phi | eta | et, i.e. et occupies the LSBs\n";
    out << "constexpr unsigned int et_low_   = 0;\n";
    out << "constexpr unsigned int et_high_  = et_low_ + et_bit_length_ - 1;\n";

    out << "constexpr unsigned int eta_low_  = et_high_ + 1;\n";
    out << "constexpr unsigned int eta_high_ = eta_low_ + eta_bit_length_ - 1;\n";

    out << "constexpr unsigned int phi_low_  = eta_high_ + 1;\n";
    out << "constexpr unsigned int phi_high_ = phi_low_ + phi_bit_length_ - 1;\n";

    out << "constexpr unsigned int substruct_0_bit_low_  = phi_high_ + 1;\n";
    out << "constexpr unsigned int substruct_0_bit_high_ = substruct_0_bit_low_ + num_subjets_length_ - 1;\n";

    //out << "constexpr unsigned int substruct_1_bit_low_  = substruct_0_bit_high_ + 1;\n";
    //out << "constexpr unsigned int substruct_1_bit_high_ = substruct_1_bit_low_ + substruct_1_bit_length_ - 1;\n";

    out << "constexpr unsigned int padded_zeroes_low_  = substruct_0_bit_high_ + 1;\n";
    out << "constexpr unsigned int padded_zeroes_high_ = padded_zeroes_low_ + padded_zeroes_length_ - 1;\n";

    out << "constexpr unsigned int nPreSeeds_ = nProtoSeeds_ - nSeedsOutput_;\n"; // FIXME unhard code this to account for when using cone jets! 

    out << "static const unsigned int lutR_8b_[max_R_8b_lut_size_] = \n";
    out << "#include \"deltaRLUT_8b.h\"\n";
    out << ";\n\n";

    // ---- file ends ----
    std::cout << "writing constants file to: " << header_path << "\n";
    out.close();
}