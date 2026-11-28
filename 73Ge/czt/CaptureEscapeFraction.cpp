// The 95.902 keV line's K X-ray escapes, measured.
//
// Captures inside the crystal: the 01/15 beam background run has no shield,
// so its line comes from captures in the CZT's own cathode layer
// (Capture96Positions.cpp), and no Pb, so the Cd K-alpha escapes stand clear
// of Pb K-alpha2. Both Cd escape pairs are fitted as one yield, Cd K-alpha
// held to Cd K-beta by ReferenceLines' series ratio; that is the measurement
// ESCAPES_INSIDE takes. It is an unbinned AU fit (RooFitUtils) over the
// direct fit's range (DIRECT_WINDOW_LO-HI): the Cd K-beta1' escape the one
// free peak, the other escapes linked to its yield (AddLinkedLines), width and
// tail held, on the quadratic continuum that range prefers; a straight line
// over the same range, fitted first and the quadratic's start, is printed
// with the curvature's significance. It opens AU's editor as production's
// fits do, its accepted state saved in plots/czt/chain/escapes_0115/fits and
// seeding later runs; ESCAPE_EDITOR=off keeps it closed. Its alternatives (the
// photopeak width, a straight line over 66-74.5 keV) and the two series
// fitted apart are printed beside it, and the same fit is tried on the 01/16
// no-shield runs on the 01/15 calibration.
//
// The Cd-shield background runs of 01/13: does their spectrum carry the
// in-crystal escapes or the shield's (ESCAPES_OUTSIDE, Geant4)? Pb K-alpha
// lies over the Cd K-alpha escapes there, so the Cd K-beta escape is fitted
// beside free Pb K-alpha lines, and the two complete fraction sets are
// compared by their Baker-Cousins chi2.
//
// For the 95.902 keV line and the Cd-shield runs, the production energies
// (the calibrated trees of PRODUCTION_TAG) are binned one comb period wide at
// N_RATESUB_PHASES starting points, as production bins them, and the starting
// points are averaged. The 95.902 keV line is production's
// AverageCaptureLine. Escape lines sit at the line's centroid minus the SRD
// 128 X-ray energies with ReferenceLines' shares; the Te escapes, too weak to
// fit, follow Cd K-alpha by Geant4's ratios. Binned Poisson likelihood.
//
// The model is also fitted to the Geant4 run of captures in the crystal, its
// deposits smeared with the escape lines' measured width: the check that the
// lines, shares and ratios production holds describe the simulated escapes.
//
// Writes results/escape_fractions.result and the dissertation's figures of
// the 01/15 escapes and of the model on the simulation
// (plots/czt/figures/czt_escapes_0115, log_czt_escapes_geant4).
//
// Usage: root -b -q 'CaptureEscapeFraction.cpp+'
#include "Constants.hpp"
#include "FigureStyle.hpp"
#include "GainTransferFit.hpp"
#include "InitUtils.hpp"
#include "PlottingUtils.hpp"
#include "ProjectPaths.hpp"
#include "ReferenceLines.hpp"

#include <TCanvas.h>
#include <TChain.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TRandom3.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>

namespace {

const char *const PRODUCTION_TAG = "tau20_sigpb_esc_pxday";
// The in-crystal escape window and its continuum: the range of the day-2
// direct fit the fractions go into, on the continuum that range prefers. Its
// curvature there is 3.2 sigma from a straight line, the line's Pearson chi2
// 8-15 above the quadratic's at every comb phase, and a line leaves the
// fraction 14% high. The alternative is a straight line over 66-74.5 keV,
// where one fits.
const Double_t INSIDE_WINDOW_LO_KEV = DIRECT_WINDOW_LO,
               INSIDE_WINDOW_HI_KEV = DIRECT_WINDOW_HI;
const Bool_t MEASUREMENT_QUADRATIC = kTRUE;
const Double_t LINEAR_WINDOW_LO_KEV = 66.0, LINEAR_WINDOW_HI_KEV = 74.5;

// Where the comb-binned histograms the 95.902 keV line is fitted in start,
// as they always have, apart from the escape window.
const Double_t CAPTURE_HISTS_LO_KEV = 64.0;
const Double_t SHIELD_WINDOW_LO_KEV = 66.0, SHIELD_WINDOW_HI_KEV = 77.0;
const Double_t PB_CHECK_LO_KEV = 73.8, PB_CHECK_HI_KEV = 77.0;
const Double_t CONTINUUM_PIVOT_KEV = 70.0;
// Cd K-alpha escapes per Cd K-beta escape, the ratio the tied fits hold:
// Geant4's for captures inside the crystal.
const Double_t CD_KA_OVER_KB = GEANT4_INSIDE_CD_KA_OVER_CD_KB;
// Whether the escape measurement holds its lines' Gaussian width at the 01/15
// 95.902 keV line's (kTRUE) or fits it. AU's saved editor states carry
// parameter values and the range, not which parameters are held: that is
// this macro's configuration, so a width freed in the editor is fitted on
// later runs only if this says so. The tail is always held.
const Bool_t MEASUREMENT_HOLDS_SIGMA = kTRUE;

// Parameters of EscapeWindowModel.
enum EscapeWindowParameter {
  kContinuum = 0, // counts per bin at CONTINUUM_PIVOT_KEV
  kSlope,         // per keV
  kCurvature,     // per keV^2, fixed at zero but for the alternative
  kSigma,
  kTailHeightRatio,
  kTauOverSigma,
  kBinWidth,
  kCaptureMu,
  kCdKalphaYield, // unused while kCdKalphaOverCdKbeta is set
  kCdKbetaYield,
  kCdKalphaOverCdKbeta,  // fixed; 0 frees Cd K-alpha
  kTeKalphaOverCdKalpha, // fixed
  kTeKbetaOverTeKalpha,  // fixed
  kPbKalpha2Yield,       // fixed at zero without Pb
  kPbKalpha1Yield,
  kPbKalpha2Mu,
  kPbKalpha1Mu,
  kNParameters
};

Double_t LineWithTail(Double_t x, Double_t mu, Double_t sigma,
                      Double_t gaus_yield, Double_t tail_height_ratio,
                      Double_t tau_over_sigma, Double_t bin_width) {
  Double_t height =
      gaus_yield * bin_width / (sigma * TMath::Sqrt(2.0 * TMath::Pi()));
  Double_t at[1] = {x};
  Double_t gaus[3] = {mu, sigma, height};
  Double_t tail[6] = {mu,  sigma, height * tail_height_ratio, tau_over_sigma,
                      0.0, 0.0};
  return FittingFunctions::Gaussian(at, gaus) +
         FittingFunctions::LowTail(at, tail);
}

Double_t Continuum(Double_t x, const Double_t *p) {
  Double_t dx = x - CONTINUUM_PIVOT_KEV;
  return p[kContinuum] + p[kSlope] * dx + p[kCurvature] * dx * dx;
}

// The Gaussian yield of escape series s, numbered as ESCAPE_SERIES: Cd
// K-alpha, Cd K-beta, Te K-alpha, Te K-beta.
Double_t SeriesYield(const Double_t *p, Int_t s) {
  Double_t cd_kalpha = p[kCdKalphaOverCdKbeta] > 0
                           ? p[kCdKalphaOverCdKbeta] * p[kCdKbetaYield]
                           : p[kCdKalphaYield];
  if (s == 0)
    return cd_kalpha;
  if (s == 1)
    return p[kCdKbetaYield];
  Double_t te_kalpha = cd_kalpha * p[kTeKalphaOverCdKalpha];
  if (s == 2)
    return te_kalpha;
  return te_kalpha * p[kTeKbetaOverTeKalpha];
}

// The escapes of one series (0-3), or of all four with series = -1.
Double_t Escapes(Double_t x, const Double_t *p, Int_t series) {
  Double_t sum = 0;
  for (Int_t i = 0; i < N_ESCAPE_LINES; i++) {
    if (series >= 0 && ESCAPE_SERIES[i] != series)
      continue;
    Double_t yield =
        SeriesYield(p, ESCAPE_SERIES[i]) * GEANT4_INSIDE_SERIES_SHARE[i];
    sum += LineWithTail(x, p[kCaptureMu] - ESCAPE_XRAY_KEV[i], p[kSigma], yield,
                        p[kTailHeightRatio], p[kTauOverSigma], p[kBinWidth]);
  }
  return sum;
}

Double_t PbLines(Double_t x, const Double_t *p) {
  return LineWithTail(x, p[kPbKalpha2Mu], p[kSigma], p[kPbKalpha2Yield],
                      p[kTailHeightRatio], p[kTauOverSigma], p[kBinWidth]) +
         LineWithTail(x, p[kPbKalpha1Mu], p[kSigma], p[kPbKalpha1Yield],
                      p[kTailHeightRatio], p[kTauOverSigma], p[kBinWidth]);
}

Double_t EscapeWindowModel(Double_t *x, Double_t *p) {
  return Continuum(x[0], p) + Escapes(x[0], p, -1) + PbLines(x[0], p);
}

// How the escapes enter a window fit.
enum EscapeMode {
  kCdTied,  // one free Cd yield, K-alpha held to K-beta by the series ratio
  kCdApart, // Cd K-alpha and K-beta free apart
  kFixedSet // every series at a given set of fractions
};

struct WindowFitConfig {
  Double_t lo = INSIDE_WINDOW_LO_KEV, hi = INSIDE_WINDOW_HI_KEV;
  Bool_t quadratic = kFALSE;
  Double_t fixed_sigma = -1.0; // <= 0 frees the width
  // Free Pb K-alpha lines in the window, with the escapes' width and tail.
  Bool_t with_pb = kFALSE;
  EscapeMode mode = kCdTied;
  Double_t te_kalpha_over_cd_kalpha = GEANT4_INSIDE_TE_KA_OVER_CD_KA;
  Double_t te_kbeta_over_te_kalpha = GEANT4_INSIDE_TE_KB_OVER_TE_KA;
  const EscapeFractions *fixed_set = nullptr;
};

struct EscapeFit {
  Bool_t valid = kFALSE;
  // The two fitted series, Cd K-alpha and Cd K-beta.
  Double_t series_yield[2] = {0, 0};
  Double_t series_yield_err[2] = {0, 0};
  Double_t sigma = 0;
  Double_t chi2 = 0; // Pearson, for the figure
  Int_t ndf = 0;
  Double_t baker_cousins = 0;
  std::vector<Double_t> parameters;
};

// Pearson chi2 and the Baker-Cousins likelihood chi2 of the model over the
// window's bins.
void WindowChi2(TH1D *h, TF1 &model, Double_t lo, Double_t hi, Int_t n_free,
                Double_t &chi2, Int_t &ndf, Double_t &baker_cousins) {
  chi2 = 0;
  baker_cousins = 0;
  Int_t n_bins = 0;
  for (Int_t b = h->FindBin(lo); b <= h->FindBin(hi); b++) {
    Double_t x = h->GetBinCenter(b);
    if (x < lo || x > hi)
      continue;
    Double_t expected = model.Eval(x);
    if (expected <= 0)
      continue;
    Double_t observed = h->GetBinContent(b);
    chi2 += (observed - expected) * (observed - expected) / expected;
    baker_cousins += 2.0 * (expected - observed);
    if (observed > 0)
      baker_cousins += 2.0 * observed * TMath::Log(observed / expected);
    n_bins++;
  }
  ndf = n_bins - n_free;
}

Double_t BinAt(TH1D *h, Double_t x) { return h->GetBinContent(h->FindBin(x)); }

EscapeFit FitEscapeWindow(TH1D *h, const CaptureLine &line,
                          const RateSubShape &shape, const WindowFitConfig &cfg,
                          const TString &tag) {
  EscapeFit out;
  TF1 model("escape_window_" + tag, EscapeWindowModel, cfg.lo, cfg.hi,
            kNParameters);
  Double_t bin = h->GetBinWidth(1);
  Double_t level_lo = BinAt(h, cfg.lo + 0.5);
  Double_t level_hi = BinAt(h, cfg.with_pb ? cfg.hi - 0.3 : cfg.hi - 2.5);
  Double_t span = (cfg.with_pb ? cfg.hi - 0.8 : cfg.hi - 3.0) - cfg.lo;
  model.SetParameter(kContinuum, 0.5 * (level_lo + level_hi));
  model.SetParameter(kSlope, (level_hi - level_lo) / span);
  model.SetParameter(kCurvature, 0.0);
  if (!cfg.quadratic)
    model.FixParameter(kCurvature, 0.0);
  model.SetParameter(kSigma, 0.85);
  model.SetParLimits(kSigma, 0.5, 1.3);
  if (cfg.fixed_sigma > 0)
    model.FixParameter(kSigma, cfg.fixed_sigma);
  model.FixParameter(kTailHeightRatio, shape.ge_tail_height_ratio);
  model.FixParameter(kTauOverSigma, shape.ge_tau_over_sigma);
  model.FixParameter(kBinWidth, bin);
  model.FixParameter(kCaptureMu, line.mu);

  model.FixParameter(kCdKalphaOverCdKbeta, 0.0);
  model.FixParameter(kTeKalphaOverCdKalpha, cfg.te_kalpha_over_cd_kalpha);
  model.FixParameter(kTeKbetaOverTeKalpha, cfg.te_kbeta_over_te_kalpha);
  model.SetParameter(kCdKalphaYield,
                     line.gaus_yield * ESCAPES_INSIDE.series[0]);
  model.SetParameter(kCdKbetaYield, line.gaus_yield * ESCAPES_INSIDE.series[1]);
  if (cfg.mode == kCdTied) {
    model.FixParameter(kCdKalphaYield, 0.0);
    model.FixParameter(kCdKalphaOverCdKbeta, CD_KA_OVER_KB);
  } else if (cfg.mode == kFixedSet) {
    const EscapeFractions &f = *cfg.fixed_set;
    model.FixParameter(kCdKalphaYield, line.gaus_yield * f.series[0]);
    model.FixParameter(kCdKbetaYield, line.gaus_yield * f.series[1]);
    model.FixParameter(kTeKalphaOverCdKalpha, f.series[2] / f.series[0]);
    model.FixParameter(kTeKbetaOverTeKalpha, f.series[3] / f.series[2]);
  }

  if (cfg.with_pb) {
    Double_t continuum0 = 0.5 * (level_lo + level_hi);
    Double_t to_yield = 0.85 * TMath::Sqrt(2.0 * TMath::Pi()) / bin;
    model.SetParameter(
        kPbKalpha2Yield,
        TMath::Max(BinAt(h, ReferenceLines::PB_KA2) - continuum0, 1.0) *
            to_yield);
    model.SetParameter(
        kPbKalpha1Yield,
        TMath::Max(BinAt(h, ReferenceLines::PB_KA1) - continuum0, 1.0) *
            to_yield);
    model.SetParameter(kPbKalpha2Mu, ReferenceLines::PB_KA2);
    model.SetParLimits(kPbKalpha2Mu, ReferenceLines::PB_KA2 - 0.3,
                       ReferenceLines::PB_KA2 + 0.3);
    model.SetParameter(kPbKalpha1Mu, ReferenceLines::PB_KA1);
    model.SetParLimits(kPbKalpha1Mu, ReferenceLines::PB_KA1 - 0.3,
                       ReferenceLines::PB_KA1 + 0.3);
  } else {
    model.FixParameter(kPbKalpha2Yield, 0.0);
    model.FixParameter(kPbKalpha1Yield, 0.0);
    model.FixParameter(kPbKalpha2Mu, ReferenceLines::PB_KA2);
    model.FixParameter(kPbKalpha1Mu, ReferenceLines::PB_KA1);
  }

  TFitResultPtr fr = h->Fit(&model, "S L Q R N");
  Bool_t width_railed = cfg.fixed_sigma <= 0 && ParameterAtLimit(model, kSigma);
  if (!fr.Get() || !fr->IsValid() || fr->Status() != 0 ||
      fr->CovMatrixStatus() != 3 || width_railed) {
    std::cerr << "ERROR: the escape window of " << tag
              << " did not converge cleanly" << std::endl;
    return out;
  }
  const Double_t *p = model.GetParameters();
  out.series_yield[0] = SeriesYield(p, 0);
  out.series_yield_err[0] =
      cfg.mode == kCdTied ? CD_KA_OVER_KB * model.GetParError(kCdKbetaYield)
                          : model.GetParError(kCdKalphaYield);
  out.series_yield[1] = model.GetParameter(kCdKbetaYield);
  out.series_yield_err[1] = model.GetParError(kCdKbetaYield);
  out.sigma = model.GetParameter(kSigma);
  WindowChi2(h, model, cfg.lo, cfg.hi, model.GetNumberFreeParameters(),
             out.chi2, out.ndf, out.baker_cousins);
  for (Int_t i = 0; i < kNParameters; i++)
    out.parameters.push_back(model.GetParameter(i));
  out.valid = kTRUE;
  return out;
}

// The escape window's model, Cd K-alpha escapes only, plus Pb K-alpha1 with
// its Gaussian yield in the parameter after the window's.
Double_t PbCheckModel(Double_t *x, Double_t *p) {
  return Continuum(x[0], p) + Escapes(x[0], p, 0) +
         LineWithTail(x[0], ReferenceLines::PB_KA1, p[kSigma], p[kNParameters],
                      p[kTailHeightRatio], p[kTauOverSigma], p[kBinWidth]);
}

// Pb K-alpha1 above the 01/15 window, on a linear continuum with the high
// side of the Cd K-alpha escapes fixed at the window's fit.
void CheckPbKalpha1(TH1D *h, const EscapeFit &fit) {
  const Int_t n = kNParameters + 1;
  TF1 model("pb_check", PbCheckModel, PB_CHECK_LO_KEV, PB_CHECK_HI_KEV, n);
  for (Int_t i = 0; i < kNParameters; i++)
    model.FixParameter(i, fit.parameters[i]);
  model.ReleaseParameter(kContinuum);
  model.ReleaseParameter(kSlope);
  model.SetParameter(kNParameters, 0.0);
  TFitResultPtr fr = h->Fit(&model, "S L Q R N");
  std::cout << std::fixed << std::setprecision(1) << "Pb K-alpha1 check ("
            << PB_CHECK_LO_KEV << "-" << PB_CHECK_HI_KEV
            << " keV): Gaussian yield " << std::setprecision(0)
            << model.GetParameter(kNParameters) << " +/- "
            << model.GetParError(kNParameters) << " against Cd K-alpha escapes "
            << fit.series_yield[0]
            << (fr.Get() && fr->IsValid() ? "" : " (fit not valid)")
            << std::endl;
}

// "Name value error fixed" lines of a saved RooFitUtils fit state.
Bool_t ReadSavedParameter(const TString &path, const TString &name,
                          Double_t &value) {
  std::ifstream in(path.Data());
  if (!in) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    return kFALSE;
  }
  std::string text;
  while (std::getline(in, text)) {
    std::istringstream fields(text);
    std::string key;
    Double_t number = 0;
    fields >> key >> number;
    if (TString(key.c_str()) == name) {
      value = number;
      return kTRUE;
    }
  }
  std::cerr << "ERROR: no " << name << " in " << path << std::endl;
  return kFALSE;
}

// The tail parameters of peak `index` of a saved state, as PeakFitResult
// carries them: the tail amplitude is the Gaussian yield times the
// full-range yield ratio the state stores.
Bool_t ReadSavedTail(const TString &path, Int_t index, PeakFitResult &peak) {
  Double_t gaus = 0, ratio = 0, rho = 0;
  if (!ReadSavedParameter(path, Form("GausAmplitude%d", index), gaus) ||
      !ReadSavedParameter(path, Form("LowExpTailAmplitude%d", index), ratio) ||
      !ReadSavedParameter(path, Form("LowExpTailRatio%d", index), rho))
    return kFALSE;
  peak.gaus_amplitude = gaus;
  peak.low_exp_tail_amplitude = gaus * ratio;
  peak.low_exp_tail_ratio = rho;
  return kTRUE;
}

TF1 *ReadCalibration(const TString &path) {
  TFile file(path, "READ");
  TF1 *cal =
      file.IsZombie() ? nullptr : dynamic_cast<TF1 *>(file.Get("calibration"));
  if (!cal) {
    std::cerr << "ERROR: no calibration in " << path << std::endl;
    return nullptr;
  }
  return (TF1 *)cal->Clone();
}

// Empty histograms of [lo, hi] in bins of one comb period, starting at
// N_RATESUB_PHASES points across a bin.
std::vector<TH1D *> EmptyPhaseHists(const TString &name, Double_t lo,
                                    Double_t hi, Double_t bin) {
  std::vector<TH1D *> hists;
  Int_t n_bins = (Int_t)TMath::Nint((hi - lo) / bin);
  for (Int_t k = 0; k < N_RATESUB_PHASES; k++) {
    Double_t start = lo + k * bin / N_RATESUB_PHASES;
    TH1D *h =
        new TH1D(Form("%s_phase%d", name.Data(), k), ";Energy [keV];Counts",
                 n_bins, start, start + n_bins * bin);
    h->SetDirectory(nullptr);
    hists.push_back(h);
  }
  return hists;
}

std::vector<TH1D *> BuildCountHists(const TString &path, const TString &name,
                                    Double_t lo, Double_t hi, Double_t bin) {
  std::vector<TH1D *> hists;
  TFile file(path, "READ");
  TTree *tree = file.IsZombie()
                    ? nullptr
                    : dynamic_cast<TTree *>(file.Get("calibrated_tree"));
  if (!tree) {
    std::cerr << "ERROR: no calibrated_tree in " << path << std::endl;
    return hists;
  }
  hists = EmptyPhaseHists(name, lo, hi, bin);
  Float_t energy = 0;
  tree->SetBranchAddress("depositedEnergykeV", &energy);
  Long64_t n_entries = tree->GetEntries();
  for (Long64_t j = 0; j < n_entries; j++) {
    tree->GetEntry(j);
    for (Int_t k = 0; k < N_RATESUB_PHASES; k++)
      hists[k]->Fill(energy);
  }
  tree->ResetBranchAddresses();
  return hists;
}

void DeleteHists(std::vector<TH1D *> &hists) {
  for (size_t k = 0; k < hists.size(); k++)
    delete hists[k];
  hists.clear();
}

std::vector<EscapeFit> FitPhases(const std::vector<TH1D *> &hists,
                                 const CaptureLine &line,
                                 const RateSubShape &shape,
                                 const WindowFitConfig &cfg,
                                 const TString &tag) {
  std::vector<EscapeFit> fits;
  for (size_t k = 0; k < hists.size(); k++)
    fits.push_back(FitEscapeWindow(hists[k], line, shape, cfg,
                                   Form("%s_phase%d", tag.Data(), (Int_t)k)));
  return fits;
}

// One series' fraction of the line's Gaussian yield over the phases: the
// mean, the mean fit error (with the line yield's) and the phases' rms.
struct Fraction {
  Bool_t valid = kFALSE;
  Double_t value = 0, stat = 0, phase_rms = 0;
};

Fraction SeriesFraction(const std::vector<EscapeFit> &fits,
                        const CaptureLine &line, Int_t series) {
  Fraction out;
  Double_t sum = 0, sum2 = 0, sum_err = 0;
  Int_t n = 0;
  for (size_t k = 0; k < fits.size(); k++) {
    if (!fits[k].valid)
      continue;
    Double_t f = fits[k].series_yield[series] / line.gaus_yield;
    Double_t f_err = TMath::Sqrt(
        TMath::Power(fits[k].series_yield_err[series] / line.gaus_yield, 2) +
        TMath::Power(f * line.gaus_yield_err / line.gaus_yield, 2));
    sum += f;
    sum2 += f * f;
    sum_err += f_err;
    n++;
  }
  if (n == 0)
    return out;
  out.valid = kTRUE;
  out.value = sum / n;
  out.stat = sum_err / n;
  out.phase_rms =
      TMath::Sqrt(TMath::Max(sum2 / n - out.value * out.value, 0.0));
  return out;
}

Double_t MeanBakerCousins(const std::vector<EscapeFit> &fits) {
  Double_t sum = 0;
  Int_t n = 0;
  for (size_t k = 0; k < fits.size(); k++) {
    if (!fits[k].valid)
      continue;
    sum += fits[k].baker_cousins;
    n++;
  }
  return n > 0 ? sum / n : 0.0;
}

void PrintFraction(const TString &label, const char *series,
                   const Fraction &f) {
  if (!f.valid)
    return;
  std::cout << label << " " << series << " escape fraction: " << std::fixed
            << std::setprecision(4) << f.value << " +/- " << f.stat
            << " (phase rms " << f.phase_rms << ")" << std::endl;
}

TGraph *CurveOf(const std::vector<Double_t> &p, Int_t series, Double_t lo,
                Double_t hi) {
  const Int_t n_points = 600;
  TGraph *g = new TGraph(n_points);
  for (Int_t i = 0; i < n_points; i++) {
    Double_t x = lo + (hi - lo) * i / (n_points - 1);
    g->SetPoint(i, x, Escapes(x, p.data(), series));
  }
  return g;
}

// A fit curve as the production fit figures draw theirs (FitFigure.cpp).
void StyleCurve(TGraph *g, Color_t color, Style_t style) {
  PlottingUtils::ConfigureGraph(g, color);
  g->SetLineStyle(style);
  g->SetLineWidth(2 * PlottingUtils::GetLineWidth());
}

// The fitted continuum alone (series = -2), or with one escape series (0-3)
// or all four (-1) on it.
TGraph *CurveOnContinuum(const std::vector<Double_t> &p, Int_t series,
                         Double_t lo, Double_t hi) {
  const Int_t n_points = 600;
  TGraph *g = new TGraph(n_points);
  for (Int_t i = 0; i < n_points; i++) {
    Double_t x = lo + (hi - lo) * i / (n_points - 1);
    Double_t lines = (series == -2) ? 0.0 : Escapes(x, p.data(), series);
    g->SetPoint(i, x, Continuum(x, p.data()) + lines);
  }
  return g;
}

// The window's counts as measured over [show_lo, show_hi], the fitted line
// drawn on its own and each escape series drawn on it, and the fit's range
// [fit_lo, fit_hi] marked; the chi2 is the fit range's.
void DrawEscapeWindow(TH1D *h, const EscapeFit &fit, Double_t fit_lo,
                      Double_t fit_hi, Double_t show_lo, Double_t show_hi,
                      const TString &name) {
  const std::vector<Double_t> &p = fit.parameters;
  const Double_t lo = show_lo, hi = show_hi;
  Double_t bin_ev = 1000.0 * h->GetBinWidth(1);
  TGraphErrors *points = new TGraphErrors();
  TGraph *pulls = new TGraph();
  for (Int_t b = 1; b <= h->GetNbinsX(); b++) {
    Double_t x = h->GetBinCenter(b);
    if (x < lo || x > hi)
      continue;
    Double_t counts = h->GetBinContent(b);
    Double_t error = TMath::Sqrt(TMath::Max(counts, 1.0));
    Double_t expected = Continuum(x, p.data()) + Escapes(x, p.data(), -1);
    Int_t i = points->GetN();
    points->SetPoint(i, x, counts);
    points->SetPointError(i, 0.5 * h->GetBinWidth(1), error);
    pulls->SetPoint(pulls->GetN(), x, (counts - expected) / error);
  }

  TGraph *total = CurveOnContinuum(p, -1, lo, hi);
  TGraph *continuum = CurveOnContinuum(p, -2, lo, hi);
  TGraph *cd_kbeta = CurveOnContinuum(p, 1, lo, hi);
  TGraph *cd_kalpha = CurveOnContinuum(p, 0, lo, hi);
  TGraph *te_kalpha = CurveOnContinuum(p, 2, lo, hi);

  Double_t y_min = points->GetY()[0], y_max = points->GetY()[0];
  for (Int_t i = 0; i < points->GetN(); i++) {
    y_min = TMath::Min(y_min, points->GetY()[i] - points->GetEY()[i]);
    y_max = TMath::Max(y_max, points->GetY()[i] + points->GetEY()[i]);
  }

  std::cout << "FIGURE " << name << ": Pearson chi2 " << std::fixed
            << std::setprecision(1) << fit.chi2 << " / " << fit.ndf << " = "
            << std::setprecision(3) << fit.chi2 / fit.ndf << std::endl;
  std::vector<TString> labels;
  labels.push_back("Active background run");
  labels.push_back(Form("Fit, #chi^{2}/ndf = %.3f", fit.chi2 / fit.ndf));
  labels.push_back(p[kCurvature] != 0 ? "Quadratic continuum"
                                      : "Linear continuum");
  labels.push_back("Cd K#beta escapes");
  labels.push_back("Te K#alpha escapes");
  labels.push_back("Cd K#alpha escapes");
  const Bool_t mark_range = fit_lo > show_lo || fit_hi < show_hi;
  if (mark_range)
    labels.push_back("Fit range");

  const Int_t canvas_w = 1400, plot_h = 800, panel_h = 300;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  canvas->SetCanvasSize(canvas_w, plot_h + panel_h);
  TPad *upper = nullptr, *lower = nullptr;
  PlottingUtils::SplitPadForPanel(canvas, panel_h, upper, lower);
  upper->cd();
  TH1D *frame = new TH1D("escape_frame", "", 100, lo, hi);
  frame->SetDirectory(nullptr);
  frame->SetStats(kFALSE);
  PlottingUtils::ConfigureHistogram(
      frame, kBlack, Form(";Energy [keV];Counts / %.0f eV", bin_ev));
  // The legend's six rows above the spectrum.
  frame->SetMinimum(y_min - 0.1 * (y_max - y_min));
  frame->SetMaximum(y_max + 1.4 * (y_max - y_min));
  // Counts in thousands, as on the production fit figures.
  frame->GetYaxis()->SetMaxDigits(3);
  frame->GetXaxis()->SetLabelSize(0);
  frame->GetXaxis()->SetTitleSize(0);
  frame->Draw("AXIS");
  PlottingUtils::ConfigureGraph(points, kBlack, "");
  points->SetMarkerStyle(20);
  points->SetMarkerSize(0.9);
  StyleCurve(continuum, kGray + 2, 2);
  StyleCurve(cd_kbeta, kAzure + 2, 1);
  StyleCurve(te_kalpha, kGreen + 2, 1);
  StyleCurve(cd_kalpha, kMagenta + 1, 1);
  StyleCurve(total, kRed + 1, 1);
  // The fit range's edges, from the frame's floor to its ceiling.
  TLine *range_lines[2];
  const Double_t range_edges[2] = {fit_lo, fit_hi};
  for (Int_t k = 0; k < 2 && mark_range; k++) {
    range_lines[k] = new TLine(range_edges[k], frame->GetMinimum(),
                               range_edges[k], frame->GetMaximum());
    range_lines[k]->SetLineColor(kGray + 1);
    range_lines[k]->SetLineStyle(2);
    range_lines[k]->SetLineWidth(PlottingUtils::GetLineWidth());
    range_lines[k]->Draw();
  }
  continuum->Draw("L SAME");
  cd_kalpha->Draw("L SAME");
  te_kalpha->Draw("L SAME");
  cd_kbeta->Draw("L SAME");
  total->Draw("L SAME");
  points->Draw("P SAME");

  TLegend *leg = FigureStyle::AddFrameLegend(upper, labels, kTRUE, kTRUE, 70.0);
  leg->AddEntry(points, labels[0], "lep");
  leg->AddEntry(total, labels[1], "l");
  leg->AddEntry(continuum, labels[2], "l");
  leg->AddEntry(cd_kbeta, labels[3], "l");
  leg->AddEntry(te_kalpha, labels[4], "l");
  leg->AddEntry(cd_kalpha, labels[5], "l");
  if (mark_range)
    leg->AddEntry(range_lines[0], labels[6], "l");

  lower->cd();
  TH1D *pull_frame = FigureStyle::DrawPullPanel(pulls, lo, hi, "Energy [keV]");
  pulls->SetMarkerSize(1.1);
  for (Int_t k = 0; k < 2 && mark_range; k++) {
    TLine *panel_line = new TLine(range_edges[k], pull_frame->GetMinimum(),
                                  range_edges[k], pull_frame->GetMaximum());
    panel_line->SetLineColor(kGray + 1);
    panel_line->SetLineStyle(2);
    panel_line->SetLineWidth(PlottingUtils::GetLineWidth());
    panel_line->Draw();
  }
  PlottingUtils::ScaleFigure(canvas, canvas_w, plot_h);
  // Each title beside its own labels.
  FigureStyle::FitTitleToLabels(lower, pull_frame,
                                FigureStyle::PullPanelLabels());
  std::vector<TString> y_labels;
  y_labels.push_back("000");
  FigureStyle::FitTitleToLabels(upper, frame, y_labels);
  PlottingUtils::SaveFigure(canvas, name, "", PlotSaveOptions::kLINEAR);
}

// ------------------------------------- the escape model on the simulation

// The Geant4 run of captures in the crystal whose escape ratios the fits
// hold (geant4/Escape96Plots.cpp counts them), its deposits smeared event by
// event with the escape lines' measured width and fitted with production's
// escape model: the lines at the capture line's energy (95.902 keV, as
// simulated) minus the SRD 128 X-ray energies with Geant4's shares, Cd
// K-alpha held to Cd K-beta and the Te series to Cd K-alpha by Geant4's
// ratios, one free yield on a linear continuum. The smearing is Gaussian, so
// the lines are too (no tail). As a check, the two Cd series are fitted apart.
const char *const GEANT4_IN_CRYSTAL_DIR = "/root_files/geant4/czt96_surface";
const Double_t GEANT4_FIT_LO_KEV = 60.0, GEANT4_FIT_HI_KEV = 80.0;
const Double_t GEANT4_BIN_KEV = 0.25;
const UInt_t GEANT4_SMEAR_SEED = 20261126;
// The spectrum's top at this share of the log frame (the legend is beside it).
const Double_t GEANT4_DATA_SHARE = 0.93;
const Double_t GE_LINE_KEV = ReferenceLines::GE73_ENSDF;

struct Geant4Fit {
  Bool_t valid = kFALSE;
  Double_t chi2 = 0;
  Int_t ndf = 0;
  Double_t cd_ka_over_kb_apart = 0, cd_ka_over_kb_apart_err = 0;
  std::vector<Double_t> parameters;
};

// The run's deposits in every crystal, each moved by a Gaussian of width
// sigma (keV), in [lo, hi].
TH1D *SmearedGeant4Run(const TString &dir, Double_t sigma, Double_t lo,
                       Double_t hi, Double_t bin_kev) {
  const Int_t n_bins = (Int_t)((hi - lo) / bin_kev + 0.5);
  TH1D *h = new TH1D("geant4_in_crystal_smeared", "", n_bins, lo, hi);
  h->SetDirectory(nullptr);
  TRandom3 rng(GEANT4_SMEAR_SEED);
  for (Int_t crystal = 0; crystal < 4; crystal++) {
    TChain chain(Form("CZT_%d", crystal));
    // The sim merges its per-thread files into output0.root; older runs
    // kept one file per thread.
    if (gSystem->AccessPathName(dir + "/output0.root"))
      chain.Add(dir + "/output0_t*.root");
    else
      chain.Add(dir + "/output0.root");
    if (chain.GetEntries() == 0)
      continue;
    Double_t edep = 0;
    chain.SetBranchStatus("*", 0);
    chain.SetBranchStatus("fEDep", 1);
    chain.SetBranchAddress("fEDep", &edep);
    const Long64_t n_entries = chain.GetEntries();
    for (Long64_t i = 0; i < n_entries; i++) {
      chain.GetEntry(i);
      if (edep < lo - 6.0 * sigma || edep > hi + 6.0 * sigma)
        continue;
      h->Fill(edep + rng.Gaus(0.0, sigma));
    }
  }
  return h;
}

// Production's escape model on the smeared run: Cd tied (cd_apart false) or
// the two Cd series free apart. Binned Poisson likelihood.
TF1 *FitGeant4Escapes(TH1D *h, Double_t sigma, Bool_t cd_apart) {
  TF1 *model = new TF1(cd_apart ? "geant4_escapes_apart" : "geant4_escapes",
                       EscapeWindowModel, GEANT4_FIT_LO_KEV, GEANT4_FIT_HI_KEV,
                       kNParameters);
  std::vector<Double_t> p(kNParameters, 0.0);
  p[kContinuum] = BinAt(h, CONTINUUM_PIVOT_KEV - 3.0);
  p[kSigma] = sigma;
  p[kTauOverSigma] = 1.0; // no tail: kTailHeightRatio stays zero
  p[kBinWidth] = h->GetBinWidth(1);
  p[kCaptureMu] = ReferenceLines::CD113_CAPTURE;
  p[kCdKbetaYield] = 0.2 * h->Integral(h->FindBin(68.5), h->FindBin(71.0));
  p[kCdKalphaYield] = CD_KA_OVER_KB * p[kCdKbetaYield];
  p[kCdKalphaOverCdKbeta] = cd_apart ? 0.0 : CD_KA_OVER_KB;
  p[kTeKalphaOverCdKalpha] = GEANT4_INSIDE_TE_KA_OVER_CD_KA;
  p[kTeKbetaOverTeKalpha] = GEANT4_INSIDE_TE_KB_OVER_TE_KA;
  p[kPbKalpha2Mu] = ReferenceLines::PB_KA2;
  p[kPbKalpha1Mu] = ReferenceLines::PB_KA1;
  model->SetParameters(p.data());
  for (Int_t k = 0; k < kNParameters; k++)
    model->FixParameter(k, p[k]);
  model->ReleaseParameter(kContinuum);
  model->ReleaseParameter(kSlope);
  model->ReleaseParameter(kCdKbetaYield);
  if (cd_apart)
    model->ReleaseParameter(kCdKalphaYield);
  h->Fit(model, "QLRN0");
  return model;
}

void DrawGeant4Fit(TH1D *h, const Geant4Fit &fit, Double_t sigma,
                   const TString &name) {
  const std::vector<Double_t> &p = fit.parameters;
  const Double_t lo = GEANT4_FIT_LO_KEV, hi = GEANT4_FIT_HI_KEV;
  TGraphErrors *points = new TGraphErrors();
  TGraph *pulls = new TGraph();
  Double_t data_min = 0, data_max = 0;
  for (Int_t b = 1; b <= h->GetNbinsX(); b++) {
    const Double_t x = h->GetBinCenter(b);
    const Double_t counts = h->GetBinContent(b);
    const Double_t error = TMath::Sqrt(TMath::Max(counts, 1.0));
    const Double_t expected = Continuum(x, p.data()) + Escapes(x, p.data(), -1);
    const Int_t i = points->GetN();
    points->SetPoint(i, x, counts);
    points->SetPointError(i, 0.5 * h->GetBinWidth(1), error);
    pulls->SetPoint(pulls->GetN(), x, (counts - expected) / error);
    data_min = (i == 0) ? counts : TMath::Min(data_min, counts);
    data_max = TMath::Max(data_max, counts);
  }

  const Int_t n_curve = 800;
  TGraph *total = new TGraph(n_curve);
  TGraph *continuum = new TGraph(n_curve);
  for (Int_t i = 0; i < n_curve; i++) {
    const Double_t x = lo + (hi - lo) * i / (n_curve - 1);
    total->SetPoint(i, x, Continuum(x, p.data()) + Escapes(x, p.data(), -1));
    continuum->SetPoint(i, x, Continuum(x, p.data()));
  }
  const Int_t n_series = 4;
  const char *series_labels[n_series] = {
      "Cd K#alpha escapes", "Cd K#beta escapes", "Te K#alpha escapes",
      "Te K#beta escapes"};
  const Int_t series_colors[n_series] = {kMagenta + 1, kAzure + 2, kGreen + 2,
                                         kOrange + 7};
  TGraph *series[n_series];
  for (Int_t s = 0; s < n_series; s++)
    series[s] = CurveOf(p, s, lo, hi);

  std::cout << "FIGURE " << name << ": Pearson chi2 " << std::fixed
            << std::setprecision(1) << fit.chi2 << " / " << fit.ndf << " = "
            << std::setprecision(3) << fit.chi2 / fit.ndf << std::endl;
  std::vector<TString> labels;
  labels.push_back(
      Form("Geant4, captures in the crystal, #sigma = %.0f eV", 1000 * sigma));
  labels.push_back(Form("Fit, #chi^{2}/ndf = %.3f", fit.chi2 / fit.ndf));
  labels.push_back("Continuum");
  for (Int_t s = 0; s < n_series; s++)
    labels.push_back(series_labels[s]);
  labels.push_back("^{73}Ge 68.752 keV #gamma ray");

  // Eight entries: the legend beside the plot and its pull panel.
  const Int_t plot_h = 800, panel_h = 300;
  TPad *plot = nullptr, *legend_pad = nullptr;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvasWithSideLegend(
      plot, legend_pad, (Int_t)PlottingUtils::LegendWidthPx(labels),
      plot_h + panel_h);
  TPad *upper = nullptr, *lower = nullptr;
  PlottingUtils::SplitPadForPanel(plot, panel_h, upper, lower);
  upper->cd();
  TH1D *frame = new TH1D("geant4_escape_frame", "", 100, lo, hi);
  frame->SetDirectory(nullptr);
  frame->SetStats(kFALSE);
  PlottingUtils::ConfigureHistogram(
      frame, kBlack,
      Form(";Deposited Energy [keV];Counts / %.0f eV",
           1000.0 * h->GetBinWidth(1)));
  frame->GetXaxis()->SetLabelSize(0);
  frame->GetXaxis()->SetTitleSize(0);
  frame->Draw("AXIS");
  // Log only: labels at 1 and 5 x 10^n chosen from the data.
  const std::vector<TString> y_labels = FigureStyle::ConfigureLogYAxis(
      frame, upper, 0.5 * data_min, data_max, GEANT4_DATA_SHARE);
  PlottingUtils::ConfigureGraph(points, kBlack, "");
  points->SetMarkerStyle(20);
  points->SetMarkerSize(0.9);
  StyleCurve(continuum, kGray + 2, 2);
  for (Int_t s = 0; s < n_series; s++)
    StyleCurve(series[s], series_colors[s], 1);
  StyleCurve(total, kRed + 1, 1);
  TLine *ge = new TLine(GE_LINE_KEV, frame->GetMinimum(), GE_LINE_KEV,
                        frame->GetMaximum());
  ge->SetLineColor(kViolet);
  ge->SetLineStyle(2);
  ge->SetLineWidth(PlottingUtils::GetLineWidth());
  ge->Draw();
  continuum->Draw("L SAME");
  for (Int_t s = 0; s < n_series; s++)
    series[s]->Draw("L SAME");
  total->Draw("L SAME");
  points->Draw("P SAME");

  TLegend *leg =
      PlottingUtils::AddSideLegend(plot, legend_pad, (Int_t)labels.size());
  leg->AddEntry(points, labels[0], "lep");
  leg->AddEntry(total, labels[1], "l");
  leg->AddEntry(continuum, labels[2], "l");
  for (Int_t s = 0; s < n_series; s++)
    leg->AddEntry(series[s], labels[3 + s], "l");
  leg->AddEntry(ge, labels[3 + n_series], "l");

  lower->cd();
  TH1D *pull_frame =
      FigureStyle::DrawPullPanel(pulls, lo, hi, "Deposited Energy [keV]");
  pulls->SetMarkerSize(1.1);
  PlottingUtils::ScaleFigure(plot);
  // Each title beside its own labels.
  FigureStyle::FitTitleToLabels(lower, pull_frame,
                                FigureStyle::PullPanelLabels());
  FigureStyle::FitTitleToLabels(upper, frame, y_labels);
  PlottingUtils::SaveFigure(canvas, name, "", PlotSaveOptions::kLOG);
}

Geant4Fit FitGeant4InCrystal(const TString &project_root, Double_t sigma) {
  Geant4Fit out;
  TH1D *h =
      SmearedGeant4Run(project_root + GEANT4_IN_CRYSTAL_DIR, sigma,
                       GEANT4_FIT_LO_KEV, GEANT4_FIT_HI_KEV, GEANT4_BIN_KEV);
  if (h->GetEntries() == 0) {
    std::cout << "ERROR: no Geant4 output in " << project_root
              << GEANT4_IN_CRYSTAL_DIR << std::endl;
    delete h;
    return out;
  }
  TF1 *tied = FitGeant4Escapes(h, sigma, kFALSE);
  Double_t baker_cousins = 0;
  WindowChi2(h, *tied, GEANT4_FIT_LO_KEV, GEANT4_FIT_HI_KEV, 3, out.chi2,
             out.ndf, baker_cousins);
  out.parameters.assign(tied->GetParameters(),
                        tied->GetParameters() + kNParameters);
  TF1 *apart = FitGeant4Escapes(h, sigma, kTRUE);
  const Double_t ka = apart->GetParameter(kCdKalphaYield);
  const Double_t kb = apart->GetParameter(kCdKbetaYield);
  out.cd_ka_over_kb_apart = ka / kb;
  out.cd_ka_over_kb_apart_err =
      out.cd_ka_over_kb_apart *
      TMath::Sqrt(TMath::Power(apart->GetParError(kCdKalphaYield) / ka, 2) +
                  TMath::Power(apart->GetParError(kCdKbetaYield) / kb, 2));
  std::cout << std::fixed << "Geant4 in-crystal escapes, smeared with sigma "
            << std::setprecision(4) << sigma
            << " keV: " << (Long64_t)h->GetEntries() << " deposits in "
            << std::setprecision(1) << GEANT4_FIT_LO_KEV << "-"
            << GEANT4_FIT_HI_KEV << " keV; production's model chi2 " << out.chi2
            << " / " << out.ndf << "; Cd fitted apart: K-alpha / "
            << "K-beta " << std::setprecision(3) << out.cd_ka_over_kb_apart
            << " +/- " << out.cd_ka_over_kb_apart_err << " (held at "
            << CD_KA_OVER_KB << ")" << std::endl;
  out.valid = kTRUE;
  DrawGeant4Fit(h, out, sigma, "czt_escapes_geant4");
  delete tied;
  delete apart;
  delete h;
  return out;
}

// ------------------------------------------------ unbinned in-crystal fit

// The calibrated energies of a run's events inside [lo, hi].
std::vector<Double_t> ReadWindowEvents(const TString &path, Double_t lo,
                                       Double_t hi) {
  std::vector<Double_t> events;
  TFile file(path, "READ");
  TTree *tree = file.IsZombie()
                    ? nullptr
                    : dynamic_cast<TTree *>(file.Get("calibrated_tree"));
  if (!tree) {
    std::cerr << "ERROR: no calibrated_tree in " << path << std::endl;
    return events;
  }
  Float_t energy = 0;
  tree->SetBranchAddress("depositedEnergykeV", &energy);
  Long64_t n_entries = tree->GetEntries();
  for (Long64_t j = 0; j < n_entries; j++) {
    tree->GetEntry(j);
    if (energy >= lo && energy <= hi)
      events.push_back(energy);
  }
  tree->ResetBranchAddresses();
  return events;
}

// The escape lines, in ESCAPE_XRAY_KEV order, whose yields the AU fits free:
// Cd K-beta1' for the measurement and, with the Cd series fitted apart, Cd
// K-alpha1 as well. Every other line is linked to one of them.
const Int_t CD_KBETA1_LINE = 2;
const Int_t CD_KALPHA1_LINE = 0;

// A Gaussian's share of [lo, hi].
Double_t WindowShare(Double_t mu, Double_t sigma, Double_t lo, Double_t hi) {
  return 0.5 * (TMath::Erf((hi - mu) / (TMath::Sqrt2() * sigma)) -
                TMath::Erf((lo - mu) / (TMath::Sqrt2() * sigma)));
}

// A series' Gaussian yield per Cd K-alpha one, by Geant4's ratios: Cd K-alpha
// itself and the two Te series.
Double_t SeriesPerCdKalpha(Int_t series) {
  if (series == 0)
    return 1.0;
  if (series == 2)
    return GEANT4_INSIDE_TE_KA_OVER_CD_KA;
  return GEANT4_INSIDE_TE_KA_OVER_CD_KA * GEANT4_INSIDE_TE_KB_OVER_TE_KA;
}

// The range an escape fit runs over, in keV.
struct EscapeWindow {
  Double_t lo = INSIDE_WINDOW_LO_KEV, hi = INSIDE_WINDOW_HI_KEV;
};

// The escape lines' shape: Gaussian width in keV, the low tail's full-range
// yield ratio (RooFitUtils' LowExpTailAmplitude) and its tau/sigma. The tail
// is held; the width is held when sigma_held, and otherwise starts there.
struct EscapeShape {
  Double_t sigma = 0, tail_yield_ratio = 0, tau_over_sigma = 0;
  Bool_t sigma_held = kTRUE;
};

// The editor state AU saves for an escape fit under the plots base directory
// escape_dir.
TString EscapeStatePath(const TString &escape_dir, const TString &input_name,
                        const TString &label) {
  return escape_dir + "/fits/" + label + "_" + input_name + ".simroofits";
}

// The fit range on a saved state's RANGE line; false without a state.
Bool_t ReadStateRange(const TString &path, EscapeWindow &window) {
  std::ifstream in(path.Data());
  std::string token;
  if (!in || !(in >> token) || token != "RANGE")
    return kFALSE;
  Double_t lo = 0, hi = 0;
  if (!(in >> lo >> hi) || !(lo < hi))
    return kFALSE;
  window.lo = lo;
  window.hi = hi;
  return kTRUE;
}

struct AuEscapeFit {
  Bool_t valid = kFALSE;
  Bool_t quadratic = kFALSE;
  // The range and line shape the fit ended with: the caller's, or those of a
  // saved state the editor wrote.
  EscapeWindow window;
  EscapeShape shape;
  Int_t n_free = 0;
  // Whole-line Gaussian yields of the Cd K-alpha and K-beta series.
  Double_t cd_kalpha = 0, cd_kalpha_err = 0;
  Double_t cd_kbeta = 0, cd_kbeta_err = 0;
  FitResult result;
};

// The escape window's events as an AU simultaneous fit, unbinned, on a linear
// or quadratic continuum. The Cd K-beta1' escape is the one peak, its
// centroid held; the other escapes are linked to its yield by CD_KA_OVER_KB,
// Geant4's Te ratios and Geant4's shares within each series
// (RooFitUtils::AddLinkedLines). With cd_apart the Cd K-alpha1 escape is a
// second free peak carrying the Cd K-alpha2 and Te escapes, and Cd K-beta1'
// carries only Cd K-beta2'. Every peak's tail is held at the shape's, and its
// width too when the shape holds it; a free width is one parameter shared by
// both peaks. With interactive, AU's editor opens after the automated fit, or
// the saved state at state_path seeds it with its values, and the range is
// read back from the state the fit ends with. A seed, when given, is the
// starting point in place of AU's estimates from the displayed histogram.
AuEscapeFit FitEscapesAu(const std::vector<Double_t> &events,
                         const CaptureLine &line, const EscapeWindow &window,
                         const EscapeShape &held, Bool_t quadratic,
                         Bool_t cd_apart, Bool_t with_ge,
                         Double_t display_bin_kev, Bool_t interactive,
                         const TString &state_path, const TString &input_name,
                         const TString &label, const FitResult *seed) {
  AuEscapeFit out;
  const TString channel = "escapes";
  std::vector<Double_t> line_mu(N_ESCAPE_LINES);
  for (Int_t i = 0; i < N_ESCAPE_LINES; i++)
    line_mu[i] = line.mu - ESCAPE_XRAY_KEV[i];

  // Peak 1 is Cd K-beta1'; peak 2 is Cd K-alpha1 fitted apart, or a free Ge
  // line in a run with Ge on the detector, with the escapes' width and tail.
  std::vector<Double_t> peak_mus(1, line_mu[CD_KBETA1_LINE]);
  std::vector<Bool_t> centroids_held(1, kTRUE);
  if (cd_apart) {
    peak_mus.push_back(line_mu[CD_KALPHA1_LINE]);
    centroids_held.push_back(kTRUE);
  } else if (with_ge) {
    peak_mus.push_back(ReferenceLines::GE73_ENSDF);
    centroids_held.push_back(kFALSE);
  }
  const Int_t n_peaks = (Int_t)peak_mus.size();

  RooFitUtils sim;
  sim.SetTailRatioMax(TAIL_RATIO_MAX);
  sim.SetFitStrategy(2);
  if (interactive) {
    sim.SetInteractive();
    sim.SetRefitAfterLoad();
  }
  const Bool_t flat_continuum = kFALSE;

  sim.AddChannel(channel, events, window.lo, window.hi, display_bin_kev,
                 n_peaks, peak_mus, flat_continuum, kFALSE, kTRUE, kFALSE,
                 kFALSE, centroids_held, kFALSE, kFALSE, kFALSE,
                 std::vector<Bool_t>(), std::vector<Bool_t>(), quadratic);
  if (seed)
    sim.SeedChannel(channel, *seed);
  for (Int_t k = 1; k <= n_peaks; k++) {
    sim.HoldParameter(channel + Form(":LowExpTailAmplitude%d", k),
                      held.tail_yield_ratio);
    sim.HoldParameter(channel + Form(":LowExpTailRatio%d", k),
                      held.tau_over_sigma);
    if (held.sigma_held)
      sim.HoldParameter(channel + Form(":Sigma%d", k), held.sigma);
  }
  if (!held.sigma_held && n_peaks > 1)
    sim.LinkParameter(channel + ":Sigma2", channel + ":Sigma1");

  // Each linked line's whole-line Gaussian yield over its peak's.
  std::vector<Double_t> kbeta_mus, kbeta_ratios, kalpha_mus, kalpha_ratios;
  for (Int_t i = 0; i < N_ESCAPE_LINES; i++) {
    if (i == CD_KBETA1_LINE || (cd_apart && i == CD_KALPHA1_LINE))
      continue;
    const Int_t series = ESCAPE_SERIES[i];
    const Double_t share = GEANT4_INSIDE_SERIES_SHARE[i];
    if (cd_apart && series != 1) {
      kalpha_mus.push_back(line_mu[i]);
      kalpha_ratios.push_back(SeriesPerCdKalpha(series) * share /
                              GEANT4_INSIDE_SERIES_SHARE[CD_KALPHA1_LINE]);
    } else {
      const Double_t per_cd_kbeta =
          series == 1 ? 1.0 : CD_KA_OVER_KB * SeriesPerCdKalpha(series);
      kbeta_mus.push_back(line_mu[i]);
      kbeta_ratios.push_back(per_cd_kbeta * share /
                             GEANT4_INSIDE_SERIES_SHARE[CD_KBETA1_LINE]);
    }
  }
  sim.AddLinkedLines(channel, 0, kbeta_mus, kbeta_ratios);
  if (cd_apart)
    sim.AddLinkedLines(channel, 1, kalpha_mus, kalpha_ratios);

  std::vector<FitResult> results = sim.FitSimultaneous(input_name, label);
  if (results.empty() || results[0].fit_status != 0 ||
      results[0].cov_qual != 3 || (Int_t)results[0].peaks.size() != n_peaks) {
    std::cerr << "ERROR: the AU escape fit " << label
              << " did not converge cleanly" << std::endl;
    return out;
  }
  out.result = results[0];
  out.quadratic = quadratic;
  out.window = window;
  if (interactive)
    ReadStateRange(state_path, out.window);
  const PeakFitResult &kbeta1 = out.result.peaks[0];
  out.shape.sigma = kbeta1.sigma;
  out.shape.tail_yield_ratio =
      kbeta1.gaus_amplitude > 0
          ? kbeta1.low_exp_tail_amplitude / kbeta1.gaus_amplitude
          : 0.0;
  out.shape.tau_over_sigma = kbeta1.low_exp_tail_ratio;
  out.shape.sigma_held = held.sigma_held;
  for (size_t i = 0; i < out.result.parameter_diagnostics.size(); i++)
    if (!out.result.parameter_diagnostics[i].is_constant)
      out.n_free++;

  // A peak's GausAmplitude counts its Gaussian inside the range; its series
  // total is that over the line's range share and its share of the series.
  const Double_t kbeta1_part =
      WindowShare(line_mu[CD_KBETA1_LINE], out.shape.sigma, out.window.lo,
                  out.window.hi) *
      GEANT4_INSIDE_SERIES_SHARE[CD_KBETA1_LINE];
  out.cd_kbeta = kbeta1.gaus_amplitude / kbeta1_part;
  out.cd_kbeta_err = kbeta1.gaus_amplitude_error / kbeta1_part;
  if (cd_apart) {
    const PeakFitResult &kalpha1 = out.result.peaks[1];
    const Double_t kalpha1_part =
        WindowShare(line_mu[CD_KALPHA1_LINE], kalpha1.sigma, out.window.lo,
                    out.window.hi) *
        GEANT4_INSIDE_SERIES_SHARE[CD_KALPHA1_LINE];
    out.cd_kalpha = kalpha1.gaus_amplitude / kalpha1_part;
    out.cd_kalpha_err = kalpha1.gaus_amplitude_error / kalpha1_part;
  } else {
    out.cd_kalpha = CD_KA_OVER_KB * out.cd_kbeta;
    out.cd_kalpha_err = CD_KA_OVER_KB * out.cd_kbeta_err;
  }
  out.valid = kTRUE;
  return out;
}

// The AU fit as the binned model's parameters, for the figure and the Pb
// check, on the display binning, over the fit's own range and with its
// fitted shape. AU's linear continuum is its yield N times (1 + s x) over the
// range's integral of 1 + s x, per keV.
EscapeFit AsBinnedFit(const AuEscapeFit &fit, TH1D *display,
                      const CaptureLine &line) {
  EscapeFit out;
  const Double_t bin = display->GetBinWidth(1);
  const Double_t lo = fit.window.lo, hi = fit.window.hi;
  const Double_t continuum_yield = fit.result.bkg_constant;
  const Double_t slope = fit.result.lin_bkg_slope;
  std::vector<Double_t> p(kNParameters, 0.0);
  if (fit.quadratic) {
    // AU's quadratic is 1 + a T1(u) + b T2(u), u = k (x - m) the range mapped
    // onto [-1, 1], with integral (hi - lo)(1 - b/3) over the range; here it
    // is expanded about the pivot, d = x - pivot and e = pivot - m.
    const Double_t curvature = fit.result.quad_bkg_curvature;
    const Double_t k = 2.0 / (hi - lo), m = 0.5 * (lo + hi);
    const Double_t e = CONTINUUM_PIVOT_KEV - m;
    const Double_t scale =
        continuum_yield * bin / ((hi - lo) * (1.0 - curvature / 3.0));
    p[kContinuum] = scale * (1.0 - curvature + slope * k * e +
                             2.0 * curvature * k * k * e * e);
    p[kSlope] = scale * (slope * k + 4.0 * curvature * k * k * e);
    p[kCurvature] = scale * 2.0 * curvature * k * k;
  } else {
    const Double_t integral = (hi - lo) + 0.5 * slope * (hi * hi - lo * lo);
    p[kContinuum] =
        continuum_yield * bin * (1.0 + slope * CONTINUUM_PIVOT_KEV) / integral;
    p[kSlope] = continuum_yield * bin * slope / integral;
  }
  p[kSigma] = fit.shape.sigma;
  p[kTailHeightRatio] = TailHeightRatio(fit.result.peaks[0]);
  p[kTauOverSigma] = fit.shape.tau_over_sigma;
  p[kBinWidth] = bin;
  p[kCaptureMu] = line.mu;
  p[kCdKbetaYield] = fit.cd_kbeta;
  p[kCdKalphaOverCdKbeta] = CD_KA_OVER_KB;
  p[kTeKalphaOverCdKalpha] = GEANT4_INSIDE_TE_KA_OVER_CD_KA;
  p[kTeKbetaOverTeKalpha] = GEANT4_INSIDE_TE_KB_OVER_TE_KA;
  p[kPbKalpha2Mu] = ReferenceLines::PB_KA2;
  p[kPbKalpha1Mu] = ReferenceLines::PB_KA1;
  TF1 model("au_fit_on_display", EscapeWindowModel, lo, hi, kNParameters);
  model.SetParameters(p.data());
  WindowChi2(display, model, lo, hi, fit.n_free, out.chi2, out.ndf,
             out.baker_cousins);
  out.series_yield[0] = SeriesYield(p.data(), 0);
  out.series_yield[1] = SeriesYield(p.data(), 1);
  out.sigma = fit.shape.sigma;
  out.parameters = p;
  out.valid = kTRUE;
  return out;
}

// AU's editor for the escape measurement, as for production's fits; set
// ESCAPE_EDITOR=off for a batch run that must not open it when there is no
// saved state.
Bool_t EscapeEditorAllowed() {
  const char *env = getenv("ESCAPE_EDITOR");
  return !(env && TString(env) == "off");
}

// A run's selected events (filtered/, the 558 keV pixel gains applied) on a
// calibration, with no day pixel map, kept within [lo, hi].
std::vector<Double_t> CalibratedFilteredEvents(const TString &project_root,
                                               const TString &run, TF1 *cal,
                                               Double_t lo, Double_t hi) {
  std::vector<Double_t> events;
  const TString path = project_root + "/root_files/filtered/" + run + ".root";
  TFile file(path, "READ");
  if (file.IsZombie()) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    return events;
  }
  for (Int_t c = 0; c < Constants::N_CRYSTALS; c++) {
    TTree *tree =
        dynamic_cast<TTree *>(file.Get(Form("crystal%d_filtered_tree", c)));
    if (!tree)
      continue;
    Float_t energy = 0;
    tree->SetBranchAddress("energykeV", &energy);
    const Long64_t n_entries = tree->GetEntries();
    for (Long64_t j = 0; j < n_entries; j++) {
      tree->GetEntry(j);
      const Double_t calibrated = cal->Eval(energy);
      if (calibrated >= lo && calibrated <= hi)
        events.push_back(calibrated);
    }
    tree->ResetBranchAddresses();
  }
  return events;
}

// Not a measurement, a look: the in-crystal escape fraction on another run,
// fitted as the 01/15 measurement is (the run's own 95.902 keV line's width,
// held as MEASUREMENT_HOLDS_SIGMA says, and the calibration tail held), with
// a free Ge line when Ge sat on the detector, in AU's editor like the
// measurement: its accepted state is saved per run in escape_dir's fits/ and
// seeds later runs, its range replacing the window given here. The run is
// put on the 01/15 calibration, so its 95.902 keV line's position shows how
// well that carries over. Printed, not written to the result file.
void ExploreRun(const TString &project_root, const TString &escape_dir,
                const TString &run, TF1 *cal_0115, Double_t bin,
                const RateSubShape &shape, Bool_t with_ge,
                const EscapeWindow &default_window) {
  const TString label = "explore_escapes";
  const TString state_path = EscapeStatePath(escape_dir, run, label);
  const Bool_t editor = EscapeEditorAllowed();
  EscapeWindow window = default_window;
  if (editor)
    ReadStateRange(state_path, window);
  const Double_t span_lo = DIRECT_DISPLAY_LOW_FACTOR * window.lo;
  const Double_t span_hi = DIRECT_DISPLAY_HIGH_FACTOR * window.hi;
  const Double_t hist_lo = CAPTURE_HISTS_LO_KEV;
  const Double_t hist_hi = CAPTURE_FIT_HI + 2.0;
  std::vector<Double_t> all = CalibratedFilteredEvents(
      project_root, run, cal_0115, TMath::Min(span_lo, hist_lo),
      TMath::Max(span_hi, hist_hi));
  if (all.empty())
    return;
  std::vector<TH1D *> hists =
      EmptyPhaseHists("explore_" + run, hist_lo, hist_hi, bin);
  for (size_t i = 0; i < all.size(); i++)
    for (size_t k = 0; k < hists.size(); k++)
      hists[k]->Fill(all[i]);
  CaptureLine line =
      AverageCaptureLine(hists, shape.ge_tail_height_ratio,
                         shape.ge_tau_over_sigma, kTRUE, "explore_" + run);
  DeleteHists(hists);
  if (!line.valid) {
    std::cout << "EXPLORE " << run << ": no 95.902 keV line" << std::endl;
    return;
  }
  std::vector<Double_t> events;
  for (size_t i = 0; i < all.size(); i++)
    if (all[i] >= span_lo && all[i] <= span_hi)
      events.push_back(all[i]);

  EscapeShape held;
  held.sigma = line.sigma;
  held.tail_yield_ratio =
      FullRangeTailRatio(shape.ge_tail_height_ratio, shape.ge_tau_over_sigma);
  held.tau_over_sigma = shape.ge_tau_over_sigma;
  held.sigma_held = MEASUREMENT_HOLDS_SIGMA;
  const TString figures_dir = PlottingUtils::GetPlotsBaseDir();
  PlottingUtils::SetPlotsBaseDir(escape_dir);
  AuEscapeFit fit =
      FitEscapesAu(events, line, window, held, MEASUREMENT_QUADRATIC, kFALSE,
                   with_ge, bin, editor, state_path, run, label, nullptr);
  PlottingUtils::SetPlotsBaseDir(figures_dir);
  std::cout << "EXPLORE " << run << ": 95.902 keV line at " << std::fixed
            << std::setprecision(4) << line.mu
            << " keV on the 01/15 calibration, Gaussian yield "
            << std::setprecision(0) << line.gaus_yield << " +/- "
            << line.gaus_yield_err << ", sigma " << std::setprecision(4)
            << line.sigma << " keV";
  if (!fit.valid) {
    std::cout << "; the escape fit did not converge" << std::endl;
    return;
  }
  const Double_t fraction = fit.cd_kbeta / line.gaus_yield;
  const Double_t stat = TMath::Sqrt(
      TMath::Power(fit.cd_kbeta_err / line.gaus_yield, 2) +
      TMath::Power(fraction * line.gaus_yield_err / line.gaus_yield, 2));
  std::cout << "; Cd K-beta escape fraction " << fraction << " +/- " << stat
            << " (" << std::setprecision(2) << fit.window.lo << "-"
            << fit.window.hi << " keV, sigma " << std::setprecision(4)
            << fit.shape.sigma << " keV "
            << (fit.shape.sigma_held ? "held" : "fitted") << ")";
  if (with_ge)
    std::cout << "; Ge line at " << fit.result.peaks[1].mu << " +/- "
              << fit.result.peaks[1].mu_error << " keV, Gaussian yield "
              << std::setprecision(0) << fit.result.peaks[1].gaus_amplitude
              << " +/- " << fit.result.peaks[1].gaus_amplitude_error;
  std::cout << std::endl;
}

// The in-crystal measurement and its uncertainty: the unbinned fit's
// statistics (with the capture line's) and the largest shift over the
// defensible alternatives (the photopeak width, a quadratic continuum).
struct InsideResult {
  Bool_t valid = kFALSE;
  Double_t cd_kbeta = 0, stat = 0, model = 0, total = 0;
  // The escape lines' width (the 01/15 capture line's) and the alternative,
  // the Am-241 and Ba-133 photopeak width near the Ge line; keV.
  Double_t capture_sigma = 0, photopeak_sigma = 0;
  // The measurement's range and its Gaussian width, held or fitted; keV.
  EscapeWindow window;
  Double_t sigma = 0;
};

InsideResult MeasureInside(const TString &project_root,
                           const TString &calibrated_dir,
                           const TString &fits_dir) {
  InsideResult out;
  const TString day = "20260115";
  TF1 *cal = ReadCalibration(calibrated_dir + "/calibration_function_low_" +
                             day + ".root");
  if (!cal)
    return out;
  const Double_t slope = cal->GetParameter(1);
  const Double_t bin = COMB_PERIOD_RAW_KEV * slope;
  delete cal;

  const TString am_state =
      fits_dir + "/Am_59.5keV_PostReactor_Am241_" + day + ".roofits";
  const TString ba_state =
      fits_dir + "/Ba_80.98keV_PostReactor_Ba133_" + day + ".roofits";
  PeakFitResult am, ba;
  if (!ReadSavedTail(am_state, 1, am) || !ReadSavedTail(ba_state, 2, ba))
    return out;
  RateSubShape shape = RateSubShapeFromLines(am, ba);
  // The photopeak width near the escapes, interpolated like the tail and put
  // on the calibrated scale.
  Double_t am_sigma_raw = 0, ba_sigma_raw = 0;
  if (!ReadSavedParameter(am_state, "Sigma1", am_sigma_raw) ||
      !ReadSavedParameter(ba_state, "Sigma1", ba_sigma_raw))
    return out;
  const Double_t w = (E_NEAR_GE - E_AM241) / (E_BA133_81 - E_AM241);
  const Double_t photopeak_sigma =
      slope * (am_sigma_raw + w * (ba_sigma_raw - am_sigma_raw));
  std::cout << std::fixed << "01/15 tail from the Am-241 and Ba-133 fits: "
            << "height ratio " << std::setprecision(4)
            << shape.ge_tail_height_ratio << ", tau/sigma "
            << shape.ge_tau_over_sigma << "; photopeak sigma "
            << photopeak_sigma << " keV" << std::endl;

  // The denominator is production's own capture-line yield, the quantity it
  // multiplies the fractions by.
  const TString run_path = calibrated_dir + "/" +
                           Constants::NOSHIELDBACKGROUND_5PERCENT_20260115 +
                           ".root";
  std::vector<TH1D *> hists =
      BuildCountHists(run_path, "background_0115", CAPTURE_HISTS_LO_KEV,
                      CAPTURE_FIT_HI + 2.0, bin);
  if ((Int_t)hists.size() != N_RATESUB_PHASES)
    return out;
  CaptureLine line =
      AverageCaptureLine(hists, shape.ge_tail_height_ratio,
                         shape.ge_tau_over_sigma, kTRUE, "background_0115");
  if (!line.valid) {
    DeleteHists(hists);
    return out;
  }
  std::cout << "01/15 95.902 keV line: " << std::setprecision(4) << line.mu
            << " keV, Gaussian yield " << std::setprecision(0)
            << line.gaus_yield << " +/- " << line.gaus_yield_err << ", sigma "
            << std::setprecision(4) << line.sigma << " keV" << std::endl;

  // The measurement's range: a saved editor state's when there is one (AU
  // asks the caller to give the channel the state's bounds), the default
  // window otherwise.
  const Int_t n_variants = 4;
  const Int_t n_alternatives = 2;
  const char *labels[n_variants] = {"escapes_measurement",
                                    "escapes_photopeak_width",
                                    "escapes_quadratic", "escapes_cd_apart"};
  const TString input_name = Constants::NOSHIELDBACKGROUND_5PERCENT_20260115;
  const TString escape_dir = project_root + "/plots/czt/chain/escapes_0115";
  const TString state_path = EscapeStatePath(escape_dir, input_name, labels[0]);
  const Bool_t editor = EscapeEditorAllowed();
  EscapeWindow start_window;
  const Bool_t state_saved = editor && ReadStateRange(state_path, start_window);

  // Every event RooFitUtils can show: its channel histogram spans 0.85 times
  // the range's low edge to 1.15 times its high edge, as for production's
  // direct fit, and the editor's range moves within that span. The fit takes
  // only the events inside the range.
  const Double_t span_lo = DIRECT_DISPLAY_LOW_FACTOR * start_window.lo;
  const Double_t span_hi = DIRECT_DISPLAY_HIGH_FACTOR * start_window.hi;
  std::vector<Double_t> events = ReadWindowEvents(run_path, span_lo, span_hi);
  std::cout << "01/15 escape window " << std::setprecision(2) << start_window.lo
            << "-" << start_window.hi << " keV ("
            << (state_saved ? "the saved editor state's" : "the default")
            << "), fitted unbinned; " << events.size() << " events in "
            << span_lo << "-" << span_hi << " keV, the span AU shows"
            << std::endl;

  // The measurement, its alternatives, and a check that is not one: the two
  // Cd series fitted apart.
  // The continuum alternative: a straight line over the narrower window for a
  // quadratic measurement, a quadratic over the same window for a linear one.
  const TString names[n_variants] = {
      Form("Measurement (Cd series tied, %s continuum):",
           MEASUREMENT_QUADRATIC ? "quadratic" : "linear"),
      "Alternative, photopeak width:",
      MEASUREMENT_QUADRATIC
          ? Form("Alternative, linear continuum over %.1f-%.1f keV:",
                 LINEAR_WINDOW_LO_KEV, LINEAR_WINDOW_HI_KEV)
          : "Alternative, quadratic continuum:",
      "Check, Cd series apart:"};
  const Bool_t quadratic[n_variants] = {
      MEASUREMENT_QUADRATIC, MEASUREMENT_QUADRATIC, !MEASUREMENT_QUADRATIC,
      MEASUREMENT_QUADRATIC};
  // The measurement holds the calibration tail, and the capture line's width
  // or, by MEASUREMENT_HOLDS_SIGMA, fits the width from there; a saved state
  // supplies its values as the starting point.
  EscapeShape default_shape;
  default_shape.sigma = line.sigma;
  default_shape.sigma_held = MEASUREMENT_HOLDS_SIGMA;
  default_shape.tail_yield_ratio =
      FullRangeTailRatio(shape.ge_tail_height_ratio, shape.ge_tau_over_sigma);
  default_shape.tau_over_sigma = shape.ge_tau_over_sigma;
  // AU writes the fits' plots and the measurement's saved state under this
  // run's chain directory, then the figure goes back to plots/czt/figures.
  const TString figures_dir = PlottingUtils::GetPlotsBaseDir();
  PlottingUtils::SetPlotsBaseDir(escape_dir);
  // A quadratic measurement starts where the straight line over its range,
  // fitted cold, ends: the curvature can then only improve on the line, which
  // is also the check of whether the curvature is needed.
  AuEscapeFit measurement, linear_alternative, linear_check;
  FitResult quadratic_seed;
  if (MEASUREMENT_QUADRATIC) {
    linear_check = FitEscapesAu(
        events, line, start_window, default_shape, kFALSE, kFALSE, kFALSE, bin,
        kFALSE, EscapeStatePath(escape_dir, input_name, "escapes_linear_check"),
        input_name, "escapes_linear_check", nullptr);
    if (linear_check.valid)
      quadratic_seed = QuadraticSeedFromLine(
          linear_check.result, linear_check.window.lo, linear_check.window.hi);
  }
  for (Int_t v = 0; v < n_variants; v++) {
    const Bool_t cd_apart = v > n_alternatives;
    EscapeWindow window = start_window;
    EscapeShape held = default_shape;
    FitResult seed;
    const FitResult *seed_used = nullptr;
    if (v > 0) {
      // The alternatives and the check: the measurement's range and fitted
      // shape, but for the one choice each changes, starting from the
      // measurement; the Cd K-alpha1 peak fitted apart starts at the yield
      // the tied fit gives it.
      if (!measurement.valid)
        break;
      window = measurement.window;
      held = measurement.shape;
      if (v == 1) {
        held.sigma = photopeak_sigma;
        held.sigma_held = kTRUE;
      }
      if (v == 2 && MEASUREMENT_QUADRATIC) {
        window.lo = LINEAR_WINDOW_LO_KEV;
        window.hi = LINEAR_WINDOW_HI_KEV;
      }
      seed = measurement.result;
      if (cd_apart) {
        PeakFitResult kalpha1 = seed.peaks[0];
        kalpha1.mu = line.mu - ESCAPE_XRAY_KEV[CD_KALPHA1_LINE];
        kalpha1.gaus_amplitude =
            measurement.cd_kalpha *
            GEANT4_INSIDE_SERIES_SHARE[CD_KALPHA1_LINE] *
            WindowShare(kalpha1.mu, held.sigma, window.lo, window.hi);
        kalpha1.low_exp_tail_amplitude =
            kalpha1.gaus_amplitude * held.tail_yield_ratio;
        seed.peaks.push_back(kalpha1);
      }
      seed_used = &seed;
    }
    if (v == 0 && MEASUREMENT_QUADRATIC && linear_check.valid)
      seed_used = &quadratic_seed;
    AuEscapeFit fit = FitEscapesAu(
        events, line, window, held, quadratic[v], cd_apart, kFALSE, bin,
        v == 0 && editor, EscapeStatePath(escape_dir, input_name, labels[v]),
        input_name, labels[v], seed_used);
    if (!fit.valid)
      continue;
    Double_t fraction = fit.cd_kbeta / line.gaus_yield;
    Double_t stat = TMath::Sqrt(
        TMath::Power(fit.cd_kbeta_err / line.gaus_yield, 2) +
        TMath::Power(fraction * line.gaus_yield_err / line.gaus_yield, 2));
    std::cout << names[v] << " Cd K-beta escape fraction " << std::fixed
              << std::setprecision(4) << fraction << " +/- " << stat;
    if (cd_apart)
      std::cout << ", Cd K-alpha " << fit.cd_kalpha / line.gaus_yield << " +/- "
                << fit.cd_kalpha_err / line.gaus_yield;
    std::cout << "  (" << std::setprecision(2) << fit.window.lo << "-"
              << fit.window.hi << " keV, sigma " << std::setprecision(4)
              << fit.shape.sigma << " keV "
              << (fit.shape.sigma_held ? "held" : "fitted") << ", tau/sigma "
              << std::setprecision(2) << fit.shape.tau_over_sigma << ")"
              << std::endl;
    if (v == 0) {
      measurement = fit;
      out.cd_kbeta = fraction;
      out.stat = stat;
    } else if (v <= n_alternatives) {
      out.model = TMath::Max(out.model, TMath::Abs(fraction - out.cd_kbeta));
    }
    if (v == 2 && !quadratic[v])
      linear_alternative = fit;
  }
  // A quadratic measurement against the straight line over its own range: the
  // curvature's significance, and below the two chi2 on the figure's bins. A
  // range the editor moved takes a new line, started from the measurement
  // with the linear alternative's slope (the measurement's is a Chebyshev
  // coefficient).
  const Bool_t check_range_moved =
      linear_check.window.lo != measurement.window.lo ||
      linear_check.window.hi != measurement.window.hi;
  if (measurement.valid && measurement.quadratic &&
      (!linear_check.valid || check_range_moved)) {
    FitResult check_seed = measurement.result;
    check_seed.quad_bkg_curvature = 0;
    if (linear_alternative.valid)
      check_seed.lin_bkg_slope = linear_alternative.result.lin_bkg_slope;
    linear_check = FitEscapesAu(
        events, line, measurement.window, measurement.shape, kFALSE, kFALSE,
        kFALSE, bin, kFALSE,
        EscapeStatePath(escape_dir, input_name, "escapes_linear_check"),
        input_name, "escapes_linear_check", &check_seed);
  }
  if (measurement.valid && measurement.quadratic) {
    const Double_t curvature = measurement.result.quad_bkg_curvature;
    const Double_t curvature_err = measurement.result.quad_bkg_curvature_error;
    std::cout << "Continuum curvature over " << std::setprecision(1)
              << measurement.window.lo << "-" << measurement.window.hi
              << " keV: " << std::setprecision(5) << curvature << " +/- "
              << curvature_err << ", " << std::setprecision(1)
              << TMath::Abs(curvature / curvature_err) << " sigma from a line"
              << std::endl;
    if (linear_check.valid)
      std::cout << "Check, linear continuum over the same range: Cd K-beta "
                << "escape fraction " << std::setprecision(4)
                << linear_check.cd_kbeta / line.gaus_yield << std::endl;
  }
  PlottingUtils::SetPlotsBaseDir(figures_dir);
  DeleteHists(hists);
  if (!measurement.valid)
    return out;
  out.total = TMath::Sqrt(out.stat * out.stat + out.model * out.model);
  out.capture_sigma = line.sigma;
  out.photopeak_sigma = photopeak_sigma;
  out.window = measurement.window;
  out.sigma = measurement.shape.sigma;
  out.valid = kTRUE;

  // A look at the 01/16 no-shield runs, on the 01/15 calibration: Ge on the
  // detector with its active background, and the graphite castle's active
  // background.
  TF1 *cal_0115 = ReadCalibration(calibrated_dir +
                                  "/calibration_function_low_" + day + ".root");
  if (cal_0115) {
    ExploreRun(project_root, escape_dir,
               Constants::NOSHIELD_GEONCZT_0_5PERCENT_20260116, cal_0115, bin,
               shape, kTRUE, EscapeWindow());
    ExploreRun(project_root, escape_dir,
               Constants::NOSHIELD_ACTIVEBACKGROUND_0_5PERCENT_20260116,
               cal_0115, bin, shape, kFALSE, EscapeWindow());
    ExploreRun(project_root, escape_dir,
               Constants::NOSHIELD_GRAPHITECASTLEBACKGROUND_10PERCENT_20260116,
               cal_0115, bin, shape, kFALSE, EscapeWindow());
    delete cal_0115;
  }

  // The figure's counts on the comb grid the 95.902 keV line is fitted on
  // (its histograms' first starting point, CAPTURE_HISTS_LO_KEV), from the
  // grid point at least 2 keV below the range to past Pb K-alpha1 for its
  // check. A comb-binned CZT spectrum's chi2 depends on that phase, so each
  // starting point's is printed beside the one drawn.
  const Double_t show_lo = measurement.window.lo,
                 show_hi = measurement.window.hi;
  const Double_t grid_steps =
      TMath::Ceil((CAPTURE_HISTS_LO_KEV -
                   TMath::Min(show_lo, measurement.window.lo - 2.0)) /
                  bin);
  const Double_t display_lo = CAPTURE_HISTS_LO_KEV - grid_steps * bin;
  std::vector<TH1D *> display =
      BuildCountHists(run_path, "display_0115", display_lo,
                      TMath::Max(show_hi, PB_CHECK_HI_KEV) + 2.0, bin);
  if (display.empty())
    return out;
  std::cout << "FIGURE czt_escapes_0115 chi2/ndf at the " << display.size()
            << " starting points of a comb bin (the first drawn):";
  for (size_t k = 0; k < display.size(); k++) {
    EscapeFit at = AsBinnedFit(measurement, display[k], line);
    std::cout << " " << std::setprecision(3) << at.chi2 / at.ndf;
  }
  std::cout << std::endl;
  if (linear_check.valid) {
    std::cout << "Linear minus quadratic continuum, Pearson chi2 over the "
              << "range at each starting point:";
    for (size_t k = 0; k < display.size(); k++) {
      EscapeFit quadratic_at = AsBinnedFit(measurement, display[k], line);
      EscapeFit linear_at = AsBinnedFit(linear_check, display[k], line);
      std::cout << " " << std::setprecision(1)
                << linear_at.chi2 - quadratic_at.chi2;
    }
    std::cout << std::endl;
  }
  EscapeFit shown = AsBinnedFit(measurement, display[0], line);
  CheckPbKalpha1(display[0], shown);
  DrawEscapeWindow(display[0], shown, measurement.window.lo,
                   measurement.window.hi, show_lo, show_hi, "czt_escapes_0115");
  DeleteHists(display);
  return out;
}

// A Cd-shield background run: the Cd K-beta escape beside free Pb K-alpha
// lines, and the in-crystal and shield fraction sets compared.
struct ShieldCheck {
  Bool_t valid = kFALSE;
  Fraction cd_kbeta_te_inside, cd_kbeta_te_shield;
  Double_t delta_baker_cousins = 0; // in-crystal set minus shield set
};

ShieldCheck CheckShieldRun(const TString &calibrated_dir,
                           const TString &pair_tag, const TString &run,
                           const RateSubShape &start_shape) {
  ShieldCheck out;
  TF1 *cal =
      ReadCalibration(calibrated_dir + "/calibration_function_low_20260113_" +
                      pair_tag + ".root");
  if (!cal)
    return out;
  const Double_t bin = COMB_PERIOD_RAW_KEV * cal->GetParameter(1);
  delete cal;
  std::vector<TH1D *> hists =
      BuildCountHists(calibrated_dir + "/" + run + ".root", pair_tag,
                      SHIELD_WINDOW_LO_KEV - 2.0, CAPTURE_FIT_HI + 2.0, bin);
  if ((Int_t)hists.size() != N_RATESUB_PHASES)
    return out;

  // Every line takes the 01/15 tail; a free tail rails on these spectra.
  const RateSubShape &shape = start_shape;
  CaptureLine line =
      AverageCaptureLine(hists, shape.ge_tail_height_ratio,
                         shape.ge_tau_over_sigma, kTRUE, pair_tag);
  if (!line.valid) {
    DeleteHists(hists);
    return out;
  }
  std::cout << pair_tag << " background run: 95.902 keV line Gaussian yield "
            << std::setprecision(0) << line.gaus_yield << " +/- "
            << line.gaus_yield_err << std::endl;
  WindowFitConfig tied;
  tied.lo = SHIELD_WINDOW_LO_KEV;
  tied.hi = SHIELD_WINDOW_HI_KEV;
  tied.with_pb = kTRUE;

  WindowFitConfig te_shield = tied;
  te_shield.te_kalpha_over_cd_kalpha =
      ESCAPES_OUTSIDE.series[2] / ESCAPES_OUTSIDE.series[0];
  te_shield.te_kbeta_over_te_kalpha =
      ESCAPES_OUTSIDE.series[3] / ESCAPES_OUTSIDE.series[2];
  WindowFitConfig inside_set = tied;
  inside_set.mode = kFixedSet;
  inside_set.fixed_set = &ESCAPES_INSIDE;
  WindowFitConfig shield_set = tied;
  shield_set.mode = kFixedSet;
  shield_set.fixed_set = &ESCAPES_OUTSIDE;

  std::vector<EscapeFit> fits_te_inside =
      FitPhases(hists, line, shape, tied, pair_tag + "_te_inside");
  std::vector<EscapeFit> fits_te_shield =
      FitPhases(hists, line, shape, te_shield, pair_tag + "_te_shield");
  std::vector<EscapeFit> fits_inside =
      FitPhases(hists, line, shape, inside_set, pair_tag + "_inside_set");
  std::vector<EscapeFit> fits_shield =
      FitPhases(hists, line, shape, shield_set, pair_tag + "_shield_set");
  out.cd_kbeta_te_inside = SeriesFraction(fits_te_inside, line, 1);
  out.cd_kbeta_te_shield = SeriesFraction(fits_te_shield, line, 1);
  out.delta_baker_cousins =
      MeanBakerCousins(fits_inside) - MeanBakerCousins(fits_shield);
  out.valid = out.cd_kbeta_te_inside.valid && out.cd_kbeta_te_shield.valid;
  PrintFraction(pair_tag + ", Te escapes the in-crystal way:", "Cd K-beta",
                out.cd_kbeta_te_inside);
  PrintFraction(pair_tag + ", Te escapes the shield way:", "Cd K-beta",
                out.cd_kbeta_te_shield);
  std::cout << pair_tag << ": Baker-Cousins chi2 of the in-crystal set minus "
            << "the shield set's " << std::setprecision(1)
            << out.delta_baker_cousins << " (positive favours the shield)"
            << std::endl;
  DeleteHists(hists);
  return out;
}

} // namespace

void CaptureEscapeFraction() {
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                project_root + "/plots/czt/figures",
                                project_root + "/root_files");
  const TString calibrated_dir =
      project_root + "/root_files/calibrated_" + PRODUCTION_TAG;
  const TString fits_dir =
      project_root + "/plots/czt/chain/" + PRODUCTION_TAG + "/fits";

  InsideResult inside = MeasureInside(project_root, calibrated_dir, fits_dir);
  if (!inside.valid)
    return;
  const Geant4Fit geant4 =
      FitGeant4InCrystal(project_root, inside.capture_sigma);
  const Double_t ratio = CD_KA_OVER_KB;
  const Double_t kbeta = inside.cd_kbeta;
  const Double_t measured[4] = {ratio * kbeta, kbeta,
                                ratio * kbeta * GEANT4_INSIDE_TE_KA_OVER_CD_KA,
                                ratio * kbeta * GEANT4_INSIDE_TE_KA_OVER_CD_KA *
                                    GEANT4_INSIDE_TE_KB_OVER_TE_KA};
  std::cout << std::fixed << std::setprecision(4)
            << "In-crystal fractions: Cd K-alpha " << measured[0]
            << ", Cd K-beta " << measured[1] << ", Te K-alpha " << measured[2]
            << ", Te K-beta " << measured[3] << "; Cd K-beta +/- "
            << inside.stat << " (stat) +/- " << inside.model
            << " (alternatives) = +/- " << inside.total << " ("
            << std::setprecision(1) << 100.0 * inside.total / kbeta << "%)"
            << std::endl;
  // The constants production uses, at the precision they are written to.
  for (Int_t s = 0; s < 4; s++)
    if (TMath::Nint(1e5 * measured[s]) !=
        TMath::Nint(1e5 * ESCAPES_INSIDE.series[s]))
      std::cout << "WARNING: ESCAPES_INSIDE.series[" << s << "] is "
                << std::setprecision(5) << ESCAPES_INSIDE.series[s]
                << ", the measurement " << measured[s] << std::endl;
  if (TMath::Nint(1e3 * inside.total / kbeta) !=
      TMath::Nint(1e3 * ESCAPES_INSIDE_REL_ERR))
    std::cout << "WARNING: ESCAPES_INSIDE_REL_ERR is " << std::setprecision(3)
              << ESCAPES_INSIDE_REL_ERR << ", the measurement "
              << inside.total / kbeta << std::endl;

  // The Cd-shield fits take the 01/15 tail.
  PeakFitResult am, ba;
  RateSubShape start_shape;
  if (ReadSavedTail(fits_dir + "/Am_59.5keV_PostReactor_Am241_20260115.roofits",
                    1, am) &&
      ReadSavedTail(
          fits_dir + "/Ba_80.98keV_PostReactor_Ba133_20260115.roofits", 2, ba))
    start_shape = RateSubShapeFromLines(am, ba);
  ShieldCheck cd10 = CheckShieldRun(
      calibrated_dir, "CdShield10",
      Constants::CDSHIELDBACKGROUND_10PERCENT_20260113, start_shape);
  ShieldCheck cd25 = CheckShieldRun(
      calibrated_dir, "CdShield25",
      Constants::CDSHIELDBACKGROUND_25PERCENT_20260113, start_shape);

  const TString result_path = project_root + "/results/escape_fractions.result";
  std::ofstream out(result_path.Data());
  out << "# Written by czt/CaptureEscapeFraction.cpp. Fractions of the 95.902 "
         "keV line's Gaussian yield."
      << std::endl;
  out << "# In-crystal set, measured in the 01/15 beam background run "
         "(ESCAPES_INSIDE takes it)."
      << std::endl;
  out << std::fixed << std::setprecision(6);
  out << "inside_cd_kalpha " << measured[0] << std::endl;
  out << "inside_cd_kbeta " << measured[1] << std::endl;
  out << "inside_te_kalpha " << measured[2] << std::endl;
  out << "inside_te_kbeta " << measured[3] << std::endl;
  out << "inside_cd_kbeta_err_stat " << inside.stat << std::endl;
  out << "inside_cd_kbeta_err_alternatives " << inside.model << std::endl;
  out << "inside_cd_kbeta_err " << inside.total << std::endl;
  out << "inside_relative_err " << inside.total / kbeta << std::endl;
  out << "# The measurement's range (a saved editor state's, or the default "
         "window) and its escape lines' Gaussian width, held or fitted. keV."
      << std::endl;
  out << "inside_window_lo " << inside.window.lo << std::endl;
  out << "inside_window_hi " << inside.window.hi << std::endl;
  out << "inside_sigma " << inside.sigma << std::endl;
  out << "# The escape lines' Gaussian width, the 01/15 capture line's, and "
         "the alternative, the Am-241 and Ba-133 photopeak width near the Ge "
         "line (Escape96Plots.cpp smears the Geant4 spectrum with the first). "
         "keV."
      << std::endl;
  out << "capture_sigma " << inside.capture_sigma << std::endl;
  out << "photopeak_sigma " << inside.photopeak_sigma << std::endl;
  if (geant4.valid) {
    out << "# Production's escape model on the Geant4 in-crystal run smeared "
           "with capture_sigma, 60-80 keV: Pearson chi2 and ndf, and the Cd "
           "K-alpha / K-beta ratio with the two series fitted apart (the fits "
           "hold Geant4's counted ratio)."
        << std::endl;
    out << std::setprecision(2) << "geant4_fit_chi2 " << geant4.chi2
        << std::endl;
    out << "geant4_fit_ndf " << geant4.ndf << std::endl;
    out << std::setprecision(4) << "geant4_cd_ka_over_kb_apart "
        << geant4.cd_ka_over_kb_apart << std::endl;
    out << "geant4_cd_ka_over_kb_apart_err " << geant4.cd_ka_over_kb_apart_err
        << std::endl;
    out << "geant4_cd_ka_over_kb_held " << CD_KA_OVER_KB << std::endl;
    out << std::setprecision(6);
  }
  out << "# The escape lines, 95.902 keV minus the SRD 128 X-ray energies, two "
         "per series (Cd K-alpha, Cd K-beta, Te K-alpha, Te K-beta). keV."
      << std::endl;
  const char *series_keys[4] = {"cd_kalpha", "cd_kbeta", "te_kalpha",
                                "te_kbeta"};
  Int_t line_in_series[4] = {0, 0, 0, 0};
  out << std::setprecision(3);
  for (Int_t i = 0; i < N_ESCAPE_LINES; i++) {
    Int_t s = ESCAPE_SERIES[i];
    out << "escape_line_" << series_keys[s] << "_" << ++line_in_series[s] << " "
        << ReferenceLines::CD113_CAPTURE - ESCAPE_XRAY_KEV[i] << std::endl;
  }
  out << std::setprecision(6);
  out << "# Cd-shield background runs of 01/13: the Cd K-beta escape beside "
         "Pb K-alpha, and the Baker-Cousins chi2 of the in-crystal set minus "
         "the shield set's."
      << std::endl;
  const ShieldCheck *checks[2] = {&cd10, &cd25};
  const char *keys[2] = {"cd10", "cd25"};
  for (Int_t i = 0; i < 2; i++) {
    if (!checks[i]->valid)
      continue;
    const Fraction &f = checks[i]->cd_kbeta_te_inside;
    out << keys[i] << "_cd_kbeta " << f.value << std::endl;
    out << keys[i] << "_cd_kbeta_err "
        << TMath::Sqrt(f.stat * f.stat + f.phase_rms * f.phase_rms)
        << std::endl;
    out << keys[i] << "_cd_kbeta_te_shield "
        << checks[i]->cd_kbeta_te_shield.value << std::endl;
    out << keys[i] << "_delta_chi2_inside_minus_shield " << std::setprecision(2)
        << checks[i]->delta_baker_cousins << std::setprecision(6) << std::endl;
  }
  std::cout << "Wrote " << result_path << std::endl;
}
