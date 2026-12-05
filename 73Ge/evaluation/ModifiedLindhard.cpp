// Fits of the germanium quenching factor with the Lindhard model and with the
// excess-ionization ("modified Lindhard") model of Kavner et al.,
//   E_ee = Q_L(kappa, E_nr) E_nr + eta* W,  W = 2.96 eV,
// to the measurements in GeYieldData.hpp, with the 255 eV capture recoils
// measured against this work's 68.75 keV gamma ray.
//
// Each source's stated common uncertainties are nuisance parameters, one per
// common effect, each a standard normal pull shared by the points it moves:
// a shift of the reported ionization (a subtracted level or gamma energy, an
// energy-scale offset) or of the true recoil energy (a neutron-energy or
// recoil-energy scale). Where a source puts that part inside its printed
// errors, it is taken out of each point's error first. This is the fit form
// of a BLUE: with linear effects it equals a chi2 with the full covariance.
// The 68.75 keV gamma energy, which every capture-line ionization subtracts,
// takes that covariance form itself: it stays at its measured value and its
// uncertainty is a fully correlated term between those points, so a model's
// tension with them shows on the points and not as a moved gamma energy.
// A point-to-point recoil-energy error enters through the model's slope.
// Asymmetric errors use the side toward the model.
//
// Fits: all data and the HPGe data alone, each with the Lindhard model at
// Lindhard's nominal kappa, the Lindhard model (kappa), and the
// excess-ionization model (kappa, eta*); and, for the correlated fits, a scan
// of Kavner et al.'s roll-off energy E_0 with upper limits on it, and a scan
// of a bias on the capture-line ionizations. The dissertation's table holds
// the correlated fits, and its ge_roll_off figure the E_0 scan; the fits with
// every error uncorrelated, as Kavner et al. fit, are printed and written to
// the result file as a cross-check only, since they let common systematics
// such as Collar et al.'s calibration intercept act point by point. All data
// includes Jones and Kraner's 1975 capture point, which Kavner et al. leave
// out of their fit without giving a reason, and leaves out Sattler et al.
// (GeYieldData.hpp states why). Kavner et al.'s adaptive subsets are not
// used: they choose the datasets to drop with one of the two models being
// compared.
// The dissertation's significance is an added parameter's distance from its
// value in the model it extends, over its fitted uncertainty times
// S = sqrt(chi2/ndf) of that fit when above 1 (the PDG scale factor). The
// Delta chi2 form, sqrt(Delta chi2) / S, is printed and written beside it.
//
// Reads results/recommended_value.result and results/recoil_energy.result;
// writes results/modified_lindhard.result, the dissertation's table
// (ge_yield_fit_table.tex) and its figures in plots/evaluation: the data
// (ge_yield_data), the fits (ge_yield_fit_all, ge_yield_fit_hpge) and the
// E_0 scan (ge_roll_off).
//
// Usage: root -b -q 'ModifiedLindhard.cpp+'
#include "FigureStyle.hpp"
#include "GeIonizationModel.hpp"
#include "GeYieldData.hpp"
#include "InitUtils.hpp"
#include "PlottingUtils.hpp"
#include "ProjectPaths.hpp"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TString.h>
#include <TSystem.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

using GeIonizationModel::IonizationKeV;

// The yield figures' plot width, wider than the standard 1200 px so the
// frame has room beside the long legend.
const Int_t YIELD_PLOT_WIDTH_PX = 1600;

enum Detector { kGeLi, kHPGe };

// How one nuisance moves one point, per unit pull: the true recoil energy
// and the reported ionization, both keV.
struct Coupling {
  Int_t nuisance;
  Double_t recoil_kev;
  Double_t ionization_kev;
};

// A measurement as a yield (reported ionization over reported recoil
// energy, a fraction) with its uncorrelated errors and its couplings.
struct YieldPoint {
  TString dataset;
  Detector detector;
  Double_t recoil_kev;
  Double_t yield;
  Double_t error_up;
  Double_t error_down;
  Double_t recoil_error_kev;
  std::vector<Coupling> couplings;
  // A capture-line point: tens of eV of recoil ionization measured as a shift
  // of the 68.75 keV line.
  Bool_t capture_line;
};

struct YieldData {
  std::vector<YieldPoint> points;
  std::vector<TString> nuisances;
  // The nuisance that enters as a covariance instead of a fitted pull.
  Int_t covariance_nuisance = -1;
};

// The 68.75 keV gamma ray the capture-line ionizations are measured against,
// the shift that puts Jones and Kraner's calibration on today's reference
// energies, and the mean capture recoil.
struct GammaReference {
  Double_t energy_kev;
  Double_t error_kev;
  Double_t jk_shift_kev;
  Double_t recoil_kev;
  Int_t nuisance;
};

Int_t AddNuisance(YieldData &data, const TString &name) {
  data.nuisances.push_back(name);
  return (Int_t)data.nuisances.size() - 1;
}

YieldPoint MakePoint(const TString &dataset, Detector detector,
                     Double_t recoil_kev, Double_t yield, Double_t error_up,
                     Double_t error_down) {
  YieldPoint point;
  point.dataset = dataset;
  point.detector = detector;
  point.recoil_kev = recoil_kev;
  point.yield = yield;
  point.error_up = error_up;
  point.error_down = error_down;
  point.recoil_error_kev = 0;
  point.capture_line = kFALSE;
  return point;
}

Coupling MakeCoupling(Int_t nuisance, Double_t recoil_kev,
                      Double_t ionization_kev) {
  Coupling coupling;
  coupling.nuisance = nuisance;
  coupling.recoil_kev = recoil_kev;
  coupling.ionization_kev = ionization_kev;
  return coupling;
}

// An error with a common part removed, in quadrature.
Double_t WithoutCommonPart(Double_t error, Double_t common) {
  Double_t remainder = error * error - common * common;
  if (remainder <= 0) {
    std::cerr << "ERROR: a common part (" << common
              << ") exceeds the error it is inside (" << error << ")"
              << std::endl;
    return 0;
  }
  return TMath::Sqrt(remainder);
}

Double_t IonizationSlope(Double_t recoil_kev, Double_t kappa, Double_t eta,
                         Double_t roll_off_kev = 0) {
  Double_t step = 1e-4 * recoil_kev;
  return (IonizationKeV(recoil_kev + step, kappa, eta, roll_off_kev) -
          IonizationKeV(recoil_kev - step, kappa, eta, roll_off_kev)) /
         (2.0 * step);
}

void AddYieldTable(YieldData &data, const TString &dataset, Detector detector,
                   const GeYieldData::SourcePoint *table, Int_t n) {
  for (Int_t i = 0; i < n; i++)
    data.points.push_back(MakePoint(dataset, detector, table[i].recoil_kev,
                                    table[i].value, table[i].error_up,
                                    table[i].error_down));
}

void AddChasman1967(YieldData &data) {
  using namespace GeYieldData;
  Int_t level_nuisance[2] = {
      AddNuisance(data, "Chasman 1967 Ge72 690 keV level"),
      AddNuisance(data, "Chasman 1967 Ge74 596 keV level")};
  Int_t neutron_nuisance = AddNuisance(data, "Chasman 1967 neutron energy");
  Double_t neutron_fraction =
      CHASMAN1967_NEUTRON_RECOIL_ERR_KEV / CHASMAN1967_NEUTRON_RECOIL_KEV;
  for (Int_t i = 0; i < CHASMAN1967_N; i++) {
    const SourcePoint &source = CHASMAN1967[i];
    Double_t level_part = CHASMAN1967_LEVEL_ERR_KEV / source.recoil_kev;
    Double_t neutron_part = source.value * neutron_fraction;
    Double_t common =
        TMath::Sqrt(level_part * level_part + neutron_part * neutron_part);
    Double_t error = WithoutCommonPart(source.error_up, common);
    YieldPoint point = MakePoint("Chasman 1967", kGeLi, source.recoil_kev,
                                 source.value, error, error);
    point.couplings.push_back(MakeCoupling(level_nuisance[CHASMAN1967_LEVEL[i]],
                                           0, CHASMAN1967_LEVEL_ERR_KEV));
    point.couplings.push_back(MakeCoupling(
        neutron_nuisance, source.recoil_kev * neutron_fraction, 0));
    data.points.push_back(point);
  }
}

void AddChasman1968(YieldData &data) {
  using namespace GeYieldData;
  Int_t level_nuisance = AddNuisance(data, "Chasman 1968 Ge72 691.4 keV level");
  for (Int_t i = 0; i < CHASMAN1968_N; i++) {
    const SourcePoint &source = CHASMAN1968[i];
    Double_t error_kev =
        WithoutCommonPart(source.error_up, CHASMAN1968_LEVEL_ERR_KEV);
    YieldPoint point =
        MakePoint("Chasman 1968", kGeLi, source.recoil_kev,
                  source.value / source.recoil_kev,
                  error_kev / source.recoil_kev, error_kev / source.recoil_kev);
    point.couplings.push_back(
        MakeCoupling(level_nuisance, 0, CHASMAN1968_LEVEL_ERR_KEV));
    data.points.push_back(point);
  }
}

// Jones and Kraner's recoil-energy scale error at a recoil energy: the
// straight line through their two stated values.
Double_t Jones1971ScaleErrKeV(Double_t recoil_kev) {
  using namespace GeYieldData;
  Double_t slope =
      (JONES1971_SCALE_ERR_KEV[1] - JONES1971_SCALE_ERR_KEV[0]) /
      (JONES1971_SCALE_ANCHOR_KEV[1] - JONES1971_SCALE_ANCHOR_KEV[0]);
  return JONES1971_SCALE_ERR_KEV[0] +
         slope * (recoil_kev - JONES1971_SCALE_ANCHOR_KEV[0]);
}

// The ionizations put against this work's gamma energy: the measured line is
// their ionization plus the level energy they subtracted, moved onto today's
// calibration like their gamma-only values in RecommendedValue.cpp.
void AddJones1971(YieldData &data, const GammaReference &gamma) {
  using namespace GeYieldData;
  Int_t scale_nuisance = AddNuisance(data, "Jones 1971 recoil-energy scale");
  for (Int_t i = 0; i < JONES1971_N; i++) {
    const SourcePoint &source = JONES1971[i];
    Double_t ionization_kev = source.value + JONES1971_LEVEL_KEV +
                              gamma.jk_shift_kev - gamma.energy_kev;
    YieldPoint point = MakePoint("Jones 1971", kGeLi, source.recoil_kev,
                                 ionization_kev / source.recoil_kev,
                                 source.error_up / source.recoil_kev,
                                 source.error_down / source.recoil_kev);
    point.recoil_error_kev = JONES1971_RELATIVE_RECOIL_ERR_KEV;
    point.couplings.push_back(MakeCoupling(
        scale_nuisance, Jones1971ScaleErrKeV(source.recoil_kev), 0));
    point.couplings.push_back(MakeCoupling(gamma.nuisance, 0, gamma.error_kev));
    data.points.push_back(point);
  }
}

// A capture-line ionization at the mean recoil: the gamma + recoil line minus
// this work's gamma energy, the line first moved onto today's calibration if
// it was measured on Jones and Kraner's.
void AddCaptureLine(YieldData &data, const TString &dataset, Detector detector,
                    Double_t gamma_plus_recoil_kev, Double_t error_kev,
                    Bool_t on_jones_kraner_scale, const GammaReference &gamma) {
  Double_t line_kev = gamma_plus_recoil_kev;
  if (on_jones_kraner_scale)
    line_kev += gamma.jk_shift_kev;
  Double_t ionization_kev = line_kev - gamma.energy_kev;
  YieldPoint point = MakePoint(
      dataset, detector, gamma.recoil_kev, ionization_kev / gamma.recoil_kev,
      error_kev / gamma.recoil_kev, error_kev / gamma.recoil_kev);
  point.couplings.push_back(MakeCoupling(gamma.nuisance, 0, gamma.error_kev));
  point.capture_line = kTRUE;
  data.points.push_back(point);
}

Double_t BarError(Double_t value, Double_t bar_end, Double_t fallback) {
  if (bar_end == GeYieldData::NO_BAR)
    return fallback;
  return TMath::Abs(bar_end - value);
}

void AddBaudis1998(YieldData &data) {
  using namespace GeYieldData;
  for (Int_t i = 0; i < BAUDIS1998_N; i++) {
    const FigurePoint &source = BAUDIS1998[i];
    data.points.push_back(MakePoint(
        "Baudis 1998", kHPGe, source.recoil_kev, source.value,
        BarError(source.value, source.bar_high, BAUDIS1998_MARKER_RADIUS),
        BarError(source.value, source.bar_low, BAUDIS1998_MARKER_RADIUS)));
  }
}

void AddCoGeNT(YieldData &data) {
  using namespace GeYieldData;
  for (Int_t i = 0; i < COGENT_N; i++) {
    const FigurePoint &source = COGENT[i];
    Double_t error_down = BarError(source.value, source.bar_low, 0);
    Double_t error_up = BarError(source.value, source.bar_high, error_down);
    data.points.push_back(MakePoint("CoGeNT", kHPGe, source.recoil_kev,
                                    source.value / 100.0, error_up / 100.0,
                                    error_down / 100.0));
  }
}

void AddCollar2021IronFilter(YieldData &data) {
  using namespace GeYieldData;
  Int_t intercept_nuisance =
      AddNuisance(data, "Collar 2021 calibration intercept");
  for (Int_t i = 0; i < COLLAR2021_FEF_N; i++) {
    const SourcePoint &source = COLLAR2021_FEF[i];
    Double_t intercept_percent =
        100.0 * COLLAR2021_INTERCEPT_ERR_KEV / source.recoil_kev;
    YieldPoint point = MakePoint(
        "Collar 2021 FeF", kHPGe, source.recoil_kev, source.value / 100.0,
        WithoutCommonPart(source.error_up, intercept_percent) / 100.0,
        WithoutCommonPart(source.error_down, intercept_percent) / 100.0);
    point.couplings.push_back(
        MakeCoupling(intercept_nuisance, 0, COLLAR2021_INTERCEPT_KEV));
    data.points.push_back(point);
  }
}

// The energy scale is an ionization offset of 12 eVee and each beam set's
// neutron energy a scale on its recoil energies (E_nr is proportional to
// E_n at a fixed angle). The band's half-width is the energy scale alone
// above about 1.5 keVnr; what it holds beyond that at low energy is taken as
// the trigger efficiency, which the paper calls dominant below 0.8 keVnr and
// negligible above 1.2 keVnr. The beam terms differ between sets at one
// energy, so a single band cannot hold them; they are taken from Table 1.
void AddBonhomme2022(YieldData &data) {
  using namespace GeYieldData;
  Int_t scale_nuisance = AddNuisance(data, "Bonhomme 2022 energy scale");
  Int_t trigger_nuisance =
      AddNuisance(data, "Bonhomme 2022 trigger efficiency");
  Int_t beam_nuisance[BONHOMME2022_N_BEAMS];
  for (Int_t b = 0; b < BONHOMME2022_N_BEAMS; b++)
    beam_nuisance[b] = AddNuisance(
        data, Form("Bonhomme 2022 beam %.1f keV", BONHOMME2022_BEAM_KEV[b]));
  for (Int_t i = 0; i < BONHOMME2022_N; i++) {
    const BonhommePoint &source = BONHOMME2022[i];
    YieldPoint point =
        MakePoint("Bonhomme 2022", kHPGe, source.recoil_kev, source.q,
                  source.bar_high - source.q, source.q - source.bar_low);
    point.couplings.push_back(
        MakeCoupling(scale_nuisance, 0, BONHOMME2022_ENERGY_SCALE_ERR_KEV));
    Double_t scale_part = BONHOMME2022_ENERGY_SCALE_ERR_KEV / source.recoil_kev;
    Double_t trigger_variance =
        source.band_half_width * source.band_half_width -
        scale_part * scale_part;
    if (trigger_variance > 0)
      point.couplings.push_back(
          MakeCoupling(trigger_nuisance, 0,
                       TMath::Sqrt(trigger_variance) * source.recoil_kev));
    Int_t beam = source.beam_set;
    point.couplings.push_back(
        MakeCoupling(beam_nuisance[beam],
                     source.recoil_kev * BONHOMME2022_BEAM_ERR_KEV[beam] /
                         BONHOMME2022_BEAM_KEV[beam],
                     0));
    data.points.push_back(point);
  }
}

// A point's residual (measured minus predicted yield), the variance of its
// own error, and its yield shift per unit of the covariance nuisance.
struct Residual {
  Double_t value;
  Double_t variance;
  Double_t shared;
};

// chi2 of the selected points; parameters: kappa, eta*, then one pull per
// nuisance (held at zero when not fitted). In the correlated form the
// covariance nuisance is never fitted: the points it acts on share it
// through their covariance V = D + s s^T (D their own variances, s their
// shifts), whose inverse is D^-1 - D^-1 s s^T D^-1 / (1 + s^T D^-1 s).
class YieldChi2 {
public:
  YieldChi2(const std::vector<const YieldPoint *> &points, Int_t n_nuisances,
            Int_t covariance_nuisance, Bool_t correlated,
            Double_t roll_off_kev = 0)
      : points_(points), n_nuisances_(n_nuisances),
        covariance_nuisance_(covariance_nuisance), correlated_(correlated),
        roll_off_kev_(roll_off_kev) {}

  Residual PointResidual(const YieldPoint &point,
                         const Double_t *parameters) const {
    Double_t kappa = parameters[0];
    Double_t eta = parameters[1];
    Double_t true_recoil_kev = point.recoil_kev;
    Double_t ionization_shift_kev = 0;
    if (correlated_) {
      for (size_t c = 0; c < point.couplings.size(); c++) {
        const Coupling &coupling = point.couplings[c];
        if (coupling.nuisance == covariance_nuisance_)
          continue;
        Double_t pull = parameters[2 + coupling.nuisance];
        true_recoil_kev += coupling.recoil_kev * pull;
        ionization_shift_kev += coupling.ionization_kev * pull;
      }
    }
    Double_t slope =
        IonizationSlope(true_recoil_kev, kappa, eta, roll_off_kev_);
    Residual residual;
    residual.shared = 0;
    Double_t common_variance = 0;
    for (size_t c = 0; c < point.couplings.size(); c++) {
      const Coupling &coupling = point.couplings[c];
      Double_t effect =
          (slope * coupling.recoil_kev + coupling.ionization_kev) /
          point.recoil_kev;
      if (!correlated_)
        common_variance += effect * effect;
      else if (coupling.nuisance == covariance_nuisance_)
        residual.shared += effect;
    }
    Double_t predicted =
        (IonizationKeV(true_recoil_kev, kappa, eta, roll_off_kev_) +
         ionization_shift_kev) /
        point.recoil_kev;
    Double_t yield_error =
        (predicted > point.yield) ? point.error_up : point.error_down;
    Double_t recoil_term = slope * point.recoil_error_kev / point.recoil_kev;
    residual.value = point.yield - predicted;
    residual.variance =
        yield_error * yield_error + recoil_term * recoil_term + common_variance;
    return residual;
  }

  // Measured minus predicted over the point's whole error: its own, and its
  // share of the covariance nuisance.
  Double_t PointPull(const YieldPoint &point,
                     const Double_t *parameters) const {
    Residual residual = PointResidual(point, parameters);
    return residual.value /
           TMath::Sqrt(residual.variance + residual.shared * residual.shared);
  }

  // chi2 of a set of points, those sharing the covariance nuisance through
  // their inverse covariance.
  Double_t SetChi2(const std::vector<const YieldPoint *> &points,
                   const Double_t *parameters) const {
    Double_t chi2 = 0, sum_rs = 0, sum_ss = 0;
    for (size_t i = 0; i < points.size(); i++) {
      Residual residual = PointResidual(*points[i], parameters);
      chi2 += residual.value * residual.value / residual.variance;
      sum_rs += residual.value * residual.shared / residual.variance;
      sum_ss += residual.shared * residual.shared / residual.variance;
    }
    return chi2 - sum_rs * sum_rs / (1.0 + sum_ss);
  }

  Double_t Evaluate(const Double_t *parameters) const {
    Double_t chi2 = SetChi2(points_, parameters);
    if (correlated_) {
      for (Int_t k = 0; k < n_nuisances_; k++)
        if (k != covariance_nuisance_)
          chi2 += parameters[2 + k] * parameters[2 + k];
    }
    return chi2;
  }

private:
  std::vector<const YieldPoint *> points_;
  Int_t n_nuisances_;
  Int_t covariance_nuisance_;
  Bool_t correlated_;
  Double_t roll_off_kev_;
};

struct FitConfig {
  TString key;
  TString title;
  std::vector<TString> datasets;
  Bool_t hpge_only;
  Bool_t correlated;
};

struct FitOutcome {
  Bool_t valid;
  Int_t n_points;
  Int_t n_fitted_nuisances;
  Double_t kappa;
  Double_t kappa_err;
  Double_t eta;
  Double_t eta_err;
  Double_t chi2;
  Int_t ndf;
  std::vector<Double_t> best;
  std::vector<Double_t> pulls;
  std::vector<Bool_t> fitted;
  std::vector<TString> dataset_names;
  std::vector<Double_t> dataset_chi2;
  std::vector<Int_t> dataset_points;
};

Double_t ScaledSignificance(const FitOutcome &lindhard,
                            const FitOutcome &excess) {
  Double_t delta = TMath::Max(lindhard.chi2 - excess.chi2, 0.0);
  Double_t scale = TMath::Max(1.0, TMath::Sqrt(excess.chi2 / excess.ndf));
  return TMath::Sqrt(delta) / scale;
}

// The dissertation's significance: how many standard deviations a model's
// added parameter lies from its value in the model it extends, with the
// fitted uncertainty widened by S = sqrt(chi2/ndf) of that fit when above 1
// (the PDG scale factor). For a parabolic chi2 it equals
// ScaledSignificance(); it needs no likelihood-ratio argument.
Double_t ParameterSignificance(Double_t value, Double_t null_value,
                               Double_t error, const FitOutcome &fit) {
  Double_t scale = TMath::Max(1.0, TMath::Sqrt(fit.chi2 / fit.ndf));
  return (value - null_value) / (error * scale);
}

Double_t KappaSignificance(const FitOutcome &lindhard) {
  return ParameterSignificance(lindhard.kappa,
                               GeIonizationModel::NominalKappa(),
                               lindhard.kappa_err, lindhard);
}

Double_t EtaSignificance(const FitOutcome &excess) {
  return ParameterSignificance(excess.eta, 0.0, excess.eta_err, excess);
}

Bool_t Selected(const YieldPoint &point, const FitConfig &config) {
  if (config.hpge_only && point.detector != kHPGe)
    return kFALSE;
  for (size_t d = 0; d < config.datasets.size(); d++)
    if (point.dataset == config.datasets[d])
      return kTRUE;
  return kFALSE;
}

FitOutcome RunFit(const YieldData &data, const FitConfig &config,
                  Bool_t excess_ionization, Double_t roll_off_kev = 0,
                  Double_t fixed_kappa = 0) {
  FitOutcome outcome;
  outcome.valid = kFALSE;
  std::vector<const YieldPoint *> points;
  Int_t n_nuisances = (Int_t)data.nuisances.size();
  outcome.fitted.assign(n_nuisances, kFALSE);
  for (size_t i = 0; i < data.points.size(); i++) {
    if (!Selected(data.points[i], config))
      continue;
    points.push_back(&data.points[i]);
    for (size_t c = 0; c < data.points[i].couplings.size(); c++) {
      Int_t nuisance = data.points[i].couplings[c].nuisance;
      outcome.fitted[nuisance] =
          config.correlated && nuisance != data.covariance_nuisance;
    }
  }
  outcome.n_points = (Int_t)points.size();

  YieldChi2 chi2(points, n_nuisances, data.covariance_nuisance,
                 config.correlated, roll_off_kev);
  ROOT::Math::Functor functor(&chi2, &YieldChi2::Evaluate, 2 + n_nuisances);
  ROOT::Math::Minimizer *minimizer =
      ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  minimizer->SetFunction(functor);
  minimizer->SetStrategy(2);
  minimizer->SetTolerance(1e-4);
  minimizer->SetMaxFunctionCalls(1000000);
  minimizer->SetPrintLevel(0);
  if (fixed_kappa > 0)
    minimizer->SetFixedVariable(0, "kappa", fixed_kappa);
  else
    minimizer->SetLimitedVariable(0, "kappa", 0.157, 0.001, 0.02, 1.0);
  if (excess_ionization)
    minimizer->SetVariable(1, "eta", 5.0, 0.1);
  else
    minimizer->SetFixedVariable(1, "eta", 0.0);
  outcome.n_fitted_nuisances = 0;
  for (Int_t k = 0; k < n_nuisances; k++) {
    std::string name = Form("pull_%d", k);
    if (outcome.fitted[k]) {
      minimizer->SetVariable(2 + k, name, 0.0, 0.1);
      outcome.n_fitted_nuisances++;
    } else {
      minimizer->SetFixedVariable(2 + k, name, 0.0);
    }
  }
  Bool_t converged = minimizer->Minimize();
  minimizer->Hesse();
  outcome.valid = converged && minimizer->Status() == 0;
  const Double_t *best = minimizer->X();
  const Double_t *errors = minimizer->Errors();
  outcome.kappa = best[0];
  outcome.kappa_err = (fixed_kappa > 0) ? 0 : errors[0];
  outcome.eta = best[1];
  outcome.eta_err = excess_ionization ? errors[1] : 0;
  outcome.chi2 = minimizer->MinValue();
  outcome.ndf = outcome.n_points - (fixed_kappa > 0 ? 0 : 1) -
                (excess_ionization ? 1 : 0);
  outcome.best.assign(best, best + 2 + n_nuisances);
  for (Int_t k = 0; k < n_nuisances; k++)
    outcome.pulls.push_back(best[2 + k]);
  // Each dataset's chi2 from its own points and their own covariance block.
  std::vector<std::vector<const YieldPoint *>> by_dataset;
  for (size_t i = 0; i < points.size(); i++) {
    Int_t index = -1;
    for (size_t d = 0; d < outcome.dataset_names.size(); d++)
      if (outcome.dataset_names[d] == points[i]->dataset)
        index = (Int_t)d;
    if (index < 0) {
      outcome.dataset_names.push_back(points[i]->dataset);
      by_dataset.push_back(std::vector<const YieldPoint *>());
      index = (Int_t)outcome.dataset_names.size() - 1;
    }
    by_dataset[index].push_back(points[i]);
  }
  for (size_t d = 0; d < by_dataset.size(); d++) {
    outcome.dataset_chi2.push_back(chi2.SetChi2(by_dataset[d], best));
    outcome.dataset_points.push_back((Int_t)by_dataset[d].size());
  }
  delete minimizer;
  return outcome;
}

// Kavner et al.'s roll-off energy E_0, scanned: the excess-ionization fit
// redone at each fixed E_0, with kappa, eta and every pull free, to see
// whether the data settle E_0. E_0 = 0 is the constant excess of the fits
// above. eta is then the excess well above E_0; the excess at the capture
// recoil is eta (1 - exp(-E_nr / E_0)).
const Int_t N_ROLL_OFF = 10;
const Double_t ROLL_OFF_EV[N_ROLL_OFF] = {0,   50,  100, 150, 200,
                                          255, 300, 400, 500, 1000};
// Upper limits on E_0 where the chi2 rise over E_0 = 0 reaches these
// significances, sqrt(rise) / S, with S as in ScaledSignificance().
const Int_t N_ROLL_OFF_LIMITS = 2;
const Double_t ROLL_OFF_LIMIT_SIGMA[N_ROLL_OFF_LIMITS] = {1.0, 2.0};

// The figure's finer grid, 0 to ROLL_OFF_FINE_MAX_EV.
const Double_t ROLL_OFF_FINE_STEP_EV = 20.0;
const Double_t ROLL_OFF_FINE_MAX_EV = 500.0;

struct RollOffScan {
  TString label;
  std::vector<FitOutcome> fits;
  Double_t limit_ev[N_ROLL_OFF_LIMITS];
  // The chi2 rise over E_0 = 0 on the figure's grid.
  std::vector<Double_t> fine_ev;
  std::vector<Double_t> fine_delta;
};

// The chi2 rise over E_0 = 0 that a significance corresponds to.
Double_t RollOffTarget(const FitOutcome &constant, Double_t sigma) {
  Double_t scale_squared = TMath::Max(1.0, constant.chi2 / constant.ndf);
  return sigma * sigma * scale_squared;
}

// The E_0 at which the chi2 rise reaches a significance, by bisection
// between the grid points around it; -1 if the grid never reaches it.
Double_t RollOffLimitEv(const YieldData &data, const FitConfig &config,
                        const RollOffScan &scan, Double_t sigma) {
  const FitOutcome &constant = scan.fits[0];
  Double_t target = RollOffTarget(constant, sigma);
  Int_t i = 1;
  while (i < N_ROLL_OFF && scan.fits[i].chi2 - constant.chi2 < target)
    i++;
  if (i == N_ROLL_OFF)
    return -1;
  Double_t low = ROLL_OFF_EV[i - 1], high = ROLL_OFF_EV[i];
  for (Int_t k = 0; k < 10; k++) {
    Double_t middle = 0.5 * (low + high);
    FitOutcome fit = RunFit(data, config, kTRUE, middle / 1000.0);
    if (fit.chi2 - constant.chi2 < target)
      low = middle;
    else
      high = middle;
  }
  return 0.5 * (low + high);
}

RollOffScan ScanRollOff(const YieldData &data, const FitConfig &config,
                        const TString &label, Double_t capture_recoil_kev) {
  RollOffScan scan;
  scan.label = label;
  std::cout << std::endl << "Roll-off scan, " << config.title << std::endl;
  std::cout << "  E0 [eV]   kappa    eta [e-]       excess at "
            << std::setprecision(1) << 1000.0 * capture_recoil_kev
            << " eV [e-]   chi2     chi2 - chi2(E0 = 0)   valid" << std::endl;
  for (Int_t i = 0; i < N_ROLL_OFF; i++) {
    FitOutcome fit = RunFit(data, config, kTRUE, ROLL_OFF_EV[i] / 1000.0);
    scan.fits.push_back(fit);
    Double_t factor =
        (ROLL_OFF_EV[i] > 0)
            ? 1.0 - TMath::Exp(-1000.0 * capture_recoil_kev / ROLL_OFF_EV[i])
            : 1.0;
    std::cout << "  " << std::setw(7) << std::setprecision(0) << ROLL_OFF_EV[i]
              << "   " << std::setprecision(4) << fit.kappa << "   "
              << std::setprecision(1) << std::setw(5) << fit.eta << " +/- "
              << std::setw(4) << fit.eta_err << "   " << std::setw(5)
              << fit.eta * factor << " +/- " << std::setw(4)
              << fit.eta_err * factor << "             " << std::setprecision(2)
              << std::setw(7) << fit.chi2 << "   " << std::setw(7)
              << fit.chi2 - scan.fits[0].chi2 << "             "
              << (fit.valid ? "yes" : "NO") << std::endl;
  }
  for (Double_t e0 = 0; e0 <= ROLL_OFF_FINE_MAX_EV + 0.5;
       e0 += ROLL_OFF_FINE_STEP_EV) {
    FitOutcome fit = RunFit(data, config, kTRUE, e0 / 1000.0);
    if (!fit.valid)
      std::cout << "  E0 " << e0 << " eV: fit NOT CONVERGED" << std::endl;
    scan.fine_ev.push_back(e0);
    scan.fine_delta.push_back(fit.chi2 - scan.fits[0].chi2);
  }
  for (Int_t l = 0; l < N_ROLL_OFF_LIMITS; l++) {
    scan.limit_ev[l] =
        RollOffLimitEv(data, config, scan, ROLL_OFF_LIMIT_SIGMA[l]);
    std::cout << "  E0 limit at " << std::setprecision(0)
              << ROLL_OFF_LIMIT_SIGMA[l] << " sigma (chi2 rise "
              << std::setprecision(2)
              << RollOffTarget(scan.fits[0], ROLL_OFF_LIMIT_SIGMA[l])
              << "): " << std::setprecision(0) << scan.limit_ev[l] << " eV"
              << std::endl;
  }
  return scan;
}

// The excess-ionization fit with kappa held at Lindhard's nominal value and
// eta free, scanned in E_0 out to 100 keV: with kappa fixed, a large E_0 makes
// the excess a constant eta W / E_0 added to Q below E_0, which can stand in
// for a larger kappa, so E_0 -> 0 need not be preferred. Each row's Delta chi2
// is against Lindhard at the nominal kappa; the best E_0 is found by a golden-
// section search in log E_0. Printed only.
void ScanNominalKappaRollOff(const YieldData &data, const FitConfig &config,
                             const FitOutcome &nominal) {
  const Double_t kappa = GeIonizationModel::NominalKappa();
  const Int_t n = 14;
  const Double_t roll_off_ev[n] = {0,     50,    100,   255,   500,
                                   1000,  2000,  4000,  7000,  10000,
                                   20000, 35000, 50000, 100000};
  std::cout << std::endl
            << "Nominal-kappa roll-off scan, " << config.title << " (kappa "
            << std::setprecision(4) << kappa << " fixed; Lindhard chi2 "
            << std::setprecision(2) << nominal.chi2 << " / " << nominal.ndf
            << ")" << std::endl;
  std::cout << "  E0 [eV]     eta [e-]          chi2     Delta chi2 vs "
               "Lindhard   significance"
            << std::endl;
  for (Int_t i = 0; i < n; i++) {
    FitOutcome fit =
        RunFit(data, config, kTRUE, roll_off_ev[i] / 1000.0, kappa);
    std::cout << "  " << std::setw(7) << std::setprecision(0) << roll_off_ev[i]
              << "   " << std::setprecision(1) << std::setw(6) << fit.eta
              << " +/- " << std::setw(5) << fit.eta_err << "   "
              << std::setprecision(2) << std::setw(8) << fit.chi2 << "   "
              << std::setw(10) << nominal.chi2 - fit.chi2 << "        "
              << std::setw(6) << ScaledSignificance(nominal, fit)
              << (fit.valid ? "" : "  (NOT CONVERGED)") << std::endl;
  }
  // Golden-section search for the best E_0 in log10(E_0 / eV) from 1 to 5.
  const Double_t golden = 0.5 * (TMath::Sqrt(5.0) - 1.0);
  Double_t a = 1.0, b = 5.0;
  Double_t c = b - golden * (b - a), d = a + golden * (b - a);
  Double_t fc =
      RunFit(data, config, kTRUE, TMath::Power(10.0, c) / 1000.0, kappa).chi2;
  Double_t fd =
      RunFit(data, config, kTRUE, TMath::Power(10.0, d) / 1000.0, kappa).chi2;
  for (Int_t k = 0; k < 30; k++) {
    if (fc < fd) {
      b = d;
      d = c;
      fd = fc;
      c = b - golden * (b - a);
      fc = RunFit(data, config, kTRUE, TMath::Power(10.0, c) / 1000.0, kappa)
               .chi2;
    } else {
      a = c;
      c = d;
      fc = fd;
      d = a + golden * (b - a);
      fd = RunFit(data, config, kTRUE, TMath::Power(10.0, d) / 1000.0, kappa)
               .chi2;
    }
  }
  Double_t best_ev = TMath::Power(10.0, 0.5 * (a + b));
  FitOutcome best = RunFit(data, config, kTRUE, best_ev / 1000.0, kappa);
  FitOutcome constant = RunFit(data, config, kTRUE, 0, kappa);
  std::cout << "  best E0 " << std::setprecision(0) << best_ev << " eV: eta "
            << std::setprecision(1) << best.eta << " +/- " << best.eta_err
            << ", chi2 " << std::setprecision(2) << best.chi2 << " / "
            << best.ndf - 1 << " (E0 also fit), against E0 = 0 by "
            << constant.chi2 - best.chi2 << ", against Lindhard by "
            << nominal.chi2 - best.chi2 << std::endl;
}

// The data with every capture-line ionization divided by 1 + bias: what the
// fits see if the measured shift of the 68.75 keV line overstated the
// recoil's tens of eV of ionization by that fraction, a response no
// electron-recoil calibration line tests. The point's errors, including its
// share of the gamma-energy covariance, scale with it. A bias common to every
// nuclear-recoil measurement would only rescale kappa, so only one specific to
// the capture lines matters.
YieldData WithCaptureBias(const YieldData &data, Double_t bias) {
  YieldData biased = data;
  Double_t scale = 1.0 / (1.0 + bias);
  for (size_t i = 0; i < biased.points.size(); i++) {
    YieldPoint &point = biased.points[i];
    if (!point.capture_line)
      continue;
    point.yield *= scale;
    point.error_up *= scale;
    point.error_down *= scale;
    for (size_t c = 0; c < point.couplings.size(); c++)
      point.couplings[c].ionization_kev *= scale;
  }
  return biased;
}

Double_t CaptureBiasSignificance(const YieldData &data, const FitConfig &config,
                                 Double_t bias, FitOutcome &lindhard,
                                 FitOutcome &excess) {
  YieldData biased = WithCaptureBias(data, bias);
  lindhard = RunFit(biased, config, kFALSE);
  excess = RunFit(biased, config, kTRUE);
  return EtaSignificance(excess);
}

// The biases the scan tries, and the significances at which ScanCaptureBias
// finds the bias where the excess-ionization preference falls to each: by
// bisection between the grid points around it, -1 if the grid never reaches
// it.
const Int_t N_CAPTURE_BIAS = 9;
const Double_t CAPTURE_BIAS[N_CAPTURE_BIAS] = {0.0, 0.1, 0.2, 0.3, 0.4,
                                               0.5, 0.7, 1.0, 1.5};
const Int_t N_BREAK_EVEN = 2;
const Double_t BREAK_EVEN_SIGMA[N_BREAK_EVEN] = {2.0, 1.0};

struct CaptureBiasScan {
  Double_t significance[N_CAPTURE_BIAS];
  Double_t break_even[N_BREAK_EVEN];
};

CaptureBiasScan ScanCaptureBias(const YieldData &data,
                                const FitConfig &config) {
  CaptureBiasScan scan;
  std::cout << std::endl
            << "Capture-line bias scan, " << config.title
            << ": capture-line ionizations divided by 1 + b" << std::endl;
  std::cout << "  b      Kavner 2024 Q [%]   kappa     eta* [e-]      "
               "Delta chi2   significance"
            << std::endl;
  Double_t kavner_yield = 0;
  for (size_t i = 0; i < data.points.size(); i++)
    if (data.points[i].dataset == "Kavner 2024 capture")
      kavner_yield = data.points[i].yield;
  for (Int_t i = 0; i < N_CAPTURE_BIAS; i++) {
    FitOutcome lindhard, excess;
    scan.significance[i] = CaptureBiasSignificance(
        data, config, CAPTURE_BIAS[i], lindhard, excess);
    std::cout << "  " << std::setprecision(2) << CAPTURE_BIAS[i] << "   "
              << std::setw(8) << std::setprecision(1)
              << 100.0 * kavner_yield / (1.0 + CAPTURE_BIAS[i])
              << "            " << std::setprecision(4) << excess.kappa << "   "
              << std::setprecision(1) << std::setw(5) << excess.eta << " +/- "
              << std::setw(4) << excess.eta_err << "   " << std::setw(8)
              << std::setprecision(2) << lindhard.chi2 - excess.chi2 << "   "
              << std::setw(8) << scan.significance[i]
              << (lindhard.valid && excess.valid ? "" : "  (NOT CONVERGED)")
              << std::endl;
  }
  for (Int_t l = 0; l < N_BREAK_EVEN; l++) {
    scan.break_even[l] = -1;
    Int_t i = 1;
    while (i < N_CAPTURE_BIAS && scan.significance[i] > BREAK_EVEN_SIGMA[l])
      i++;
    if (i < N_CAPTURE_BIAS && scan.significance[0] > BREAK_EVEN_SIGMA[l]) {
      Double_t low = CAPTURE_BIAS[i - 1], high = CAPTURE_BIAS[i];
      for (Int_t k = 0; k < 12; k++) {
        Double_t middle = 0.5 * (low + high);
        FitOutcome lindhard, excess;
        if (CaptureBiasSignificance(data, config, middle, lindhard, excess) >
            BREAK_EVEN_SIGMA[l])
          low = middle;
        else
          high = middle;
      }
      scan.break_even[l] = 0.5 * (low + high);
    }
    std::cout << "  preference falls to " << std::setprecision(0)
              << BREAK_EVEN_SIGMA[l] << " sigma at b = " << std::setprecision(3)
              << scan.break_even[l] << std::endl;
  }
  return scan;
}

// The dissertation's figure of the roll-off scan: the chi2 rise over E_0 = 0
// against E_0, one curve per data set, with the rises of 1 and 4.
void DrawRollOffFigure(const std::vector<RollOffScan> &scans,
                       const TString &output_name) {
  if (scans.empty())
    return;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  Double_t x_hi = ROLL_OFF_FINE_MAX_EV;
  Double_t y_hi = 0;
  for (size_t s = 0; s < scans.size(); s++)
    for (size_t i = 0; i < scans[s].fine_delta.size(); i++)
      y_hi = TMath::Max(y_hi, scans[s].fine_delta[i]);
  y_hi = 2.0 * TMath::Ceil(1.1 * y_hi / 2.0);
  TH1D *frame = new TH1D("roll_off_frame", "", 100, 0.0, x_hi);
  PlottingUtils::ConfigureHistogram(frame, kBlack,
                                    ";E_{0} [eV];#Delta#chi^{2}");
  frame->SetMinimum(0.0);
  frame->SetMaximum(y_hi);
  frame->Draw("AXIS");

  const Double_t levels[2] = {1.0, 4.0};
  const char *const level_labels[2] = {"#Delta#chi^{2} = 1",
                                       "#Delta#chi^{2} = 4"};
  for (Int_t l = 0; l < 2; l++) {
    TLine *line = new TLine(0.0, levels[l], x_hi, levels[l]);
    line->SetLineColor(kGray + 1);
    line->SetLineStyle(2);
    line->SetLineWidth(PlottingUtils::GetLineWidth());
    line->Draw("SAME");
    TLatex *label =
        new TLatex(0.03 * x_hi, levels[l] + 0.02 * y_hi, level_labels[l]);
    label->SetTextColor(kGray + 2);
    label->SetTextSize(0.045);
    label->SetTextAlign(11);
    label->Draw();
  }

  const Int_t colors[2] = {kBlack, kRed + 1};
  const Int_t styles[2] = {1, 7};
  std::vector<TGraph *> curves;
  for (size_t s = 0; s < scans.size(); s++) {
    TGraph *curve = new TGraph((Int_t)scans[s].fine_ev.size());
    for (size_t i = 0; i < scans[s].fine_ev.size(); i++)
      curve->SetPoint((Int_t)i, scans[s].fine_ev[i], scans[s].fine_delta[i]);
    PlottingUtils::ConfigureGraph(curve, colors[s % 2]);
    curve->SetLineStyle(styles[s % 2]);
    curve->Draw("L SAME");
    curves.push_back(curve);
  }
  PlottingUtils::ScaleFigure(canvas);
  // Placed after ScaleFigure(), which widens the margins but leaves a legend
  // where it is: top left inside the final frame.
  const Double_t legend_left = canvas->GetLeftMargin() + 0.04;
  const Double_t legend_top = 1.0 - canvas->GetTopMargin() - 0.04;
  TLegend *legend = PlottingUtils::AddLegend(legend_left, legend_left + 0.27,
                                             legend_top - 0.16, legend_top);
  for (size_t s = 0; s < curves.size(); s++)
    legend->AddEntry(curves[s], scans[s].label, "l");
  legend->Draw();
  PlottingUtils::SaveFigure(canvas, output_name, "", PlotSaveOptions::kLINEAR);
  delete canvas;
}

void PrintFit(const YieldData &data, const FitConfig &config,
              const FitOutcome &lindhard, const FitOutcome &excess) {
  std::cout << std::endl;
  std::cout << "FIT " << config.key << ": " << config.title << " ("
            << excess.n_points << " points, " << excess.n_fitted_nuisances
            << " nuisance parameters)" << std::endl;
  std::cout << std::fixed;
  std::cout << "  Lindhard:           kappa " << std::setprecision(4)
            << lindhard.kappa << " +/- " << lindhard.kappa_err
            << "                    chi2 " << std::setprecision(1)
            << lindhard.chi2 << " / " << lindhard.ndf << "  p "
            << std::scientific << std::setprecision(1)
            << TMath::Prob(lindhard.chi2, lindhard.ndf) << std::fixed
            << (lindhard.valid ? "" : "  NOT CONVERGED") << std::endl;
  Double_t scale = TMath::Sqrt(excess.chi2 / excess.ndf);
  std::cout << "  Excess ionization:  kappa " << std::setprecision(4)
            << excess.kappa << " +/- " << excess.kappa_err << "  eta* "
            << std::setprecision(2) << excess.eta << " +/- " << excess.eta_err
            << "  chi2 " << std::setprecision(1) << excess.chi2 << " / "
            << excess.ndf << "  p " << std::scientific << std::setprecision(1)
            << TMath::Prob(excess.chi2, excess.ndf) << std::fixed
            << (excess.valid ? "" : "  NOT CONVERGED") << std::endl;
  Double_t delta = lindhard.chi2 - excess.chi2;
  std::cout << "  Delta chi2 " << std::setprecision(1) << delta << " ("
            << TMath::Sqrt(TMath::Max(delta, 0.0))
            << " sigma for one parameter, "
            << ScaledSignificance(lindhard, excess)
            << " with the scale factor); eta* error scaled by "
               "sqrt(chi2/ndf) = "
            << std::setprecision(2) << scale << ": +/- "
            << excess.eta_err * scale << std::endl;
  std::cout << "  chi2 by dataset (Lindhard / excess):";
  for (size_t d = 0; d < excess.dataset_names.size(); d++) {
    Double_t lindhard_chi2 = 0;
    for (size_t e = 0; e < lindhard.dataset_names.size(); e++)
      if (lindhard.dataset_names[e] == excess.dataset_names[d])
        lindhard_chi2 = lindhard.dataset_chi2[e];
    std::cout << (d == 0 ? " " : ", ") << excess.dataset_names[d] << " "
              << std::setprecision(1) << lindhard_chi2 << " / "
              << excess.dataset_chi2[d] << " (" << excess.dataset_points[d]
              << ")";
  }
  if (excess.n_fitted_nuisances > 0) {
    Double_t lindhard_constraints = 0, excess_constraints = 0;
    for (size_t k = 0; k < data.nuisances.size(); k++) {
      if (!excess.fitted[k])
        continue;
      lindhard_constraints += lindhard.pulls[k] * lindhard.pulls[k];
      excess_constraints += excess.pulls[k] * excess.pulls[k];
    }
    std::cout << ", pull constraints " << std::setprecision(1)
              << lindhard_constraints << " / " << excess_constraints;
  }
  std::cout << std::endl;
  if (excess.n_fitted_nuisances > 0) {
    std::cout << "  pulls (Lindhard / excess):";
    Bool_t first = kTRUE;
    for (size_t k = 0; k < data.nuisances.size(); k++) {
      if (!excess.fitted[k])
        continue;
      std::cout << (first ? " " : ", ") << data.nuisances[k] << " "
                << std::setprecision(2) << lindhard.pulls[k] << " / "
                << excess.pulls[k];
      first = kFALSE;
    }
    std::cout << std::endl;
  }
}

void PrintPoints(const YieldData &data) {
  std::cout << "Points (yield and uncorrelated errors in percent; common "
               "effects per unit pull)"
            << std::endl;
  std::cout << std::fixed;
  for (size_t i = 0; i < data.points.size(); i++) {
    const YieldPoint &point = data.points[i];
    std::cout << "POINT " << std::left << std::setw(23) << point.dataset
              << std::right << (point.detector == kHPGe ? " HPGe  " : " GeLi  ")
              << std::setprecision(4) << std::setw(9) << point.recoil_kev
              << " keV  " << std::setprecision(2) << std::setw(6)
              << 100.0 * point.yield << " +" << 100.0 * point.error_up << " -"
              << 100.0 * point.error_down;
    if (point.recoil_error_kev > 0)
      std::cout << "  recoil +/-" << std::setprecision(3)
                << point.recoil_error_kev << " keV";
    for (size_t c = 0; c < point.couplings.size(); c++) {
      const Coupling &coupling = point.couplings[c];
      std::cout << "  [" << data.nuisances[coupling.nuisance];
      if (coupling.recoil_kev != 0)
        std::cout << ": recoil " << std::setprecision(4) << coupling.recoil_kev
                  << " keV";
      if (coupling.ionization_kev != 0)
        std::cout << ": ionization " << std::setprecision(1)
                  << 1000.0 * coupling.ionization_kev << " eV";
      std::cout << "]";
    }
    std::cout << std::endl;
  }
}

struct DatasetStyle {
  const char *dataset;
  const char *label;
  const char *color_hex;
  Int_t marker;
  Double_t marker_size;
};

// Ge(Li) data in open markers, HPGe data in filled ones; a colour of its own
// for every dataset, none in the grey, azure and red of the curves.
const Int_t N_STYLES = 12;
const DatasetStyle STYLES[N_STYLES] = {
    {"Chasman 1965", "Chasman 1965, Ge(Li)", "#ff7f0e", 24, 1.0},
    {"Sattler 1966", "Sattler 1966, Ge(Li)", "#2ca02c", 26, 1.0},
    {"Chasman 1967", "Chasman 1967, Ge(Li)", "#9467bd", 25, 1.0},
    {"Chasman 1968", "Chasman 1968, Ge(Li)", "#e377c2", 32, 1.0},
    {"Jones 1971", "Jones 1971, Ge(Li)", "#17becf", 27, 1.3},
    {"Jones 1975", "Jones 1975 (n,#gamma), Ge(Li)", "#bcbd22", 30, 1.6},
    {"Baudis 1998", "Baudis 1998, HPGe", "#1f3a93", 20, 1.0},
    {"CoGeNT", "Barbeau 2007, HPGe", "#8c564b", 21, 1.0},
    {"Collar 2021 FeF", "Collar 2021 Fe filter, HPGe", "#d4a017", 22, 1.2},
    {"Collar 2021 capture", "Collar 2021 (n,#gamma), HPGe", "#6b0f1a", 33, 1.6},
    {"Bonhomme 2022", "Bonhomme 2022, HPGe", "#00695c", 23, 1.2},
    {"Kavner 2024 capture", "Kavner 2024 (n,#gamma), HPGe", "#000000", 29,
     1.9}};

// One graph per dataset among the selected points, in STYLES' order, with
// their legend labels, and the axis ranges that hold them.
std::vector<TGraphAsymmErrors *>
DatasetGraphs(const YieldData &data,
              const std::vector<const YieldPoint *> &selected,
              std::vector<TString> &labels, Double_t &x_lo, Double_t &x_hi,
              Double_t &y_lo, Double_t &y_hi) {
  std::vector<TGraphAsymmErrors *> graphs;
  x_lo = 1e9;
  x_hi = 0;
  y_lo = 1e9;
  y_hi = 0;
  for (Int_t s = 0; s < N_STYLES; s++) {
    TString dataset = STYLES[s].dataset;
    Bool_t in_selection = kFALSE;
    for (size_t i = 0; i < selected.size(); i++)
      if (selected[i]->dataset == dataset)
        in_selection = kTRUE;
    if (!in_selection)
      continue;
    TGraphAsymmErrors *graph = new TGraphAsymmErrors();
    for (size_t i = 0; i < data.points.size(); i++) {
      const YieldPoint &point = data.points[i];
      if (point.dataset != dataset)
        continue;
      Int_t n = graph->GetN();
      graph->SetPoint(n, point.recoil_kev, 100.0 * point.yield);
      graph->SetPointError(n, 0, 0, 100.0 * point.error_down,
                           100.0 * point.error_up);
      x_lo = TMath::Min(x_lo, point.recoil_kev);
      x_hi = TMath::Max(x_hi, point.recoil_kev);
      y_lo = TMath::Min(y_lo, 100.0 * (point.yield - point.error_down));
      y_hi = TMath::Max(y_hi, 100.0 * (point.yield + point.error_up));
    }
    Int_t color = TColor::GetColor(STYLES[s].color_hex);
    graph->SetMarkerStyle(STYLES[s].marker);
    graph->SetMarkerSize(STYLES[s].marker_size);
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetLineWidth(PlottingUtils::GetLineWidth());
    graphs.push_back(graph);
    labels.push_back(STYLES[s].label);
  }
  x_lo = 0.7 * x_lo;
  x_hi = 1.4 * x_hi;
  y_lo = TMath::Max(0.0, 5.0 * TMath::Floor((y_lo - 2.0) / 5.0));
  y_hi = 5.0 * TMath::Ceil((y_hi + 0.08 * (y_hi - y_lo)) / 5.0);
  return graphs;
}

// A model curve on a logarithmic grid, yield in percent.
TGraph *YieldCurve(Double_t kappa, Double_t eta, Double_t x_lo, Double_t x_hi,
                   Int_t color) {
  const Int_t n = 400;
  TGraph *curve = new TGraph(n);
  for (Int_t i = 0; i < n; i++) {
    Double_t recoil_kev =
        x_lo * TMath::Power(x_hi / x_lo, (Double_t)i / (n - 1));
    curve->SetPoint(i, recoil_kev,
                    100.0 * IonizationKeV(recoil_kev, kappa, eta) / recoil_kev);
  }
  curve->SetLineColor(color);
  curve->SetLineWidth(PlottingUtils::GetLineWidth());
  return curve;
}

TGraph *PullGraph(const std::vector<const YieldPoint *> &points,
                  const YieldChi2 &chi2, const FitOutcome &outcome) {
  TGraph *pulls = new TGraph();
  for (size_t i = 0; i < points.size(); i++)
    pulls->SetPoint(pulls->GetN(), points[i]->recoil_kev,
                    chi2.PointPull(*points[i], &outcome.best[0]));
  return pulls;
}

// The data of one fit configuration, the theoretical Lindhard curve, both
// fits, and the pulls of both fits beneath.
void DrawYieldFigure(const YieldData &data, const FitConfig &config,
                     const FitOutcome &lindhard, const FitOutcome &excess,
                     const TString &output_name) {
  std::vector<const YieldPoint *> fitted;
  for (size_t i = 0; i < data.points.size(); i++)
    if (Selected(data.points[i], config))
      fitted.push_back(&data.points[i]);

  std::vector<TString> labels;
  Double_t x_lo = 0, x_hi = 0, y_lo = 0, y_hi = 0;
  std::vector<TGraphAsymmErrors *> graphs =
      DatasetGraphs(data, fitted, labels, x_lo, x_hi, y_lo, y_hi);

  TGraph *theory = YieldCurve(0.157, 0, x_lo, x_hi, kGray + 2);
  TGraph *lindhard_curve =
      YieldCurve(lindhard.kappa, 0, x_lo, x_hi, kAzure + 2);
  TGraph *excess_curve =
      YieldCurve(excess.kappa, excess.eta, x_lo, x_hi, kRed + 1);
  // Legend rows: the datasets, then each curve with its numbers on rows of
  // their own beneath it, so the legend is no wider than the dataset names.
  std::vector<TObject *> row_objects;
  std::vector<TString> row_options;
  for (size_t g = 0; g < graphs.size(); g++) {
    row_objects.push_back(graphs[g]);
    row_options.push_back("pe");
  }
  labels.push_back("Lindhard, #kappa = 0.157");
  row_objects.push_back(theory);
  row_options.push_back("l");
  labels.push_back("Lindhard fit");
  row_objects.push_back(lindhard_curve);
  row_options.push_back("l");
  labels.push_back(Form("#kappa = %.4f, #chi^{2}/ndf = %.3f", lindhard.kappa,
                        lindhard.chi2 / lindhard.ndf));
  row_objects.push_back(nullptr);
  row_options.push_back("");
  labels.push_back("Excess-ionization fit");
  row_objects.push_back(excess_curve);
  row_options.push_back("l");
  labels.push_back(Form("#kappa = %.4f, #eta* = %.1f #pm %.1f", excess.kappa,
                        excess.eta, excess.eta_err));
  row_objects.push_back(nullptr);
  row_options.push_back("");
  labels.push_back(Form("#chi^{2}/ndf = %.3f", excess.chi2 / excess.ndf));
  row_objects.push_back(nullptr);
  row_options.push_back("");

  const Int_t plot_h = 800, panel_h = 300;
  TPad *plot = nullptr, *legend_pad = nullptr;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvasWithSideLegend(
      plot, legend_pad, (Int_t)PlottingUtils::LegendWidthPx(labels),
      plot_h + panel_h, kFALSE, YIELD_PLOT_WIDTH_PX);
  TPad *upper = nullptr, *lower = nullptr;
  PlottingUtils::SplitPadForPanel(plot, panel_h, upper, lower);
  upper->cd();
  upper->SetLogx();
  TH1D *frame = new TH1D("yield_frame_" + config.key, "", 1000, x_lo, x_hi);
  frame->SetDirectory(nullptr);
  frame->SetStats(kFALSE);
  PlottingUtils::ConfigureHistogram(
      frame, kBlack, ";Nuclear recoil energy [keV];Quenching factor [%]");
  frame->SetMinimum(y_lo);
  frame->SetMaximum(y_hi);
  frame->GetXaxis()->SetLabelSize(0);
  frame->GetXaxis()->SetTitleSize(0);
  frame->Draw("AXIS");
  theory->Draw("L SAME");
  lindhard_curve->Draw("L SAME");
  excess_curve->Draw("L SAME");
  for (size_t g = 0; g < graphs.size(); g++)
    graphs[g]->Draw("P SAME");

  TLegend *legend =
      PlottingUtils::AddSideLegend(plot, legend_pad, (Int_t)labels.size());
  for (size_t r = 0; r < labels.size(); r++)
    legend->AddEntry(row_objects[r], labels[r], row_options[r]);

  lower->cd();
  lower->SetLogx();
  std::vector<const YieldPoint *> selected = fitted;
  YieldChi2 chi2(selected, (Int_t)data.nuisances.size(),
                 data.covariance_nuisance, config.correlated);
  TGraph *excess_pulls = PullGraph(selected, chi2, excess);
  TGraph *lindhard_pulls = PullGraph(selected, chi2, lindhard);
  TH1D *pull_frame = FigureStyle::DrawPullPanel(excess_pulls, x_lo, x_hi,
                                                "Nuclear recoil energy [keV]");
  pull_frame->GetXaxis()->SetNoExponent();
  excess_pulls->SetMarkerColor(kRed + 1);
  excess_pulls->SetLineColor(kRed + 1);
  lindhard_pulls->SetMarkerStyle(24);
  lindhard_pulls->SetMarkerSize(0.8);
  lindhard_pulls->SetMarkerColor(kAzure + 2);
  lindhard_pulls->Draw("P SAME");
  excess_pulls->Draw("P SAME");
  PlottingUtils::ScaleFigure(plot);
  // Room between the last x label and the legend, the same in both pads.
  upper->SetRightMargin(upper->GetRightMargin() + 0.03);
  lower->SetRightMargin(lower->GetRightMargin() + 0.03);
  FigureStyle::FitTitleToLabels(lower, pull_frame,
                                FigureStyle::PullPanelLabels());
  std::vector<TString> yield_labels;
  yield_labels.push_back(Form("%.0f", y_hi));
  FigureStyle::FitTitleToLabels(upper, frame, yield_labels);
  PlottingUtils::SaveFigure(canvas, output_name, "", PlotSaveOptions::kLINEAR);

  for (size_t i = 0; i < selected.size(); i++) {
    Double_t pull = excess_pulls->GetPointY((Int_t)i);
    if (TMath::Abs(pull) > 5.5)
      std::cout << "  off the pull panel (excess fit): " << selected[i]->dataset
                << " " << selected[i]->recoil_kev << " keV, pull "
                << std::setprecision(1) << pull << std::endl;
  }
}

// A capture-line point as its paper published it.
void SetPublished(YieldPoint &point, Double_t ionization_kev,
                  Double_t ionization_err_kev, Double_t recoil_kev) {
  point.recoil_kev = recoil_kev;
  point.yield = ionization_kev / recoil_kev;
  point.error_up = ionization_err_kev / recoil_kev;
  point.error_down = point.error_up;
}

// The measurements alone with Lindhard's prediction (kappa = 0.157), for
// introducing them before this work: the points of one fit configuration,
// the capture-line points as published, no fits, no pulls.
void DrawYieldDataFigure(const YieldData &data, const FitConfig &config,
                         const TString &output_name) {
  using namespace GeYieldData;
  YieldData published = data;
  for (size_t i = 0; i < published.points.size(); i++) {
    YieldPoint &point = published.points[i];
    if (point.dataset == "Jones 1975")
      SetPublished(point, JONES1975_PUBLISHED_IONIZATION_KEV,
                   JONES1975_PUBLISHED_IONIZATION_ERR_KEV,
                   JONES1975_PUBLISHED_RECOIL_KEV);
    if (point.dataset == "Collar 2021 capture")
      SetPublished(point, COLLAR2021_PUBLISHED_IONIZATION_KEV,
                   COLLAR2021_PUBLISHED_IONIZATION_ERR_KEV,
                   COLLAR2021_PUBLISHED_RECOIL_KEV);
    if (point.dataset == "Kavner 2024 capture")
      SetPublished(point, KAVNER2024_PUBLISHED_IONIZATION_KEV,
                   KAVNER2024_PUBLISHED_IONIZATION_ERR_KEV,
                   KAVNER2024_PUBLISHED_RECOIL_KEV);
  }
  std::vector<const YieldPoint *> selected;
  for (size_t i = 0; i < published.points.size(); i++)
    if (Selected(published.points[i], config))
      selected.push_back(&published.points[i]);
  std::vector<TString> labels;
  Double_t x_lo = 0, x_hi = 0, y_lo = 0, y_hi = 0;
  std::vector<TGraphAsymmErrors *> graphs =
      DatasetGraphs(published, selected, labels, x_lo, x_hi, y_lo, y_hi);
  TGraph *theory = YieldCurve(0.157, 0, x_lo, x_hi, kGray + 2);
  labels.push_back("Lindhard theory, #kappa = 0.157");

  TPad *plot = nullptr, *legend_pad = nullptr;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvasWithSideLegend(
      plot, legend_pad, (Int_t)PlottingUtils::LegendWidthPx(labels), 800,
      kFALSE, YIELD_PLOT_WIDTH_PX);
  plot->cd();
  plot->SetLogx();
  TH1D *frame =
      new TH1D("yield_data_frame_" + config.key, "", 1000, x_lo, x_hi);
  frame->SetDirectory(nullptr);
  frame->SetStats(kFALSE);
  PlottingUtils::ConfigureHistogram(
      frame, kBlack, ";Nuclear recoil energy [keV];Quenching factor [%]");
  frame->SetMinimum(y_lo);
  frame->SetMaximum(y_hi);
  frame->GetXaxis()->SetNoExponent();
  frame->Draw("AXIS");
  theory->Draw("L SAME");
  for (size_t g = 0; g < graphs.size(); g++)
    graphs[g]->Draw("P SAME");
  TLegend *legend =
      PlottingUtils::AddSideLegend(plot, legend_pad, (Int_t)labels.size());
  for (size_t g = 0; g < graphs.size(); g++)
    legend->AddEntry(graphs[g], labels[g], "pe");
  legend->AddEntry(theory, labels.back(), "l");
  PlottingUtils::ScaleFigure(plot);
  // Room between the last x label and the legend.
  plot->SetRightMargin(plot->GetRightMargin() + 0.03);
  std::vector<TString> yield_labels;
  yield_labels.push_back(Form("%.0f", y_hi));
  FigureStyle::FitTitleToLabels(plot, frame, yield_labels);
  PlottingUtils::SaveFigure(canvas, output_name, "", PlotSaveOptions::kLINEAR);
}

// One data set's correlated fits of the three nested models: Lindhard with
// the nominal kappa, Lindhard with kappa free, and excess ionization.
struct TableSet {
  TString label;
  FitOutcome nominal;
  FitOutcome lindhard;
  FitOutcome excess;
};

TableSet MakeTableSet(const TString &label, const FitOutcome &nominal,
                      const FitOutcome &lindhard, const FitOutcome &excess) {
  TableSet set;
  set.label = label;
  set.nominal = nominal;
  set.lindhard = lindhard;
  set.excess = excess;
  return set;
}

// The dissertation's table of the correlated fits: one row per model, nested
// in order, and one column group per data set.
void WriteTable(const TString &path, const std::vector<TableSet> &sets) {
  std::ofstream out(path.Data());
  if (!out) {
    std::cerr << "ERROR: cannot write " << path << std::endl;
    return;
  }
  out << "% Written by UM-ANSG 73Ge/evaluation/ModifiedLindhard.cpp; edit "
         "that, not this file."
      << std::endl;
  out << "% For the caption: rows are the models, each containing the one "
         "above with one more free parameter: Lindhard with kappa fixed at "
         "Lindhard's 0.133 Z^(2/3) A^(-1/2) = "
      << Form("%.4f", GeIonizationModel::NominalKappa())
      << ", Lindhard with kappa free, and the excess-ionization model, kappa "
         "and eta* (electrons, W = 2.96 eV). N is the number of points. "
         "The significance is the row's added parameter (kappa, or eta*) "
         "minus its value in the row above (0.1573, or 0), over its fitted "
         "uncertainty times S = sqrt(chi2/ndf) of the row's own fit when "
         "above 1 (PDG scale factor). Each source's common uncertainties are shared nuisance "
         "parameters, the 68.75 keV gamma energy a covariance; Collar 2021's "
         "iron-filter calibration intercept is taken at its full 49 eV. "
         "Sattler 1966 is not fit (end points read by inspection)."
      << std::endl;
  out << "\\small" << std::endl;
  out << "\\setlength{\\tabcolsep}{4pt}" << std::endl;
  out << "\\begin{tabular}{@{}lcccc@{}}" << std::endl;
  out << "\\toprule" << std::endl;
  out << "Model & $\\kappa$ & $\\eta^\\star$ & $\\chi^2/\\mathrm{ndf}$ & "
         "Significance \\\\"
      << std::endl;
  for (size_t s = 0; s < sets.size(); s++) {
    const TableSet &set = sets[s];
    out << "\\midrule" << std::endl;
    out << "\\multicolumn{5}{@{}l}{\\textit{" << set.label
        << "} ($N = " << set.excess.n_points << "$)} \\\\" << std::endl;
    out << Form("\\quad Lindhard, nominal $\\kappa$ & %.4f & --- & %.3f & "
                "--- \\\\",
                set.nominal.kappa, set.nominal.chi2 / set.nominal.ndf)
        << std::endl;
    out << Form("\\quad Lindhard & $%.4f \\pm %.4f$ & --- & %.3f & ",
                set.lindhard.kappa, set.lindhard.kappa_err,
                set.lindhard.chi2 / set.lindhard.ndf)
        << Form("%.1f$\\sigma$", KappaSignificance(set.lindhard)) << " \\\\"
        << std::endl;
    out << Form("\\quad Excess ionization & $%.4f \\pm %.4f$ & $%.1f \\pm "
                "%.1f$ & %.3f & ",
                set.excess.kappa, set.excess.kappa_err, set.excess.eta,
                set.excess.eta_err, set.excess.chi2 / set.excess.ndf)
        << Form("%.1f$\\sigma$", EtaSignificance(set.excess)) << " \\\\"
        << std::endl;
  }
  out << "\\bottomrule" << std::endl;
  out << "\\end{tabular}" << std::endl;
  std::cout << "Wrote " << path << std::endl;
}

Bool_t ReadResult(const TString &path,
                  std::map<std::string, Double_t> &values) {
  std::ifstream in(path.Data());
  if (!in) {
    std::cerr << "ERROR: cannot read " << path << std::endl;
    return kFALSE;
  }
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream fields(line);
    std::string key;
    Double_t value = 0;
    if (fields >> key >> value)
      values[key] = value;
  }
  return kTRUE;
}

// The quenching factor measurements, with the capture-line points built on the
// recommended gamma-ray energy and the capture recoil energy.
Bool_t LoadYieldData(const TString &project_root, YieldData &data,
                     GammaReference &gamma) {
  std::map<std::string, Double_t> recommended, recoil;
  if (!ReadResult(project_root + "/results/recommended_value.result",
                  recommended) ||
      !ReadResult(project_root + "/results/recoil_energy.result", recoil))
    return kFALSE;

  gamma.energy_kev = recommended["mean"];
  gamma.error_kev = recommended["mean_err"];
  gamma.jk_shift_kev = recommended["jk_shift"];
  gamma.recoil_kev = recoil["mean_total_recoil"] / 1000.0;
  gamma.nuisance = AddNuisance(data, "68.75 keV gamma energy (covariance)");
  data.covariance_nuisance = gamma.nuisance;
  std::cout << std::fixed << std::setprecision(6) << "Gamma "
            << gamma.energy_kev << " +/- " << gamma.error_kev
            << " keV, Jones and Kraner shift " << gamma.jk_shift_kev
            << " keV, capture recoil " << gamma.recoil_kev << " keV"
            << std::endl;

  using namespace GeYieldData;
  AddYieldTable(data, "Chasman 1965", kGeLi, CHASMAN1965, CHASMAN1965_N);
  AddYieldTable(data, "Sattler 1966", kGeLi, SATTLER1966, SATTLER1966_N);
  AddChasman1967(data);
  AddChasman1968(data);
  AddJones1971(data, gamma);
  AddCaptureLine(data, "Jones 1975", kGeLi, JONES1975_GAMMA_PLUS_RECOIL_KEV,
                 JONES1975_GAMMA_PLUS_RECOIL_ERR_KEV, kTRUE, gamma);
  AddBaudis1998(data);
  AddCoGeNT(data);
  AddCollar2021IronFilter(data);
  AddCaptureLine(data, "Collar 2021 capture", kHPGe,
                 COLLAR2021_GAMMA_PLUS_RECOIL_KEV,
                 COLLAR2021_GAMMA_PLUS_RECOIL_ERR_KEV, kTRUE, gamma);
  AddBonhomme2022(data);
  AddCaptureLine(data, "Kavner 2024 capture", kHPGe,
                 KAVNER2024_GAMMA_PLUS_RECOIL_KEV,
                 KAVNER2024_GAMMA_PLUS_RECOIL_ERR_KEV, kFALSE, gamma);
  return kTRUE;
}

// The datasets the fits use; Sattler 1966 is loaded but not fit.
std::vector<TString> NominalDatasets() {
  std::vector<TString> nominal;
  nominal.push_back("Chasman 1965");
  nominal.push_back("Chasman 1967");
  nominal.push_back("Chasman 1968");
  nominal.push_back("Jones 1971");
  nominal.push_back("Jones 1975");
  nominal.push_back("Baudis 1998");
  nominal.push_back("CoGeNT");
  nominal.push_back("Collar 2021 FeF");
  nominal.push_back("Collar 2021 capture");
  nominal.push_back("Bonhomme 2022");
  nominal.push_back("Kavner 2024 capture");
  return nominal;
}

// The roll-off factor 1 - exp(-E_nr / E_0) of the excess-ionization model, for
// a few E_0, with the recoil energy of every fitted point marked above the
// curves. The factor departs from 1 only below a few E_0, where the only
// measurements are the capture-line points.
const Int_t N_ROLL_OFF_FACTOR_E0 = 4;
const Double_t ROLL_OFF_FACTOR_E0_EV[N_ROLL_OFF_FACTOR_E0] = {50.0, 100.0,
                                                              250.0, 500.0};

void DrawRollOffFactorFigure(const YieldData &data,
                             const std::vector<TString> &datasets,
                             const TString &output_name) {
  FitConfig all;
  all.datasets = datasets;
  all.hpge_only = kFALSE;
  all.correlated = kTRUE;

  Double_t max_recoil_kev = 0;
  for (size_t i = 0; i < data.points.size(); i++)
    if (Selected(data.points[i], all))
      max_recoil_kev = TMath::Max(max_recoil_kev, data.points[i].recoil_kev);
  const Double_t x_lo_kev = 0.01;
  const Double_t x_hi_kev = 2.0 * max_recoil_kev;
  const Double_t tick_lo = 1.06;
  const Double_t tick_hi = 1.14;

  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  canvas->SetLogx();
  TH1D *frame = new TH1D("roll_off_factor_frame", "", 100, x_lo_kev, x_hi_kev);
  PlottingUtils::ConfigureHistogram(
      frame, kBlack,
      ";Nuclear recoil energy [keV];1 #minus e^{#minus E_{nr}/E_{0}}");
  frame->SetMinimum(0.0);
  frame->SetMaximum(1.3);
  frame->Draw("AXIS");

  std::vector<Int_t> colors = PlottingUtils::GetDefaultColors();
  std::vector<TGraph *> curves;
  const Int_t n_samples = 400;
  for (Int_t c = 0; c < N_ROLL_OFF_FACTOR_E0; c++) {
    TGraph *curve = new TGraph(n_samples);
    for (Int_t i = 0; i < n_samples; i++) {
      Double_t recoil_kev =
          x_lo_kev *
          TMath::Power(x_hi_kev / x_lo_kev, (Double_t)i / (n_samples - 1));
      Double_t e0_kev = ROLL_OFF_FACTOR_E0_EV[c] / 1000.0;
      curve->SetPoint(i, recoil_kev, 1.0 - TMath::Exp(-recoil_kev / e0_kev));
    }
    // Offset by one so no curve shares the capture-line red.
    PlottingUtils::ConfigureGraph(curve, colors[(c + 1) % colors.size()]);
    curve->Draw("L SAME");
    curves.push_back(curve);
  }

  // The ticks are two graphs of vertical bars (capture line, everything else),
  // labelled in place rather than in the legend.
  TGraphErrors *other_ticks = new TGraphErrors();
  TGraphErrors *capture_ticks = new TGraphErrors();
  const Double_t tick_mid = 0.5 * (tick_lo + tick_hi);
  const Double_t tick_half = 0.5 * (tick_hi - tick_lo);
  Double_t capture_kev = 0;
  Double_t other_lo_kev = x_hi_kev;
  Double_t other_hi_kev = 0;
  for (size_t i = 0; i < data.points.size(); i++) {
    const YieldPoint &point = data.points[i];
    if (!Selected(point, all))
      continue;
    TGraphErrors *ticks = point.capture_line ? capture_ticks : other_ticks;
    Int_t n = ticks->GetN();
    ticks->SetPoint(n, point.recoil_kev, tick_mid);
    ticks->SetPointError(n, 0.0, tick_half);
    if (point.capture_line) {
      capture_kev = point.recoil_kev;
    } else {
      other_lo_kev = TMath::Min(other_lo_kev, point.recoil_kev);
      other_hi_kev = TMath::Max(other_hi_kev, point.recoil_kev);
    }
  }
  TGraphErrors *tick_graphs[2] = {other_ticks, capture_ticks};
  const Int_t tick_colors[2] = {kGray + 2, kRed + 1};
  for (Int_t t = 0; t < 2; t++) {
    tick_graphs[t]->SetLineColor(tick_colors[t]);
    tick_graphs[t]->SetLineWidth(PlottingUtils::GetLineWidth());
    tick_graphs[t]->SetMarkerSize(0);
    tick_graphs[t]->Draw("PZ SAME");
  }
  TLatex *capture_label =
      new TLatex(0.85 * capture_kev, tick_mid, "Capture line");
  TLatex *other_label = new TLatex(TMath::Sqrt(other_lo_kev * other_hi_kev),
                                   tick_hi + 0.02, "Other fitted measurements");
  capture_label->SetTextAlign(32);
  other_label->SetTextAlign(21);
  TLatex *tick_labels[2] = {other_label, capture_label};
  for (Int_t t = 0; t < 2; t++) {
    tick_labels[t]->SetTextFont(43);
    tick_labels[t]->SetTextSize(30);
    tick_labels[t]->SetTextColor(tick_colors[t]);
    tick_labels[t]->Draw();
  }

  PlottingUtils::ScaleFigure(canvas);
  // After ScaleFigure(), which widens the margins but leaves a legend where it
  // is: bottom right inside the final frame, where every curve is near 1.
  const Double_t legend_right = 1.0 - canvas->GetRightMargin() - 0.04;
  const Double_t legend_bottom = canvas->GetBottomMargin() + 0.06;
  TLegend *legend = PlottingUtils::AddLegend(
      legend_right - 0.36, legend_right, legend_bottom, legend_bottom + 0.28);
  for (Int_t c = 0; c < N_ROLL_OFF_FACTOR_E0; c++)
    legend->AddEntry(curves[c],
                     Form("E_{0} = %.0f eV", ROLL_OFF_FACTOR_E0_EV[c]), "l");
  legend->Draw();
  PlottingUtils::SaveFigure(canvas, output_name, "", PlotSaveOptions::kLINEAR);
  delete canvas;
}

} // namespace

void ModifiedLindhard() {
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                project_root + "/plots/evaluation",
                                project_root + "/root_files");
  YieldData data;
  GammaReference gamma;
  if (!LoadYieldData(project_root, data, gamma))
    return;
  PrintPoints(data);

  std::vector<TString> nominal = NominalDatasets();

  std::vector<FitConfig> configs;
  FitConfig config;
  config.key = "all";
  config.title = "all data, correlated";
  config.datasets = nominal;
  config.hpge_only = kFALSE;
  config.correlated = kTRUE;
  configs.push_back(config);
  config.key = "hpge";
  config.title = "HPGe data, correlated";
  config.hpge_only = kTRUE;
  configs.push_back(config);
  config.key = "all_uncorrelated";
  config.title = "all data, every error uncorrelated";
  config.hpge_only = kFALSE;
  config.correlated = kFALSE;
  configs.push_back(config);
  config.key = "hpge_uncorrelated";
  config.title = "HPGe data, every error uncorrelated";
  config.hpge_only = kTRUE;
  configs.push_back(config);
  FitConfig published = configs[0];
  published.datasets.push_back("Sattler 1966");

  const TString result_path =
      project_root + "/results/modified_lindhard.result";
  std::ofstream result(result_path.Data());
  result << "# ModifiedLindhard.cpp: Lindhard at the nominal kappa (h00), "
            "Lindhard (h0) and excess-ionization (h1) fits of the Ge "
            "quenching factor; eta* in electrons"
         << std::endl;
  std::vector<TableSet> table_sets;
  std::vector<RollOffScan> roll_off_scans;
  for (size_t f = 0; f < configs.size(); f++) {
    FitOutcome lindhard = RunFit(data, configs[f], kFALSE);
    FitOutcome excess = RunFit(data, configs[f], kTRUE);
    PrintFit(data, configs[f], lindhard, excess);
    // The nominal-kappa fit has free parameters only in the nuisances, so
    // only the correlated fits run it.
    FitOutcome nominal;
    if (configs[f].correlated) {
      nominal = RunFit(data, configs[f], kFALSE, 0,
                       GeIonizationModel::NominalKappa());
      std::cout << "  Lindhard, nominal kappa "
                << GeIonizationModel::NominalKappa() << ": chi2 "
                << nominal.chi2 << " / " << nominal.ndf
                << (nominal.valid ? "" : " (NOT CONVERGED)")
                << "; kappa free improves chi2 by "
                << nominal.chi2 - lindhard.chi2 << " ("
                << ScaledSignificance(nominal, lindhard)
                << " sigma with the scale factor)" << std::endl;
    }
    const TString &key = configs[f].key;
    if (key == "all") {
      DrawYieldFigure(data, configs[f], lindhard, excess, "ge_yield_fit_all");
      DrawYieldDataFigure(data, published, "ge_yield_data");
    }
    if (key == "hpge")
      DrawYieldFigure(data, configs[f], lindhard, excess, "ge_yield_fit_hpge");
    RollOffScan roll_off;
    CaptureBiasScan capture_bias;
    if (configs[f].correlated) {
      TString row_label = configs[f].hpge_only ? "HPGe data" : "All data";
      table_sets.push_back(MakeTableSet(row_label, nominal, lindhard, excess));
      roll_off = ScanRollOff(data, configs[f], row_label, gamma.recoil_kev);
      roll_off_scans.push_back(roll_off);
      capture_bias = ScanCaptureBias(data, configs[f]);
      ScanNominalKappaRollOff(data, configs[f], nominal);
    }
    result << std::fixed << std::setprecision(5);
    result << key << "_points " << excess.n_points << std::endl;
    if (configs[f].correlated) {
      result << key << "_h00_kappa_fixed " << nominal.kappa << std::endl;
      result << std::setprecision(2);
      result << key << "_h00_chi2 " << nominal.chi2 << std::endl;
      result << key << "_h00_ndf " << nominal.ndf << std::endl;
      result << key << "_h00_significance_scaled "
             << ScaledSignificance(nominal, lindhard) << std::endl;
      result << std::setprecision(0);
      for (Int_t l = 0; l < N_ROLL_OFF_LIMITS; l++)
        result << key << "_e0_limit_" << ROLL_OFF_LIMIT_SIGMA[l] << "sigma_ev "
               << roll_off.limit_ev[l] << std::endl;
      for (Int_t l = 0; l < N_BREAK_EVEN; l++)
        result << key << "_capture_bias_" << std::setprecision(0)
               << BREAK_EVEN_SIGMA[l] << "sigma " << std::setprecision(3)
               << capture_bias.break_even[l] << std::endl;
      // Each break-even bias as the shift of each capture line's sum peak:
      // the ionization overstated by b / (1 + b) of itself, eV.
      result << std::setprecision(1);
      for (Int_t l = 0; l < N_BREAK_EVEN; l++) {
        Double_t b = capture_bias.break_even[l];
        if (b < 0)
          continue;
        for (size_t i = 0; i < data.points.size(); i++) {
          const YieldPoint &point = data.points[i];
          if (!point.capture_line || !Selected(point, configs[f]))
            continue;
          TString name = point.dataset;
          name.ReplaceAll(" ", "_");
          name.ToLower();
          Double_t ionization_ev = 1000.0 * point.yield * point.recoil_kev;
          result << key << "_capture_bias_" << std::setprecision(0)
                 << BREAK_EVEN_SIGMA[l] << "sigma_shift_ev_" << name << " "
                 << std::setprecision(1) << ionization_ev * b / (1.0 + b)
                 << std::endl;
        }
      }
      result << std::setprecision(5);
    }
    result << key << "_h0_kappa " << lindhard.kappa << std::endl;
    result << key << "_h0_kappa_err " << lindhard.kappa_err << std::endl;
    result << key << "_h1_kappa " << excess.kappa << std::endl;
    result << key << "_h1_kappa_err " << excess.kappa_err << std::endl;
    result << std::setprecision(3);
    result << key << "_h1_eta " << excess.eta << std::endl;
    result << key << "_h1_eta_err " << excess.eta_err << std::endl;
    result << std::setprecision(2);
    result << key << "_h0_chi2 " << lindhard.chi2 << std::endl;
    result << key << "_h1_chi2 " << excess.chi2 << std::endl;
    result << key << "_h1_ndf " << excess.ndf << std::endl;
    result << key << "_significance "
           << TMath::Sqrt(TMath::Max(lindhard.chi2 - excess.chi2, 0.0))
           << std::endl;
    result << key << "_significance_scaled "
           << ScaledSignificance(lindhard, excess) << std::endl;
    // The dissertation's significances: each added parameter over its
    // S-widened uncertainty.
    result << key << "_h0_kappa_sigma " << KappaSignificance(lindhard)
           << std::endl;
    result << key << "_h1_eta_sigma " << EtaSignificance(excess) << std::endl;
  }
  std::cout << std::endl;
  std::cout << "Wrote " << result_path << std::endl;
  WriteTable(TString(gSystem->HomeDirectory()) +
                 "/Dissertation/chapters/chapter_ge_recoils/figures/"
                 "ge_yield_fit_table.tex",
             table_sets);
  DrawRollOffFigure(roll_off_scans, "ge_roll_off");
}

// The roll-off factor figure alone, without rerunning the fits.
void RollOffFactor() {
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                project_root + "/plots/evaluation",
                                project_root + "/root_files");
  YieldData data;
  GammaReference gamma;
  if (!LoadYieldData(project_root, data, gamma))
    return;
  DrawRollOffFactorFigure(data, NominalDatasets(), "ge_roll_off_factor");
}
