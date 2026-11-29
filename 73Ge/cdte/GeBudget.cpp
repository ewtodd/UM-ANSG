// The CdTe Ge energy and its budget. The Ge beam runs are split into cells,
// one day in one rise-time slice (CdTeAnalysis.hpp). In each cell the in-run
// fit, made together with the same day's no-Ge Pb runs in that slice as the
// CZT's signal runs are fitted with their background runs (FitInRun),
// gives the positions of Ge and the Pb K-alpha lines, and Ge is read on
// that day's source-run scale (Am-241 and Ba-133), carried to the beam runs
// by the Pb K-alpha gain (GainTransfer). The cells up to BUDGET_MAX_RISE_NS
// are combined in a weighted mean, their statistical errors as weights. Each
// systematic is the shift of that mean, with the nominal weights, when one
// choice changes:
//   statistics  the weighted mean's error, scaled by sqrt(chi2/ndf) of the
//               cells (when they scatter more than their errors);
//   calibration the source runs' Am and Ba positions by their fit errors
//               (each cell has its own source runs: its day, its slice);
//   lineshape   Ge's width fitted on its own rather than shared (Ge's rise
//               distribution, so its mix of widths, is its own). With its
//               tails free as well Ge takes over the escape lines beside it,
//               so that is printed as a check;
//   escapes     held, as the CZT's, at their measured fraction of the
//               capture line (CdTeAnalysis.hpp, CD_KB_ESCAPE_FRACTION): that
//               fraction varied by its error and taken per slice, the Te
//               Ka/Cd Kb tie varied by its error and taken per slice, and the
//               escapes at the capture line's width instead of the
//               photopeaks' (the width alternative of the CZT's escape
//               measurement, czt/CaptureEscapeFraction.cpp);
//   background  the continuum, held at the side bands' line
//               (CdTeAnalysis.hpp): the largest shift with that slope +-1
//               sigma, a flat continuum, or the side bands' quadratic (the
//               curvature the CZT's escape fit needed; each cell prints the
//               side bands' curvature against its error);
//   Pb K-beta   the K-beta groups' sub-line intensities: Kb3/Kb1 (and the
//               K-N2/K-N3 split taken as it) +-10%, the outer sub-lines
//               (Kb5, K-N4,5, K-O2,3) +-20%;
//   curvature   the scale's relative curvature kappa, in the source scale and
//               the in-run fit alike, at the source runs' value +- its error
//               (SourceCurvature.cpp). The beam fit with kappa free is
//               printed as a check of that value, not charged;
//   slice range without the slowest slice's cells (printed against its
//               statistical spread, the quadrature difference of the errors);
//   slice combination  a random-effects mean of the cells instead of the
//               scaled weighted mean.
// Checks, not charged: the Ge runs fitted alone, without their no-Ge pair,
// and with the pair sharing their Pb ratios; the outlier removal of the
// published budget (the mean without its highest cell, its lowest, or both),
// each shift beside what statistics alone give it, var(subset) - var(full),
// which the mean's error already holds (as czt/CombineGeResult.cpp); the Cd
// Kb/Ka ratio from the no-Ge runs instead of Geant4's, and the Te Ka/Cd Kb
// tie at Geant4's value instead of the measured one (the CZT holds Geant4's
// Cd ratio and prints the measured one as a check; CdTeAnalysis.hpp says why
// the Te tie is measured); the escape yield free (the former fit, where it
// traded with Pb Ka2/Ka1), and free with Pb Ka2/Ka1 at DDEP's 0.595 (the
// escapes measured in the Ge runs); the step (held at the source runs' value)
// free, and
// the tails (free) taken from the capture line, or the low tail from the
// source runs. The former in-run scale (Ge's energy straight from the in-run
// fit) is printed for comparison.
//
// Usage: root -b -q 'GeBudget.cpp+'. Writes results/cdte_ge.result.
#include "CdTeAnalysis.hpp"
#include "FigureStyle.hpp"

#include <TBox.h>
#include <TGaxis.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>

#include <fstream>

// The result combines every slice (below 281 ns, CdTeAnalysis.hpp); the
// slice-range check leaves out the slowest.
const Double_t BUDGET_MAX_RISE_NS = CdTe::RESULT_MAX_RISE_NS;
const Double_t CHECK_MAX_RISE_NS = CdTe::RISE_SLICE_HI[CdTe::N_RISE_SLICES - 2];

namespace CdTeBudget {

using namespace CdTe;

const Double_t KB3_VARIATION = 0.10;
const Double_t KB_OUTER_VARIATION = 0.20;

// A cell: day index d (GE_DAYS) and rise slice s.
const Int_t N_CELLS = N_GE_DAYS * N_RISE_SLICES;
Int_t CellDayIndex(Int_t cell) { return cell / N_RISE_SLICES; }
Int_t CellSlice(Int_t cell) { return cell % N_RISE_SLICES; }
Int_t CellDay(Int_t cell) { return GE_DAYS[CellDayIndex(cell)]; }

enum {
  V_NOMINAL,
  V_GE_OWN_WIDTH,
  V_GE_OWN_SHAPE,
  V_TE_UP,
  V_TE_DOWN,
  V_TE_SLICE,
  V_TE_GEANT4,
  V_KBKA_ALT,
  V_ESC_CAPTURE_WIDTH,
  V_ESC_FRACTION_UP,
  V_ESC_FRACTION_DOWN,
  V_ESC_FRACTION_SLICE,
  V_ESC_FREE,
  V_ESC_FREE_PB_DDEP,
  V_GE_RUNS_ALONE,
  V_PAIR_PB_SHARED,
  V_KB3_UP,
  V_KB3_DOWN,
  V_KB_OUTER_UP,
  V_KB_OUTER_DOWN,
  V_KAPPA_UP,
  V_KAPPA_DOWN,
  V_KAPPA_FREE,
  V_SLOPE_UP,
  V_SLOPE_DOWN,
  V_FLAT,
  V_QUADRATIC,
  V_STEP_FREE,
  V_TAILS_CAPTURE,
  V_TAILS_SOURCE,
  N_VARIANTS
};
const char *const VARIANT_NAMES[N_VARIANTS] = {
    "nominal",
    "Ge width on its own",
    "Ge width and tails on their own (check)",
    "Te Ka/Cd Kb +1 sigma",
    "Te Ka/Cd Kb -1 sigma",
    "Te Ka/Cd Kb per rise slice",
    "Te Ka/Cd Kb from Geant4 (check)",
    "Cd Kb/Ka from the no-Ge runs (check)",
    "escapes at the capture line's width",
    "escape fraction +1 sigma",
    "escape fraction -1 sigma",
    "escape fraction per rise slice",
    "escape yield free, the former fit (check)",
    "escape yield free, Pb Ka2/Ka1 at DDEP's 0.595 (check)",
    "Ge runs alone, without the no-Ge pair (check)",
    "Pb ratios shared with the no-Ge pair (check)",
    "Kb3/Kb1 +10%",
    "Kb3/Kb1 -10%",
    "outer Kb sub-lines +20%",
    "outer Kb sub-lines -20%",
    "kappa +1 sigma",
    "kappa -1 sigma",
    "kappa free (check)",
    "continuum slope +1 sigma",
    "continuum slope -1 sigma",
    "flat continuum",
    "side bands' quadratic continuum",
    "step free (check)",
    "capture line's tails (check)",
    "source low tail (check)"};

void ApplyVariant(Int_t variant, Int_t slice) {
  g_tails = TAILS_FREE;
  if (variant == V_TAILS_CAPTURE)
    g_tails = TAILS_CAPTURE;
  if (variant == V_TAILS_SOURCE)
    g_tails = TAILS_SOURCE;
  g_ge_own_width = (variant == V_GE_OWN_WIDTH);
  g_ge_own_shape = (variant == V_GE_OWN_SHAPE);
  g_free_kappa = (variant == V_KAPPA_FREE);
  g_free_step = (variant == V_STEP_FREE);
  g_flat_continuum = (variant == V_FLAT);
  g_quadratic_continuum = (variant == V_QUADRATIC);
  g_escape_capture_width = (variant == V_ESC_CAPTURE_WIDTH);
  g_escape_fraction = CD_KB_ESCAPE_FRACTION;
  if (variant == V_ESC_FRACTION_UP)
    g_escape_fraction = CD_KB_ESCAPE_FRACTION + CD_KB_ESCAPE_FRACTION_ERR;
  if (variant == V_ESC_FRACTION_DOWN)
    g_escape_fraction = CD_KB_ESCAPE_FRACTION - CD_KB_ESCAPE_FRACTION_ERR;
  if (variant == V_ESC_FRACTION_SLICE)
    g_escape_fraction = CD_KB_ESCAPE_FRACTION_SLICE[slice];
  if (variant == V_ESC_FREE || variant == V_ESC_FREE_PB_DDEP)
    g_escape_fraction = -1;
  g_pb_ka2_ka1_held = (variant == V_ESC_FREE_PB_DDEP) ? PB_KA2_KA1_DDEP : -1;
  g_pair_pb_shared = (variant == V_PAIR_PB_SHARED);
  g_slope_shift = 0;
  if (variant == V_SLOPE_UP)
    g_slope_shift = 1.0;
  if (variant == V_SLOPE_DOWN)
    g_slope_shift = -1.0;
  g_kappa = KAPPA_SOURCE;
  if (variant == V_KAPPA_UP)
    g_kappa = KAPPA_SOURCE + KAPPA_SOURCE_ERR;
  if (variant == V_KAPPA_DOWN)
    g_kappa = KAPPA_SOURCE - KAPPA_SOURCE_ERR;
  Double_t te = TE_CDKB;
  if (variant == V_TE_UP)
    te = TE_CDKB + TE_CDKB_ERR;
  if (variant == V_TE_DOWN)
    te = TE_CDKB - TE_CDKB_ERR;
  if (variant == V_TE_SLICE)
    te = TE_CDKB_SLICE[slice];
  if (variant == V_TE_GEANT4)
    te = GEANT4_TE_KA_OVER_CD_KB;
  SetEscapeTie((variant == V_KBKA_ALT) ? KB_KA_ALT : KB_KA_NOMINAL, te);
  ResetKbGroups();
  Double_t kb3_factor = 1.0, outer_factor = 1.0;
  if (variant == V_KB3_UP)
    kb3_factor = 1.0 + KB3_VARIATION;
  if (variant == V_KB3_DOWN)
    kb3_factor = 1.0 - KB3_VARIATION;
  if (variant == V_KB_OUTER_UP)
    outer_factor = 1.0 + KB_OUTER_VARIATION;
  if (variant == V_KB_OUTER_DOWN)
    outer_factor = 1.0 - KB_OUTER_VARIATION;
  g_pb_kb1[1].weight *= kb3_factor;   // K-M2, Kb3
  g_pb_kb2[1].weight *= kb3_factor;   // K-N2
  g_pb_kb1[2].weight *= outer_factor; // Kb5
  g_pb_kb2[2].weight *= outer_factor; // K-N4,5
  g_pb_kb2[3].weight *= outer_factor; // K-O2,3
}

// Per cell: Ge per variant and its statistical error; for the nominal, Ge's
// derivatives with respect to its source line's Am and Ba positions and
// their errors, and Ge on the in-run scale; and the beam's own kappa from the
// kappa-free check.
struct CellResults {
  std::vector<Double_t> value[N_VARIANTS], error[N_VARIANTS];
  std::vector<Double_t> d_am, d_ba, x_am_err, x_ba_err;
  std::vector<Int_t> cell;
  std::vector<Double_t> in_run, in_run_err;
  std::vector<Double_t> kappa, kappa_err;
};

Double_t WeightedMean(const std::vector<Double_t> &v,
                      const std::vector<Double_t> &e, Int_t skip1, Int_t skip2,
                      Double_t &err) {
  Double_t sw = 0, swx = 0;
  for (size_t i = 0; i < v.size(); i++) {
    if ((Int_t)i == skip1 || (Int_t)i == skip2)
      continue;
    sw += 1.0 / (e[i] * e[i]);
    swx += v[i] / (e[i] * e[i]);
  }
  err = 1.0 / TMath::Sqrt(sw);
  return swx / sw;
}

Double_t Chi2About(const std::vector<Double_t> &v,
                   const std::vector<Double_t> &e, Double_t mean) {
  Double_t chi2 = 0;
  for (size_t i = 0; i < v.size(); i++)
    chi2 += TMath::Power((v[i] - mean) / e[i], 2);
  return chi2;
}

// The DerSimonian-Laird random-effects mean: the cells' excess scatter as a
// common variance tau^2 added to each cell's own.
Double_t RandomEffectsMean(const std::vector<Double_t> &v,
                           const std::vector<Double_t> &e, Double_t &err,
                           Double_t &tau) {
  Double_t fixed_err = 0;
  Double_t fixed = WeightedMean(v, e, -1, -1, fixed_err);
  Double_t q = 0, sw = 0, sw2 = 0;
  for (size_t i = 0; i < v.size(); i++) {
    Double_t w = 1.0 / (e[i] * e[i]);
    q += w * (v[i] - fixed) * (v[i] - fixed);
    sw += w;
    sw2 += w * w;
  }
  Double_t tau2 = TMath::Max(0.0, (q - (v.size() - 1.0)) / (sw - sw2 / sw));
  tau = TMath::Sqrt(tau2);
  std::vector<Double_t> inflated;
  for (size_t i = 0; i < e.size(); i++)
    inflated.push_back(TMath::Sqrt(e[i] * e[i] + tau2));
  return WeightedMean(v, inflated, -1, -1, err);
}

// The cells of the slices up to max_hi_ns.
CellResults Select(const CellResults &all, Double_t max_hi_ns) {
  CellResults used;
  for (size_t i = 0; i < all.cell.size(); i++) {
    if (RISE_SLICE_HI[CellSlice(all.cell[i])] > max_hi_ns)
      continue;
    for (Int_t k = 0; k < N_VARIANTS; k++) {
      used.value[k].push_back(all.value[k][i]);
      used.error[k].push_back(all.error[k][i]);
    }
    used.d_am.push_back(all.d_am[i]);
    used.d_ba.push_back(all.d_ba[i]);
    used.x_am_err.push_back(all.x_am_err[i]);
    used.x_ba_err.push_back(all.x_ba_err[i]);
    used.cell.push_back(all.cell[i]);
    used.in_run.push_back(all.in_run[i]);
    used.in_run_err.push_back(all.in_run_err[i]);
    used.kappa.push_back(all.kappa[i]);
    used.kappa_err.push_back(all.kappa_err[i]);
  }
  return used;
}

// The weighted mean's error from the source lines' Am and Ba positions.
Double_t CalibrationError(const CellResults &used) {
  const std::vector<Double_t> &e = used.error[V_NOMINAL];
  Double_t sw = 0, variance = 0;
  for (size_t i = 0; i < e.size(); i++) {
    Double_t w = 1.0 / (e[i] * e[i]);
    sw += w;
    variance += w * w *
                (TMath::Power(used.d_am[i] * used.x_am_err[i], 2) +
                 TMath::Power(used.d_ba[i] * used.x_ba_err[i], 2));
  }
  return TMath::Sqrt(variance) / sw;
}

TString CellName(Int_t cell) {
  Int_t s = CellSlice(cell);
  return Form("10/%02d %.1f-%.1f ns", CellDay(cell), RISE_SLICE_LO[s],
              RISE_SLICE_HI[s]);
}

struct Budget {
  Double_t mean = 0, weighted_err = 0, chi2 = 0, scale = 1, stat = 0;
  Double_t calibration = 0, lineshape = 0, escapes = 0;
  Double_t background = 0, kb = 0, curvature = 0, total = 0;
  Double_t shift[N_VARIANTS];
};

Budget Summarize(const TString &label, const CellResults &all,
                 Double_t max_hi_ns) {
  Budget b;
  CellResults used = Select(all, max_hi_ns);
  const std::vector<Double_t> &v = used.value[V_NOMINAL];
  const std::vector<Double_t> &e = used.error[V_NOMINAL];
  const Int_t n = (Int_t)v.size();
  b.mean = WeightedMean(v, e, -1, -1, b.weighted_err);
  b.chi2 = Chi2About(v, e, b.mean);
  b.scale = TMath::Sqrt(TMath::Max(b.chi2 / (n - 1), 1.0));
  b.stat = b.weighted_err * b.scale;
  b.calibration = CalibrationError(used);

  Int_t i_hi = 0, i_lo = 0;
  for (Int_t i = 1; i < n; i++) {
    if (v[i] > v[i_hi])
      i_hi = i;
    if (v[i] < v[i_lo])
      i_lo = i;
  }
  Double_t unused = 0;
  Double_t removal_shift[3], removal_expected[3];
  const Int_t removal_hi[3] = {i_hi, -1, i_hi};
  const Int_t removal_lo[3] = {-1, i_lo, i_lo};
  for (Int_t k = 0; k < 3; k++) {
    Double_t subset_err = 0;
    Double_t subset_mean =
        WeightedMean(v, e, removal_hi[k], removal_lo[k], subset_err);
    removal_shift[k] = subset_mean - b.mean;
    removal_expected[k] = TMath::Sqrt(TMath::Max(
        0.0, subset_err * subset_err - b.weighted_err * b.weighted_err));
  }

  for (Int_t k = 1; k < N_VARIANTS; k++)
    b.shift[k] = WeightedMean(used.value[k], e, -1, -1, unused) - b.mean;
  b.lineshape = TMath::Abs(b.shift[V_GE_OWN_WIDTH]);
  Double_t escape_ratio =
      TMath::Max(TMath::Abs(b.shift[V_TE_UP]), TMath::Abs(b.shift[V_TE_DOWN]));
  Double_t escape_slices = TMath::Abs(b.shift[V_TE_SLICE]);
  Double_t escape_width = TMath::Abs(b.shift[V_ESC_CAPTURE_WIDTH]);
  Double_t escape_fraction =
      TMath::Max(TMath::Abs(b.shift[V_ESC_FRACTION_UP]),
                 TMath::Abs(b.shift[V_ESC_FRACTION_DOWN]));
  Double_t escape_fraction_slices = TMath::Abs(b.shift[V_ESC_FRACTION_SLICE]);
  b.escapes = TMath::Sqrt(
      escape_ratio * escape_ratio + escape_slices * escape_slices +
      escape_width * escape_width + escape_fraction * escape_fraction +
      escape_fraction_slices * escape_fraction_slices);
  Double_t kb3 = TMath::Max(TMath::Abs(b.shift[V_KB3_UP]),
                            TMath::Abs(b.shift[V_KB3_DOWN]));
  Double_t kb_outer = TMath::Max(TMath::Abs(b.shift[V_KB_OUTER_UP]),
                                 TMath::Abs(b.shift[V_KB_OUTER_DOWN]));
  b.kb = TMath::Sqrt(kb3 * kb3 + kb_outer * kb_outer);
  b.background = TMath::Max(TMath::Abs(b.shift[V_SLOPE_UP]),
                            TMath::Abs(b.shift[V_SLOPE_DOWN]));
  b.background = TMath::Max(b.background, TMath::Abs(b.shift[V_FLAT]));
  b.background = TMath::Max(b.background, TMath::Abs(b.shift[V_QUADRATIC]));
  b.curvature = TMath::Max(TMath::Abs(b.shift[V_KAPPA_UP]),
                           TMath::Abs(b.shift[V_KAPPA_DOWN]));
  Double_t beam_kappa_err = 0;
  Double_t beam_kappa =
      WeightedMean(used.kappa, used.kappa_err, -1, -1, beam_kappa_err);
  Double_t in_run_err = 0;
  Double_t in_run =
      WeightedMean(used.in_run, used.in_run_err, -1, -1, in_run_err);
  Double_t in_run_chi2 = Chi2About(used.in_run, used.in_run_err, in_run);
  b.total = TMath::Sqrt(b.stat * b.stat + b.calibration * b.calibration +
                        b.lineshape * b.lineshape + b.escapes * b.escapes +
                        b.background * b.background + b.kb * b.kb +
                        b.curvature * b.curvature);

  TString tag = "BUDGET [" + label + "]";
  std::cout << tag << " weighted mean of " << n << " cells: " << std::fixed
            << std::setprecision(4) << b.mean << " keV" << std::endl;
  std::cout << tag << "   statistics " << std::setprecision(1)
            << 1000 * b.weighted_err << " eV x sqrt(chi2/ndf) "
            << std::setprecision(2) << b.scale << " (" << b.chi2 << "/" << n - 1
            << ") = " << std::setprecision(1) << 1000 * b.stat << " eV"
            << std::endl;
  std::cout << tag << "   calibration (source runs' Am and Ba positions) "
            << 1000 * b.calibration << " eV" << std::endl;
  const char *removal_names[3] = {"without the highest", "without the lowest",
                                  "without both"};
  std::cout << tag << "   outlier removal, a check (highest "
            << CellName(used.cell[i_hi]) << ", lowest "
            << CellName(used.cell[i_lo]) << "):";
  for (Int_t k = 0; k < 3; k++)
    std::cout << (k == 0 ? " " : ", ") << removal_names[k] << " "
              << std::showpos << 1000 * removal_shift[k] << std::noshowpos
              << " eV against +/- " << 1000 * removal_expected[k] << " eV";
  std::cout << std::endl;
  for (Int_t k = 1; k < N_VARIANTS; k++)
    std::cout << tag << "   " << VARIANT_NAMES[k] << ": shift " << std::showpos
              << 1000 * b.shift[k] << std::noshowpos << " eV" << std::endl;
  std::cout << tag << "   escapes: ratio " << 1000 * escape_ratio
            << " (+) per slice " << 1000 * escape_slices
            << " (+) capture line's width " << 1000 * escape_width << " = "
            << 1000 * b.escapes << " eV. Checks: Te Ka/Cd Kb from Geant4, Ge "
            << std::showpos << 1000 * b.shift[V_TE_GEANT4]
            << " eV; Cd Kb/Ka from the no-Ge runs, Ge "
            << 1000 * b.shift[V_KBKA_ALT] << std::noshowpos << " eV"
            << std::endl;
  std::cout << tag << "   background: the largest of the slope +-1 sigma, "
            << "flat and quadratic shifts, " << 1000 * b.background
            << " eV. Checks: step "
            << "free, Ge " << std::showpos << 1000 * b.shift[V_STEP_FREE]
            << " eV; capture line's tails, Ge "
            << 1000 * b.shift[V_TAILS_CAPTURE] << " eV; source low tail, Ge "
            << 1000 * b.shift[V_TAILS_SOURCE] << std::noshowpos << " eV"
            << std::endl;
  std::cout << tag << "   Pb K-beta: Kb3/Kb1 " << 1000 * kb3
            << " (+) outer sub-lines " << 1000 * kb_outer << " = "
            << 1000 * b.kb << " eV" << std::endl;
  std::cout << tag << "   curvature: kappa " << std::scientific
            << std::setprecision(2) << KAPPA_SOURCE << " +- "
            << KAPPA_SOURCE_ERR << std::fixed
            << " /keV from the source runs: " << std::setprecision(1)
            << 1000 * b.curvature
            << " eV. Check, kappa free in the beam fit: " << std::scientific
            << std::setprecision(2) << beam_kappa << " +- " << beam_kappa_err
            << std::fixed << " /keV, Ge " << std::showpos
            << std::setprecision(1) << 1000 * b.shift[V_KAPPA_FREE]
            << std::noshowpos << " eV" << std::endl;
  std::cout << tag
            << "   for comparison, the in-run scale: " << std::setprecision(4)
            << in_run << " +/- " << std::setprecision(1) << 1000 * in_run_err
            << " eV (chi2 " << in_run_chi2 << "/" << n - 1 << ")" << std::endl;
  std::cout << tag << " RESULT: " << std::setprecision(4) << b.mean
            << " keV +/- " << std::setprecision(1) << 1000 * b.stat
            << " (stat) +/- " << 1000 * b.calibration << " (calibration) +/- "
            << 1000 * b.lineshape << " (lineshape) +/- " << 1000 * b.escapes
            << " (escapes) +/- " << 1000 * b.background << " (background) +/- "
            << 1000 * b.kb << " (Pb K-beta) +/- " << 1000 * b.curvature
            << " (curvature) = +/- " << 1000 * b.total << " eV   ("
            << std::showpos << 1000 * (b.mean - ReferenceLines::GE73_ENSDF)
            << std::noshowpos << " eV vs ENSDF)" << std::endl;
  return b;
}

// The nominal cells' weighted mean per day (over its slices) and per slice
// (over the days), with chi2 within each and between them.
void PrintGroups(const CellResults &used) {
  const std::vector<Double_t> &v = used.value[V_NOMINAL];
  const std::vector<Double_t> &e = used.error[V_NOMINAL];
  for (Int_t by_day = 1; by_day >= 0; by_day--) {
    const Int_t n_groups = by_day ? N_GE_DAYS : N_RISE_SLICES;
    std::vector<Double_t> means, errs;
    for (Int_t g = 0; g < n_groups; g++) {
      std::vector<Double_t> gv, ge;
      for (size_t i = 0; i < v.size(); i++) {
        Int_t key =
            by_day ? CellDayIndex(used.cell[i]) : CellSlice(used.cell[i]);
        if (key != g)
          continue;
        gv.push_back(v[i]);
        ge.push_back(e[i]);
      }
      if (gv.empty())
        continue;
      Double_t err = 0;
      Double_t mean = WeightedMean(gv, ge, -1, -1, err);
      means.push_back(mean);
      errs.push_back(err);
      std::cout << "GROUP " << std::fixed << std::setprecision(1);
      if (by_day)
        std::cout << "10/" << GE_DAYS[g];
      else
        std::cout << "slice " << RISE_SLICE_LO[g] << "-" << RISE_SLICE_HI[g]
                  << " ns";
      std::cout << ": " << std::setprecision(4) << mean << " +/- "
                << std::setprecision(1) << 1000 * err << " eV (chi2 "
                << Chi2About(gv, ge, mean) << "/" << gv.size() - 1 << ")"
                << std::endl;
    }
    Double_t err = 0;
    Double_t mean = WeightedMean(means, errs, -1, -1, err);
    std::cout << "GROUP between " << (by_day ? "days" : "slices") << ": chi2 "
              << std::setprecision(1) << Chi2About(means, errs, mean) << "/"
              << means.size() - 1 << std::endl;
  }
}

// The result: the budget of the cells up to BUDGET_MAX_RISE_NS, plus how the
// slices are chosen and the cells combined.
struct FinalResult {
  Budget budget;
  Double_t slice_range = 0, slice_combination = 0, total = 0;
};

FinalResult Finalize(const CellResults &all, const Budget &b,
                     const Budget &narrow) {
  FinalResult result;
  result.budget = b;
  Double_t range_shift = narrow.mean - b.mean;
  Double_t range_spread =
      TMath::Sqrt(TMath::Max(narrow.weighted_err * narrow.weighted_err -
                                 b.weighted_err * b.weighted_err,
                             0.0));
  result.slice_range = TMath::Abs(range_shift);
  std::cout << "SLICES up to " << std::fixed << std::setprecision(1)
            << CHECK_MAX_RISE_NS << " instead of " << BUDGET_MAX_RISE_NS
            << " ns: shift " << std::showpos << std::setprecision(1)
            << 1000 * range_shift << std::noshowpos
            << " eV, statistical spread " << 1000 * range_spread << " eV"
            << std::endl;

  CellResults used = Select(all, BUDGET_MAX_RISE_NS);
  PrintGroups(used);
  Double_t re_err = 0, tau = 0;
  Double_t re_mean = RandomEffectsMean(used.value[V_NOMINAL],
                                       used.error[V_NOMINAL], re_err, tau);
  result.slice_combination = TMath::Abs(re_mean - b.mean);
  std::cout << "CELLS random-effects mean: " << std::fixed
            << std::setprecision(4) << re_mean << " +/- "
            << std::setprecision(1) << 1000 * re_err
            << " eV (between-cell spread " << 1000 * tau
            << " eV), against the scaled weighted mean " << std::setprecision(4)
            << b.mean << " +/- " << std::setprecision(1) << 1000 * b.stat
            << " eV: shift " << std::showpos << 1000 * (re_mean - b.mean)
            << std::noshowpos << " eV" << std::endl;

  result.total =
      TMath::Sqrt(b.total * b.total + result.slice_range * result.slice_range +
                  result.slice_combination * result.slice_combination);
  std::cout << "FINAL CdTe: " << std::setprecision(4) << b.mean << " keV +/- "
            << std::setprecision(1) << 1000 * b.stat << " (stat) +/- "
            << 1000 * b.calibration << " (calibration) +/- "
            << 1000 * b.lineshape << " (lineshape) +/- " << 1000 * b.escapes
            << " (escapes) +/- " << 1000 * b.background << " (background) +/- "
            << 1000 * b.kb << " (Pb K-beta) +/- " << 1000 * b.curvature
            << " (curvature) +/- " << 1000 * result.slice_range
            << " (slice range) +/- " << 1000 * result.slice_combination
            << " (slice combination) = +/- " << 1000 * result.total << " eV   ("
            << std::showpos << 1000 * (b.mean - ReferenceLines::GE73_ENSDF)
            << std::noshowpos << " eV vs ENSDF)" << std::endl;
  return result;
}

// Ge per cell (nominal, its statistical error), each day in its own colour,
// with the result as a band and ENSDF for reference.
void PlotGeVsRise(const CellResults &all, Double_t mean, Double_t total) {
  const Int_t colors[N_GE_DAYS] = {kBlue + 1, kRed + 1};
  const Double_t x_lo = 245.0, x_hi = 285.0;
  TGraphErrors *days[N_GE_DAYS];
  Double_t y_lo = mean - total, y_hi = mean + total;
  for (Int_t d = 0; d < N_GE_DAYS; d++)
    days[d] = new TGraphErrors();
  for (size_t i = 0; i < all.cell.size(); i++) {
    Int_t d = CellDayIndex(all.cell[i]), s = CellSlice(all.cell[i]);
    Double_t slice_lo = (RISE_SLICE_LO[s] > 0) ? RISE_SLICE_LO[s] : 250.0;
    Double_t x = 0.5 * (slice_lo + RISE_SLICE_HI[s]) + 0.4 * (d - 0.5);
    Double_t y = all.value[V_NOMINAL][i], err = all.error[V_NOMINAL][i];
    Int_t point = days[d]->GetN();
    days[d]->SetPoint(point, x, y);
    days[d]->SetPointError(point, 0, err);
    y_lo = TMath::Min(y_lo, y - err);
    y_hi = TMath::Max(y_hi, y + err);
  }
  std::vector<TString> labels;
  for (Int_t d = 0; d < N_GE_DAYS; d++)
    labels.push_back(Form("10/%02d", GE_DAYS[d]));
  labels.push_back(Form("Result: %.4f #pm %.4f keV", mean, total));
  labels.push_back("ENSDF 68.752 keV");
  TPad *plot = nullptr, *legend_pad = nullptr;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvasWithSideLegend(
      plot, legend_pad, (Int_t)PlottingUtils::LegendWidthPx(labels));
  TLegend *leg =
      PlottingUtils::AddSideLegend(plot, legend_pad, (Int_t)labels.size());
  const Double_t margin = 0.1 * (y_hi - y_lo);
  // Room for the five-digit keV labels beside the axis title.
  plot->SetLeftMargin(0.17);
  for (Int_t d = 0; d < N_GE_DAYS; d++) {
    PlottingUtils::ConfigureGraph(days[d], colors[d],
                                  ";Rise time 10-90% [ns];E_{#gamma} [keV]");
    days[d]->GetYaxis()->SetTitleOffset(1.5);
    days[d]->SetMarkerStyle(20 + d);
    days[d]->GetXaxis()->SetLimits(x_lo, x_hi);
    days[d]->GetYaxis()->SetRangeUser(y_lo - margin, y_hi + margin);
    days[d]->Draw(d == 0 ? "AP" : "P SAME");
    leg->AddEntry(days[d], labels[d], "pe");
  }
  TBox *band = new TBox(x_lo, mean - total, x_hi, mean + total);
  band->SetFillColorAlpha(kGray + 2, 0.2);
  band->Draw();
  TLine *line = new TLine(x_lo, mean, x_hi, mean);
  line->SetLineColor(kGray + 2);
  line->SetLineStyle(2);
  line->Draw();
  TLine *ensdf = new TLine(x_lo, ReferenceLines::GE73_ENSDF, x_hi,
                           ReferenceLines::GE73_ENSDF);
  ensdf->SetLineColor(kMagenta + 2);
  ensdf->SetLineStyle(3);
  ensdf->Draw();
  for (Int_t d = 0; d < N_GE_DAYS; d++)
    days[d]->Draw("P SAME");
  leg->AddEntry(band, labels[N_GE_DAYS], "f");
  leg->AddEntry(ensdf, labels[N_GE_DAYS + 1], "l");
  PlottingUtils::SaveFigure(canvas, "psi_cdte_ge_vs_rise_slice", "",
                            PlotSaveOptions::kLINEAR);
}

void WriteResult(const TString &path, const FinalResult &result) {
  const Budget &b = result.budget;
  std::ofstream out(path.Data());
  out << std::fixed << std::setprecision(6);
  out << "# CdTe (PSI) Ge energy, GeBudget.cpp; keV" << std::endl;
  out << "ge " << b.mean << std::endl;
  out << "total " << result.total << std::endl;
  out << "stat " << b.stat << std::endl;
  out << "calibration " << b.calibration << std::endl;
  out << "lineshape " << b.lineshape << std::endl;
  out << "escapes " << b.escapes << std::endl;
  out << "background " << b.background << std::endl;
  out << "pb_kbeta " << b.kb << std::endl;
  out << "curvature " << b.curvature << std::endl;
  out << "slice_range " << result.slice_range << std::endl;
  out << "slice_combination " << result.slice_combination << std::endl;
  std::cout << "Wrote " << path << std::endl;
}

// ------------------------------------------------------- dissertation figures

// A cell's nominal fit in the CZT's figure style (czt/FitFigure.cpp): the
// spectrum (a step line) over a pull panel, each line drawn as its whole
// shape on the continuum (Ge azure, the Pb lines green, the escapes magenta,
// the fit red; the continuum not on its own), the legend inside the frame's
// top left over two fifths of headroom, on a linear and a log y axis, at the
// letter's width and (wide_) the dissertation's. The axis is the calibrated
// energy, so Ge sits where the result reads it: the spectrum is filled again
// from the events, each carried by the cell's transfer E = line.Energy(x /
// gain) (CalibratedEnergy), in the fit's 50 eV bins; the fit, made on the
// spectrum's own scale x, is carried to E with the transfer's Jacobian
// dx/dE. Written to plots/cdte/ge_budget/figures.
const Int_t FIGURE_LETTER_W = 1400;
const Int_t FIGURE_DISSERTATION_W = 2000;
const Double_t FIGURE_SHOW_MARGIN_KEV = 1.0;

// The cell's transfer, applied to each event by FillRise.
struct CellTransfer {
  const SourceLine *line;
  Double_t gain;
};

Double_t CalibratedEnergy(Double_t x, const void *context) {
  const CellTransfer *transfer = static_cast<const CellTransfer *>(context);
  return transfer->line->Energy(x / transfer->gain);
}

// The spectrum's own scale at calibrated energy e, and its derivative.
Double_t OwnScale(const SourceLine &line, Double_t gain, Double_t e) {
  return gain * line.Position(e);
}

Double_t OwnScalePerKeV(const SourceLine &line, Double_t gain, Double_t e) {
  const Double_t step = 1e-3;
  return (OwnScale(line, gain, e + step) - OwnScale(line, gain, e - step)) /
         (2 * step);
}

// A curve of the fit, counts per bin of x, as counts per bin of E.
TGraph *CalibratedCurve(Double_t (*eval)(Double_t, const Double_t *),
                        const Double_t *p, const SourceLine &line,
                        Double_t gain, Double_t e_lo, Double_t e_hi,
                        Color_t color) {
  const Int_t n_pts = 1500;
  TGraph *g = new TGraph(n_pts);
  for (Int_t i = 0; i < n_pts; i++) {
    Double_t e = e_lo + (e_hi - e_lo) * i / (n_pts - 1.0);
    g->SetPoint(
        i, e, eval(OwnScale(line, gain, e), p) * OwnScalePerKeV(line, gain, e));
  }
  PlottingUtils::ConfigureGraph(g, color);
  g->SetLineWidth(2 * PlottingUtils::GetLineWidth());
  return g;
}

Double_t TotalModel(Double_t x, const Double_t *p) {
  Double_t xx[1] = {x};
  return InRunModel(xx, const_cast<Double_t *>(p));
}

void DrawCellFigure(TH1D *calibrated, TF1 *f, const SourceLine &line,
                    Double_t gain, Double_t ge_kev, const TString &name,
                    const TString &data_label, Int_t canvas_w,
                    const TString &prefix) {
  const Double_t *p = f->GetParameters();
  const Double_t fit_lo = line.Energy(g_lo / gain);
  const Double_t fit_hi = line.Energy(g_hi / gain);
  const Int_t b_lo = calibrated->FindBin(fit_lo - FIGURE_SHOW_MARGIN_KEV);
  const Int_t b_hi = calibrated->FindBin(fit_hi + FIGURE_SHOW_MARGIN_KEV);
  const Int_t n_bins = b_hi - b_lo + 1;
  const Double_t e_lo = calibrated->GetXaxis()->GetBinLowEdge(b_lo);
  const Double_t e_hi = calibrated->GetXaxis()->GetBinUpEdge(b_hi);
  TH1D *data = new TH1D(prefix + name + "_data", "", n_bins, e_lo, e_hi);
  data->SetDirectory(nullptr);
  TGraph *pulls = new TGraph();
  for (Int_t b = b_lo; b <= b_hi; b++) {
    Double_t content = calibrated->GetBinContent(b);
    Double_t error = calibrated->GetBinError(b);
    data->SetBinContent(b - b_lo + 1, content);
    data->SetBinError(b - b_lo + 1, error);
    Double_t e = calibrated->GetBinCenter(b);
    Double_t x = OwnScale(line, gain, e);
    if (x < g_lo || x > g_hi || error <= 0)
      continue;
    Double_t x_width =
        OwnScale(line, gain, calibrated->GetXaxis()->GetBinUpEdge(b)) -
        OwnScale(line, gain, calibrated->GetXaxis()->GetBinLowEdge(b));
    pulls->SetPoint(pulls->GetN(), e,
                    (content - f->Eval(x) * x_width / BIN) / error);
  }
  const Double_t bin_ev = 1000.0 * calibrated->GetBinWidth(b_lo);

  TGraph *total =
      CalibratedCurve(TotalModel, p, line, gain, fit_lo, fit_hi, kRed + 1);
  TGraph *ge =
      CalibratedCurve(DrawGe, p, line, gain, fit_lo, fit_hi, kAzure + 2);
  TGraph *lead =
      CalibratedCurve(DrawPb, p, line, gain, fit_lo, fit_hi, kGreen + 2);
  TGraph *escapes =
      CalibratedCurve(DrawEsc, p, line, gain, fit_lo, fit_hi, kMagenta + 1);
  Double_t data_max = 0, bkg_min = 1e30;
  for (Int_t b = 1; b <= n_bins; b++)
    data_max = TMath::Max(data_max, data->GetBinContent(b));
  for (Int_t i = 0; i <= 200; i++) {
    Double_t e = fit_lo + (fit_hi - fit_lo) * i / 200.0;
    bkg_min = TMath::Min(bkg_min, Bkg(OwnScale(line, gain, e), p) *
                                      OwnScalePerKeV(line, gain, e));
  }

  std::vector<TString> labels;
  labels.push_back(data_label);
  labels.push_back(TString::Format("Fit, #chi^{2}/ndf = %.2f",
                                   f->GetChisquare() / f->GetNDF()));
  labels.push_back(TString::Format("^{73}Ge, %.4f keV", ge_kev));
  labels.push_back("Pb K#alpha, K#beta");
  labels.push_back("^{113}Cd(n,#gamma) 95.9 keV escapes");

  const Int_t plot_h = 800, panel_h = 300;
  const Double_t data_share = 0.6;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  canvas->SetCanvasSize(canvas_w, plot_h + panel_h);
  TPad *upper = nullptr, *lower = nullptr;
  PlottingUtils::SplitPadForPanel(canvas, panel_h, upper, lower);
  const Bool_t wider = canvas_w != FIGURE_LETTER_W;
  if (wider) {
    const Double_t margin_share = Double_t(FIGURE_LETTER_W) / canvas_w;
    TPad *pads[2] = {upper, lower};
    for (Int_t k = 0; k < 2; k++) {
      pads[k]->SetLeftMargin(pads[k]->GetLeftMargin() * margin_share);
      pads[k]->SetRightMargin(pads[k]->GetRightMargin() * margin_share);
    }
  }
  upper->cd();
  PlottingUtils::ConfigureHistogram(
      data, kBlack, Form(";Energy [keV];Counts / %.0f eV", bin_ev));
  // The spectrum as a step line, as in the YAP chapter: at the fit's 50 eV bins
  // markers would merge into a band.
  data->SetLineColor(kBlack);
  data->GetYaxis()->SetMaxDigits(3);
  const Double_t y_min = 0.85 * bkg_min;
  data->SetMinimum(y_min);
  data->SetMaximum(y_min + (data_max - y_min) / data_share);
  data->GetXaxis()->SetLabelSize(0);
  data->GetXaxis()->SetTitleSize(0);
  data->Draw("HIST");
  escapes->Draw("L SAME");
  lead->Draw("L SAME");
  ge->Draw("L SAME");
  total->Draw("L SAME");
  data->Draw("HIST SAME");

  TLegend *leg = FigureStyle::AddFrameLegend(upper, labels, kTRUE);
  leg->AddEntry(data, labels[0], "l");
  leg->AddEntry(total, labels[1], "l");
  leg->AddEntry(ge, labels[2], "l");
  leg->AddEntry(lead, labels[3], "l");
  leg->AddEntry(escapes, labels[4], "l");

  lower->cd();
  TH1D *pull_frame =
      FigureStyle::DrawPullPanel(pulls, e_lo, e_hi, "Energy [keV]");
  pulls->SetMarkerSize(0.6);
  PlottingUtils::ScaleFigure(canvas, canvas_w, plot_h);
  FigureStyle::FitTitleToLabels(lower, pull_frame,
                                FigureStyle::PullPanelLabels());
  if (wider) {
    std::vector<TString> linear_labels;
    linear_labels.push_back("000");
    FigureStyle::FitTitleToLabels(upper, data, linear_labels);
  }
  PlottingUtils::SaveFigure(canvas, prefix + name, "figures",
                            PlotSaveOptions::kLINEAR);
  std::vector<TString> log_labels =
      FigureStyle::ConfigureLogYAxis(data, upper, y_min, data_max, data_share);
  FigureStyle::FitTitleToLabels(upper, data, log_labels);
  PlottingUtils::SaveFigure(canvas, prefix + name, "figures",
                            PlotSaveOptions::kLOG);
}

} // namespace CdTeBudget

void GeBudget() {
  using namespace CdTeBudget;
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                project_root + "/plots/cdte/ge_budget",
                                project_root + "/root_files");
  PlottingUtils::SetResidualHistPlotsEnabled(kFALSE);
  TGaxis::SetMaxDigits(3);
  g_lo = 62.0;
  g_hi = 89.0;

  SourceLine lines[N_GE_DAYS][N_RISE_SLICES];
  FitSourceLines(lines);

  CellResults all;
  for (Int_t cell = 0; cell < N_CELLS; cell++) {
    const Int_t d = CellDayIndex(cell), s = CellSlice(cell);
    const TString name = CellName(cell);
    TH1D *h = FillRise(OfDay(GeRuns(), GE_DAYS[d]), Form("budget_h%d", cell),
                       RISE_SLICE_LO[s], RISE_SLICE_HI[s]);
    SetSourceLowTail(s, s);
    g_tails = TAILS_FREE;
    // The same day's no-Ge Pb runs in the same slice, fitted with the Ge runs
    // (CdTeAnalysis.hpp, FitInRun); their capture line first, since
    // FitCaptureLine leaves the last line's tails for the in-run fit.
    TH1D *h_pair =
        FillRise(OfDay(NoGePbRuns(), GE_DAYS[d]), Form("budget_pair%d", cell),
                 RISE_SLICE_LO[s], RISE_SLICE_HI[s]);
    PeakFit pair_capture = FitCaptureLine(h_pair, Form("budget_pair%d", cell));
    g_pair_capture_meas = pair_capture.mu;
    g_pair_capture_counts = pair_capture.counts;
    PeakFit capture = FitCaptureLine(h, Form("budget%d", cell));
    g_capture_meas = capture.mu;
    std::cout << "BUDGET " << name << ", capture lines: Ge runs "
              << std::setprecision(0) << capture.counts
              << " counts, no-Ge pair " << pair_capture.counts << " counts"
              << std::endl;
    std::cout << "BUDGET " << name << ", capture line: sigma " << std::fixed
              << std::setprecision(3) << capture.sigma << ", low exp "
              << capture.tail[0] << " +- " << capture.tail_err[0] << " x "
              << capture.tail[1] << " +- " << capture.tail_err[1]
              << " sigma, high exp " << capture.tail[2] << " x "
              << capture.tail[3] << " sigma, chi2/ndf " << std::setprecision(2)
              << capture.chi2 << std::endl;
    all.cell.push_back(cell);
    all.x_am_err.push_back(lines[d][s].x_am_err);
    all.x_ba_err.push_back(lines[d][s].x_ba_err);
    for (Int_t v = 0; v < N_VARIANTS; v++) {
      ApplyVariant(v, s);
      TF1 *f = FitInRun(h, Form("budget%d_v%d", cell, v),
                        (v == V_GE_RUNS_ALONE) ? nullptr : h_pair);
      Transferred t = GainTransfer(lines[d][s], f);
      all.value[v].push_back(t.e);
      all.error[v].push_back(t.err);
      if (v == V_NOMINAL) {
        all.d_am.push_back(t.d_am);
        all.d_ba.push_back(t.d_ba);
        all.in_run.push_back(f->GetParameter(Q_GE_E));
        all.in_run_err.push_back(f->GetParError(Q_GE_E));
        std::cout << "BUDGET " << name << ", side bands' curvature "
                  << std::scientific << std::setprecision(2) << g_sideband_curv
                  << " +- " << g_sideband_curv_err << " /keV^2 (" << std::fixed
                  << std::setprecision(1)
                  << g_sideband_curv / g_sideband_curv_err << " sigma)"
                  << std::endl;
      }
      if (v == V_KAPPA_FREE) {
        all.kappa.push_back(f->GetParameter(Q_KAPPA));
        all.kappa_err.push_back(f->GetParError(Q_KAPPA));
      }
      std::cout << "BUDGET " << name << ", " << VARIANT_NAMES[v] << ": Ge "
                << std::fixed << std::setprecision(4) << t.e << " +/- "
                << std::setprecision(1) << 1000 * t.err << " eV (in-run "
                << std::setprecision(4) << f->GetParameter(Q_GE_E) << " +/- "
                << std::setprecision(1) << 1000 * f->GetParError(Q_GE_E)
                << " eV), gain " << std::setprecision(5) << t.gain
                << ", Pb Ka2 " << std::showpos << std::setprecision(1)
                << 1000 * t.ka2_residual << " eV, Kb1 " << 1000 * t.kb1_residual
                << std::noshowpos << " eV, chi2/ndf " << std::setprecision(2)
                << f->GetChisquare() / f->GetNDF() << ", Cd Kb escape / Ge "
                << std::setprecision(3)
                << f->GetParameter(Q_ESC_A) /
                       (f->GetParameter(Q_GE_A) *
                        CountsPerCore(f->GetParameters() + Q_STEP))
                << " (of the capture line " << std::setprecision(4)
                << f->GetParameter(Q_ESC_A) / g_capture_counts << ")"
                << std::setprecision(3) << ", Pb Ka2/Ka1 "
                << f->GetParameter(Q_KA2_R) << " (pair "
                << ((f->GetNpar() > N_Q && !g_pair_pb_shared)
                        ? f->GetParameter(P_KA2_R)
                        : -1.0)
                << "), step " << f->GetParameter(Q_STEP) << ", low exp "
                << f->GetParameter(Q_LOW_EXP) << " x "
                << f->GetParameter(Q_LOW_EXP_DECAY) << " sigma, continuum "
                << std::setprecision(1) << Bkg(g_lo, f->GetParameters())
                << " -> " << Bkg(g_hi, f->GetParameters()) << std::endl;
      if (v == V_NOMINAL) {
        DrawInRun(h, f,
                  Form("psi_cdte_ge_10%02d_slice_%.0f_%.0fns", GE_DAYS[d],
                       RISE_SLICE_LO[s], RISE_SLICE_HI[s]),
                  Form("10/%02d, rise time %.1f-%.1f ns, Ge runs", GE_DAYS[d],
                       RISE_SLICE_LO[s], RISE_SLICE_HI[s]));
        TString figure = Form("cdte_fit_10%02d_%.0f_%.0fns", GE_DAYS[d],
                              RISE_SLICE_LO[s], RISE_SLICE_HI[s]);
        TString figure_label =
            Form("Ge runs, 10/%02d, rise %.1f-%.1f ns", GE_DAYS[d],
                 RISE_SLICE_LO[s], RISE_SLICE_HI[s]);
        CellTransfer transfer = {&lines[d][s], t.gain};
        TH1D *calibrated = FillRise(
            OfDay(GeRuns(), GE_DAYS[d]), Form("budget_calibrated%d", cell),
            RISE_SLICE_LO[s], RISE_SLICE_HI[s], CalibratedEnergy, &transfer);
        DrawCellFigure(calibrated, f, lines[d][s], t.gain, t.e, figure,
                       figure_label, FIGURE_LETTER_W, "");
        DrawCellFigure(calibrated, f, lines[d][s], t.gain, t.e, figure,
                       figure_label, FIGURE_DISSERTATION_W, "wide_");
        delete calibrated;
      }
      delete f;
    }
    ApplyVariant(V_NOMINAL, s);
    delete h;
    delete h_pair;
  }

  Budget narrow = Summarize(Form("rise <= %.1f ns", CHECK_MAX_RISE_NS), all,
                            CHECK_MAX_RISE_NS);
  Budget b = Summarize(Form("rise < %.0f ns", BUDGET_MAX_RISE_NS), all,
                       BUDGET_MAX_RISE_NS);
  FinalResult result = Finalize(all, b, narrow);
  PlotGeVsRise(all, b.mean, result.total);
  WriteResult(project_root + "/results/cdte_ge.result", result);
}
