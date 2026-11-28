// Final-budget combiner for the Ge-73 gamma energy.
//
// Reads the per-run rows written by CalibrateAndFit.cpp:
//   method(insitu|direct) ge_mu fit_err cal_err bkg_err chi2 gain_err
//   cal_off sys_err anchor_err cont_err label
//
// The quoted value is the BLUE of every run of both methods: Method 1
// (in-situ, 01/13) and Method 2 (the direct fit of the no-shield run, 01/15,
// with its own systematics: the Ge tail held or free in sys_err, the continuum
// linear or quadratic in cont_err). The
// calibration is split into its correlated (Am reference) and independent
// (signal-run Pb pin) parts, and the transfer model (gain against offset, from
// a second result set; each run at the midpoint of the two, half the difference
// charged) is a third correlated part. The 95.902 keV escapes are a fourth:
// every run's escape fractions moved up and down by their measured uncertainty
// (two more result sets), half the difference charged, correlated between all
// runs since every run takes the same measured fractions. The correction itself
// (from a result set without the escapes) is printed, not charged. The quoted
// uncertainty is the BLUE's, scaled by sqrt(chi2/ndf) when the runs scatter
// more than their errors allow. The published budget's outlier removal (the
// BLUE without its highest run, its lowest, or both) is printed as a check,
// not charged: each shift beside what statistics alone give it, which the
// BLUE's error already holds. Method 1 alone and the uncorrelated weighted
// mean are printed for comparison.
//
// The calibration term is reported as offset (+) multiplicative. Offset is the
// calibration error at its best-constrained energy (cal_off, the intercept
// error at the pivot for a straight line); multiplicative is the rest: the
// growth of the calibration error from that energy to the Ge line, plus the
// gain transfer, which is a pure scale factor. offset^2 + mult^2 = cal^2 per
// run, and the combined columns are the same sums taken with the BLUE
// weights.
#include "Constants.hpp"
#include "InitUtils.hpp"
#include <RtypesCore.h>
#include <TString.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <vector>

// Fit-quality cut on the in-situ fits. chi2/ndf carries no information about
// where mu landed, so it cannot bias the result. A rejected run drops out of
// Method 1; no in-situ run also has a direct row.
const Double_t INSITU_CHI2_MAX = 3.0;

struct Row {
  TString method;
  TString label;
  Double_t mu = 0, fit_err = 0, cal_err = 0, bkg_err = 0, chi2 = 0;
  Double_t gain_err = 0, cal_off = 0, sys_err = 0;
  // The direct fit's continuum systematic: its Ge on a quadratic continuum
  // minus on the line.
  Double_t cont_err = 0;
  // The signal-run Pb anchor's offset error, part of cal_err but independent
  // between runs.
  Double_t anchor_err = 0;
  // The row's Ge under the alternative transfer model minus this one; one
  // modelling choice, so fully correlated between the rows it moves.
  Double_t model_shift = 0;
  // The escape systematic: half this row's Ge with the escape fractions moved
  // up minus with them moved down; fully correlated between the rows.
  Double_t escape_shift = 0;
  // The escape correction, this row's Ge with the escapes minus without;
  // printed, not charged.
  Double_t escape_correction = 0;
};

std::vector<Row> ReadResult(const TString &path) {
  std::vector<Row> rows;
  std::ifstream in(path.Data());
  if (!in.is_open()) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    return rows;
  }
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::vector<std::string> tok;
    std::string t;
    while (ss >> t)
      tok.push_back(t);
    // method, then the numeric columns, then the label; cal_off, sys_err,
    // anchor_err and cont_err were added later and are read as 0 from a file
    // that predates them.
    if (tok.size() < 8)
      continue;
    Row r;
    r.method = tok[0].c_str();
    r.label = tok.back().c_str();
    r.mu = std::atof(tok[1].c_str());
    r.fit_err = std::atof(tok[2].c_str());
    r.cal_err = std::atof(tok[3].c_str());
    r.bkg_err = std::atof(tok[4].c_str());
    r.chi2 = std::atof(tok[5].c_str());
    r.gain_err = std::atof(tok[6].c_str());
    r.cal_off = (tok.size() >= 9) ? std::atof(tok[7].c_str()) : 0.0;
    r.sys_err = (tok.size() >= 10) ? std::atof(tok[8].c_str()) : 0.0;
    r.anchor_err = (tok.size() >= 11) ? std::atof(tok[9].c_str()) : 0.0;
    r.cont_err = (tok.size() >= 12) ? std::atof(tok[10].c_str()) : 0.0;
    rows.push_back(r);
  }
  return rows;
}

Double_t WeightedMean(const std::vector<Double_t> &v,
                      const std::vector<Double_t> &e) {
  Double_t sw = 0, swx = 0;
  for (size_t i = 0; i < v.size(); i++) {
    if (e[i] <= 0)
      continue;
    Double_t w = 1.0 / (e[i] * e[i]);
    sw += w;
    swx += w * v[i];
  }
  return (sw > 0) ? swx / sw : 0;
}

// Combined estimate; err already CONTAINS the calibration, never add it again.
struct Blue {
  Double_t mean = 0, err = 0, chi2ndf = 0;
  Double_t scale = 1;
  std::vector<Double_t> w;
  Int_t n = 0;
  Bool_t valid = kFALSE;
};

Bool_t InvertSym(std::vector<std::vector<Double_t>> &m) {
  Int_t n = (Int_t)m.size();
  std::vector<std::vector<Double_t>> a(n, std::vector<Double_t>(2 * n, 0.0));
  for (Int_t i = 0; i < n; i++) {
    for (Int_t j = 0; j < n; j++)
      a[i][j] = m[i][j];
    a[i][n + i] = 1.0;
  }
  for (Int_t c = 0; c < n; c++) {
    Int_t piv = c;
    for (Int_t r = c + 1; r < n; r++)
      if (std::fabs(a[r][c]) > std::fabs(a[piv][c]))
        piv = r;
    if (std::fabs(a[piv][c]) < 1e-300)
      return kFALSE;
    std::swap(a[c], a[piv]);
    Double_t d = a[c][c];
    for (Int_t j = 0; j < 2 * n; j++)
      a[c][j] /= d;
    for (Int_t r = 0; r < n; r++) {
      if (r == c)
        continue;
      Double_t f = a[r][c];
      if (f == 0.0)
        continue;
      for (Int_t j = 0; j < 2 * n; j++)
        a[r][j] -= f * a[c][j];
    }
  }
  for (Int_t i = 0; i < n; i++)
    for (Int_t j = 0; j < n; j++)
      m[i][j] = a[i][n + j];
  return kTRUE;
}

// BLUE with an explicit covariance V_ij = diag_i^2 d_ij + sum_k c_k,i c_k,j,
// each c_k a fully correlated component. Two here: the Am reference every
// run inherits, and the gain transfer, correlated through that same
// reference. Only fit errors stay on the diagonal.
Blue CombineBlueGen(const std::vector<Double_t> &x,
                    const std::vector<Double_t> &diag,
                    const std::vector<std::vector<Double_t>> &corr) {
  Blue b;
  Int_t n = (Int_t)x.size();
  if (n == 0)
    return b;
  std::vector<std::vector<Double_t>> V(n, std::vector<Double_t>(n, 0.0));
  for (Int_t i = 0; i < n; i++) {
    V[i][i] += diag[i] * diag[i];
    for (Int_t j = 0; j < n; j++)
      for (size_t k = 0; k < corr.size(); k++)
        V[i][j] += corr[k][i] * corr[k][j];
  }
  if (!InvertSym(V))
    return b;
  Double_t A = 0, B = 0;
  b.w.assign(n, 0.0);
  for (Int_t i = 0; i < n; i++)
    for (Int_t j = 0; j < n; j++) {
      A += V[i][j];
      B += V[i][j] * x[j];
      b.w[i] += V[i][j];
    }
  if (!(A > 0))
    return b;
  for (Int_t i = 0; i < n; i++)
    b.w[i] /= A;
  b.n = n;
  b.mean = B / A;
  Double_t chi2 = 0;
  for (Int_t i = 0; i < n; i++)
    for (Int_t j = 0; j < n; j++)
      chi2 += (x[i] - b.mean) * V[i][j] * (x[j] - b.mean);
  b.chi2ndf = (n > 1) ? chi2 / (n - 1) : 0;
  Double_t scale = (b.chi2ndf > 1.0) ? std::sqrt(b.chi2ndf) : 1.0;
  b.scale = scale;
  b.err = std::sqrt(1.0 / A) * scale;
  b.valid = kTRUE;
  return b;
}

std::set<TString> KeptInsituLabels(const std::vector<Row> &rows) {
  std::set<TString> kept;
  for (size_t i = 0; i < rows.size(); i++) {
    const Row &r = rows[i];
    if (r.method != "insitu")
      continue;
    if (r.chi2 > INSITU_CHI2_MAX) {
      std::cout << "  [cut] in-situ row " << r.label << " fails chi2/ndf > "
                << INSITU_CHI2_MAX << "; dropped" << std::endl;
      continue;
    }
    kept.insert(r.label);
  }
  return kept;
}

// One combination over the rows the mode selects.
// mode 0 = in-situ only, 1 = in-situ + direct, 2 = direct only.
// err ALREADY CONTAINS the calibration; never add a calibration term again.
struct Combination {
  Double_t mean = 0, err = 0, chi2ndf = 0;
  // Exact decomposition of err^2 with the BLUE weights:
  // stat^2 + offset^2 + mult^2 + sys^2 + continuum^2 + model^2 + escape^2 =
  // err^2.
  Double_t stat_part = 0, off_part = 0, mult_part = 0, sys_part = 0;
  Double_t continuum_part = 0, model_part = 0, escape_part = 0;
  // Each combined run: its label, BLUE weight, Ge and total error (the
  // square root of its covariance diagonal).
  std::vector<TString> labels;
  std::vector<Double_t> weights, values, total_errs;
  // The correlated blocks of the runs, in the same order, and the BLUE error
  // scale, for the covariance with another combination.
  std::vector<std::vector<Double_t>> blocks;
  Double_t scale = 1;
  Int_t n = 0;
  Bool_t valid = kFALSE;
};

// The 01/13 rows share the Am reference calibration; the 01/15 row
// calibrates itself.
Bool_t InAmReferenceGroup(const Row &r) { return r.label.Contains("(01/13)"); }

// The Am reference's part of a row's calibration error, shared by the 01/13
// rows: sqrt(cal^2 - gain^2 - anchor^2).
Double_t AmReferencePart(const Row &r, Bool_t warn) {
  Double_t ref2 = r.cal_err * r.cal_err - r.gain_err * r.gain_err -
                  r.anchor_err * r.anchor_err;
  if (warn && ref2 < -1e-8)
    std::cerr << "WARNING: " << r.label << ": gain and anchor errors exceed "
              << "cal_err by " << std::sqrt(-ref2) * 1000.0 << " eV"
              << std::endl;
  return (ref2 > 0) ? std::sqrt(ref2) : 0.0;
}

Combination Combine(const std::vector<Row> &rows, Int_t mode,
                    const std::set<TString> &kept_insitu) {
  // Error sources per run: fit (independent, diagonal), gain transfer (all
  // measured against the same reference centroids -> correlated), the
  // signal-run Pb anchor (its own run's Pb fit -> independent, diagonal), and
  // the Am reference itself, sqrt(cal^2 - gain^2 - anchor^2) (shared ->
  // correlated).
  // The 15th/16th self-calibrate and inherit no reference, so their
  // calibration goes on the DIAGONAL rather than in a shared block, as do
  // their own systematics (bin phase, residual background, transfer), which
  // are specific to each day.
  // The transfer-model shift is a third correlated block, and the escape
  // fractions' a fourth.
  std::vector<Double_t> mu, diag, c_ref, c_xfer, c_model, c_esc;
  // Per-row offset / multiplicative pieces of the calibration, kept apart from
  // the BLUE inputs so err can be decomposed with the weights afterwards. Rows
  // in the shared block sum coherently; own-calibration rows in quadrature.
  std::vector<Double_t> fit, off, lev, own_off, own_lev, sys, cont;
  std::vector<TString> labels;
  for (size_t i = 0; i < rows.size(); i++) {
    const Row &r = rows[i];
    if (r.method == "insitu") {
      if (mode == 2 || kept_insitu.find(r.label) == kept_insitu.end())
        continue;
    } else if (r.method == "direct") {
      if (mode == 0)
        continue;
    } else {
      continue;
    }
    Bool_t am_ref_group = InAmReferenceGroup(r);
    Double_t g = r.gain_err;
    Double_t a = r.anchor_err;
    Double_t ref = AmReferencePart(r, kTRUE);
    Double_t o = std::min(r.cal_off, ref);
    Double_t l = std::sqrt(std::max(0.0, ref * ref - o * o));
    mu.push_back(r.mu);
    labels.push_back(r.label);
    fit.push_back(r.fit_err);
    sys.push_back(r.sys_err);
    cont.push_back(r.cont_err);
    c_model.push_back(r.model_shift);
    c_esc.push_back(r.escape_shift);
    if (am_ref_group) {
      diag.push_back(std::sqrt(r.fit_err * r.fit_err + r.sys_err * r.sys_err +
                               r.cont_err * r.cont_err + a * a));
      c_ref.push_back(ref);
      c_xfer.push_back(g);
      off.push_back(o);
      lev.push_back(l);
      own_off.push_back(a);
      own_lev.push_back(0.0);
    } else {
      // Own calibration: fold it into the diagonal, contribute to neither
      // shared block.
      diag.push_back(std::sqrt(r.fit_err * r.fit_err + r.cal_err * r.cal_err +
                               r.sys_err * r.sys_err +
                               r.cont_err * r.cont_err));
      c_ref.push_back(0.0);
      c_xfer.push_back(0.0);
      off.push_back(0.0);
      lev.push_back(0.0);
      own_off.push_back(o);
      own_lev.push_back(l);
    }
  }
  Combination v;
  if (mu.empty())
    return v;
  std::vector<std::vector<Double_t>> corr;
  corr.push_back(c_ref);
  corr.push_back(c_xfer);
  corr.push_back(c_model);
  corr.push_back(c_esc);
  Blue b = CombineBlueGen(mu, diag, corr);
  v.blocks = corr;
  v.scale = b.scale;
  v.mean = b.mean;
  v.err = b.err;
  v.chi2ndf = b.chi2ndf;
  v.n = b.n;
  v.valid = b.valid;
  for (Int_t i = 0; i < b.n && b.valid; i++) {
    Double_t var = diag[i] * diag[i];
    for (size_t k = 0; k < corr.size(); k++)
      var += corr[k][i] * corr[k][i];
    v.labels.push_back(labels[i]);
    v.weights.push_back(b.w[i]);
    v.values.push_back(mu[i]);
    v.total_errs.push_back(std::sqrt(var));
  }
  if (b.valid) {
    Double_t stat2 = 0, so = 0, sl = 0, sx = 0, own_o2 = 0, own_l2 = 0;
    Double_t sys2 = 0, cont2 = 0, sm = 0, se = 0;
    for (Int_t i = 0; i < b.n; i++) {
      Double_t wi = b.w[i];
      stat2 += wi * wi * fit[i] * fit[i];
      sys2 += wi * wi * sys[i] * sys[i];
      cont2 += wi * wi * cont[i] * cont[i];
      sm += wi * c_model[i];
      se += wi * c_esc[i];
      so += wi * off[i];
      sl += wi * lev[i];
      sx += wi * c_xfer[i];
      own_o2 += wi * wi * own_off[i] * own_off[i];
      own_l2 += wi * wi * own_lev[i] * own_lev[i];
    }
    v.stat_part = std::sqrt(stat2) * b.scale;
    v.off_part = std::sqrt(so * so + own_o2) * b.scale;
    v.mult_part = std::sqrt(sl * sl + sx * sx + own_l2) * b.scale;
    v.sys_part = std::sqrt(sys2) * b.scale;
    v.continuum_part = std::sqrt(cont2) * b.scale;
    v.model_part = std::fabs(sm) * b.scale;
    v.escape_part = std::fabs(se) * b.scale;
  }
  return v;
}

// The covariance of two combinations over disjoint runs: only the correlated
// blocks tie them (the escape fractions, common to every run).
Double_t CrossCovariance(const Combination &a, const Combination &b) {
  Double_t cov = 0;
  for (size_t k = 0; k < a.blocks.size() && k < b.blocks.size(); k++) {
    Double_t sum_a = 0, sum_b = 0;
    for (size_t i = 0; i < a.weights.size(); i++)
      sum_a += a.weights[i] * a.blocks[k][i];
    for (size_t j = 0; j < b.weights.size(); j++)
      sum_b += b.weights[j] * b.blocks[k][j];
    cov += sum_a * sum_b;
  }
  return cov * a.scale * b.scale;
}

// Each row's value in the partner analysis; false when a row has none, which
// would otherwise enter as a zero shift.
Bool_t PartnerMus(const std::vector<Row> &rows, const std::vector<Row> &partner,
                  const TString &partner_tag, std::vector<Double_t> &mus) {
  mus.clear();
  for (size_t i = 0; i < rows.size(); i++) {
    Int_t match = -1;
    for (size_t j = 0; j < partner.size(); j++)
      if (partner[j].method == rows[i].method &&
          partner[j].label == rows[i].label)
        match = (Int_t)j;
    if (match < 0) {
      std::cerr << "ERROR: no " << rows[i].method << " row '" << rows[i].label
                << "' in " << partner_tag << std::endl;
      return kFALSE;
    }
    mus.push_back(partner[match].mu);
  }
  return kTRUE;
}

Bool_t UsedInBoth(const Row &r, const std::set<TString> &kept) {
  if (r.method == "direct")
    return kTRUE;
  return r.method == "insitu" && kept.find(r.label) != kept.end();
}

// The published budget's robustness check, printed and not charged: the
// both-methods BLUE recomputed without its highest run, without its lowest,
// and without both, and the largest shift from the full combination. Beside
// each shift, the scatter statistics alone give it: a BLUE is the efficient
// estimate, so the subset's mean minus the full one has variance
// var(subset) - var(full), already part of the full BLUE's error.
Double_t LargestOutlierShift(const std::vector<Row> &rows,
                             const std::set<TString> &kept, Double_t central,
                             Double_t central_err) {
  Int_t i_hi = -1, i_lo = -1;
  for (size_t i = 0; i < rows.size(); i++) {
    if (!UsedInBoth(rows[i], kept))
      continue;
    if (i_hi < 0 || rows[i].mu > rows[i_hi].mu)
      i_hi = (Int_t)i;
    if (i_lo < 0 || rows[i].mu < rows[i_lo].mu)
      i_lo = (Int_t)i;
  }
  if (i_hi < 0 || i_lo < 0)
    return 0;
  const char *names[3] = {"without the highest", "without the lowest",
                          "without both"};
  Double_t worst = 0;
  for (Int_t k = 0; k < 3; k++) {
    std::vector<Row> subset;
    for (size_t i = 0; i < rows.size(); i++) {
      Bool_t drop_hi = (k != 1) && (Int_t)i == i_hi;
      Bool_t drop_lo = (k != 0) && (Int_t)i == i_lo;
      if (!drop_hi && !drop_lo)
        subset.push_back(rows[i]);
    }
    Combination c = Combine(subset, 1, kept);
    if (!c.valid)
      continue;
    Double_t delta = c.mean - central;
    Double_t expected =
        std::sqrt(std::max(0.0, c.err * c.err - central_err * central_err));
    TString dropped = (k == 0)   ? rows[i_hi].label
                      : (k == 1) ? rows[i_lo].label
                                 : rows[i_hi].label + ", " + rows[i_lo].label;
    std::cout << "  " << names[k] << " (" << dropped << ") = " << std::fixed
              << std::setprecision(5) << c.mean
              << "   delta = " << std::setprecision(1) << delta * 1000.0
              << " eV, statistics alone +/- " << expected * 1000.0 << " eV"
              << std::endl;
    worst = std::max(worst, std::fabs(delta));
  }
  return worst;
}

// The paper-style cross-check: an error-weighted mean of the same runs with
// every term on the diagonal, no correlations.
Double_t UncorrelatedMean(const std::vector<Row> &rows,
                          const std::set<TString> &kept, Double_t &err) {
  Double_t sw = 0, swx = 0;
  for (size_t i = 0; i < rows.size(); i++) {
    const Row &r = rows[i];
    if (!UsedInBoth(r, kept))
      continue;
    Double_t var = r.fit_err * r.fit_err + r.cal_err * r.cal_err +
                   r.sys_err * r.sys_err + r.cont_err * r.cont_err +
                   r.model_shift * r.model_shift +
                   r.escape_shift * r.escape_shift;
    if (!(var > 0))
      continue;
    sw += 1.0 / var;
    swx += r.mu / var;
  }
  err = (sw > 0) ? std::sqrt(1.0 / sw) : 0;
  return (sw > 0) ? swx / sw : 0;
}

// ------------------------------------------------- the covariance tables

// Production's result set: only its combination writes the dissertation's
// tables.
const char *const PRODUCTION_TAG = "tau20_sigpb_esc_pxday";
const TString COVARIANCE_TABLE_DIR =
    TString(gSystem->HomeDirectory()) +
    "/Dissertation/chapters/chapter_ge_recoils/figures/";

// A run's name in the dissertation's tables, as GainMatchingTable.cpp names
// it.
TString RunDisplayName(const TString &label) {
  if (label.Contains("Cu_Shield_Signal_10%"))
    return "Cu shield, 10\\%, day~1";
  if (label.Contains("Cd_Shield_Signal_10%"))
    return "Cd shield, 10\\%, day~1";
  if (label.Contains("Cd_Shield_Signal_25%"))
    return "Cd shield, 25\\%, day~1";
  if (label.Contains("No_Shield_Signal_5%"))
    return "No shield, 5\\%, day~2";
  return label;
}

// An uncertainty in eV for a table cell, "---" where the run has none; a
// correlated shift keeps its sign, which sets its correlations' signs.
TString EvCell(Double_t kev, Bool_t keep_sign) {
  if (kev == 0)
    return "---";
  return Form(keep_sign ? "$%+.1f$" : "%.1f", kev * 1000.0);
}

void EchoFile(const TString &path) {
  std::cout << "Wrote " << path << std::endl;
  std::ifstream written(path.Data());
  std::string line;
  while (std::getline(written, line))
    std::cout << line << std::endl;
}

// The BLUE's covariance, V_ij = delta_ij D_i^2 + sum_k c_k,i c_k,j, as two
// tables: each run's components (the uncorrelated ones whose quadrature sum
// is D_i, and the signed shifts c_k of the fully correlated ones), and each
// run's total uncertainty sqrt(V_ii), the correlation matrix and the weights.
void WriteCovarianceTables(const std::vector<Row> &rows,
                           const std::set<TString> &kept,
                           const Combination &both) {
  std::vector<Row> used;
  for (size_t i = 0; i < rows.size(); i++)
    if (UsedInBoth(rows[i], kept))
      used.push_back(rows[i]);
  if ((Int_t)used.size() != both.n) {
    std::cerr << "ERROR: " << used.size() << " rows against " << both.n
              << " combined runs; no covariance tables" << std::endl;
    return;
  }
  for (Int_t i = 0; i < both.n; i++)
    if (used[i].label != both.labels[i]) {
      std::cerr << "ERROR: row " << used[i].label << " against combined run "
                << both.labels[i] << "; no covariance tables" << std::endl;
      return;
    }
  Bool_t has_gain_transfer = kFALSE;
  for (Int_t i = 0; i < both.n; i++)
    if (InAmReferenceGroup(used[i]) && used[i].gain_err != 0)
      has_gain_transfer = kTRUE;

  const TString components_path =
      COVARIANCE_TABLE_DIR + "czt_blue_components_table.tex";
  std::ofstream out(components_path.Data());
  if (!out) {
    std::cerr << "ERROR: cannot write " << components_path << std::endl;
    return;
  }
  out << "% Written by UM-ANSG 73Ge/czt/CombineGeResult.cpp; edit that, not "
         "this file."
      << std::endl;
  out << "% For the caption: each run's uncertainty components in eV. The "
         "uncorrelated ones (the fit; the run's own calibration, the signal "
         "run's Pb anchor on day 1 and the whole calibration on day 2; the day "
         "2 tail and continuum models) add in quadrature to the covariance "
         "diagonal. Each correlated one is a signed shift c_i, fully "
         "correlated between the runs, adding c_i c_j to every element: the Am "
         "reference calibration the day 1 runs share, half the difference of "
         "the two transfer models, and half the difference of the escape "
         "fractions moved up and down."
      << std::endl;
  const Int_t n_correlated = has_gain_transfer ? 4 : 3;
  out << "\\small" << std::endl;
  out << "\\setlength{\\tabcolsep}{4pt}" << std::endl;
  out << "\\begin{tabular}{@{}lcccc" << (has_gain_transfer ? "cccc" : "ccc")
      << "@{}}" << std::endl;
  out << "\\toprule" << std::endl;
  out << " & \\multicolumn{4}{c}{Uncorrelated [eV]} & \\multicolumn{"
      << n_correlated << "}{c}{Correlated [eV]} \\\\" << std::endl;
  out << "\\cmidrule(lr){2-5}\\cmidrule(lr){6-" << 5 + n_correlated << "}"
      << std::endl;
  out << "Run & Fit & Calibration & Tail & Continuum & Am reference"
      << (has_gain_transfer ? " & Gain transfer" : "")
      << " & Transfer model & Escape fractions \\\\" << std::endl;
  out << "\\midrule" << std::endl;
  for (Int_t i = 0; i < both.n; i++) {
    const Row &r = used[i];
    const Bool_t am_ref_group = InAmReferenceGroup(r);
    const Double_t own_calibration = am_ref_group ? r.anchor_err : r.cal_err;
    const Double_t am_reference =
        am_ref_group ? AmReferencePart(r, kFALSE) : 0.0;
    out << RunDisplayName(r.label) << " & " << EvCell(r.fit_err, kFALSE)
        << " & " << EvCell(own_calibration, kFALSE) << " & "
        << EvCell(r.sys_err, kFALSE) << " & " << EvCell(r.cont_err, kFALSE)
        << " & " << EvCell(am_reference, kTRUE);
    if (has_gain_transfer)
      out << " & " << EvCell(am_ref_group ? r.gain_err : 0.0, kTRUE);
    out << " & " << EvCell(r.model_shift, kTRUE) << " & "
        << EvCell(r.escape_shift, kTRUE) << " \\\\" << std::endl;
  }
  out << "\\bottomrule" << std::endl;
  out << "\\end{tabular}" << std::endl;
  out.close();
  EchoFile(components_path);

  const TString correlation_path =
      COVARIANCE_TABLE_DIR + "czt_blue_correlation_table.tex";
  std::ofstream table(correlation_path.Data());
  if (!table) {
    std::cerr << "ERROR: cannot write " << correlation_path << std::endl;
    return;
  }
  table << "% Written by UM-ANSG 73Ge/czt/CombineGeResult.cpp; edit that, not "
           "this file."
        << std::endl;
  table << Form("%% For the caption: each run's total uncertainty sigma_i, "
                "the square root of the covariance diagonal; the correlation "
                "coefficients V_ij / (sigma_i sigma_j); and the BLUE weights. "
                "The combination's chi2/ndf is %.2f, so its error is not "
                "scaled.",
                both.chi2ndf)
        << std::endl;
  table << "\\small" << std::endl;
  table << "\\setlength{\\tabcolsep}{4pt}" << std::endl;
  table << "\\begin{tabular}{@{}lc";
  for (Int_t j = 0; j < both.n; j++)
    table << "c";
  table << "c@{}}" << std::endl;
  table << "\\toprule" << std::endl;
  table << " & & \\multicolumn{" << both.n << "}{c}{Correlation} & \\\\"
        << std::endl;
  table << "\\cmidrule(lr){3-" << 2 + both.n << "}" << std::endl;
  table << "Run & $\\sigma_i$ [eV]";
  for (Int_t j = 0; j < both.n; j++)
    table << " & (" << j + 1 << ")";
  table << " & Weight \\\\" << std::endl;
  table << "\\midrule" << std::endl;
  for (Int_t i = 0; i < both.n; i++) {
    table << "(" << i + 1 << ") " << RunDisplayName(both.labels[i])
          << Form(" & %.1f", both.total_errs[i] * 1000.0);
    for (Int_t j = 0; j < both.n; j++) {
      if (i == j) {
        table << " & 1";
        continue;
      }
      Double_t covariance = 0;
      for (size_t k = 0; k < both.blocks.size(); k++)
        covariance += both.blocks[k][i] * both.blocks[k][j];
      table << Form(" & $%.2f$",
                    covariance / (both.total_errs[i] * both.total_errs[j]));
    }
    table << Form(" & %.2f", both.weights[i]) << " \\\\" << std::endl;
  }
  table << "\\bottomrule" << std::endl;
  table << "\\end{tabular}" << std::endl;
  table.close();
  EchoFile(correlation_path);
}

// tag: the RESULT_TAG the rows were written with (results/ge_<tag>.result).
// alt_tag: the same analysis under the other transfer model (offset against
// gain, which no line inside the calibrated range can decide); each run is
// quoted at the midpoint of the two, half the difference entering as a fully
// correlated systematic. "" leaves it out.
// escape_up_tag, escape_down_tag: the same analysis with every run's escape
// fractions moved up and down by their measured uncertainty
// (ESCAPE_FRACTIONS=up, down); half of each run's difference enters as a
// fully correlated systematic. "" leaves it out.
// escape_tag: the same analysis without the 95.902 keV escapes; each run's
// correction (its Ge with them minus without) is printed. "" leaves it out.
void CombineGeResult(
    const char *tag = PRODUCTION_TAG,
    const char *alt_tag = "tau20_sigpb_esc_oxfer_pxday",
    const char *escape_up_tag = "tau20_sigpb_esc_escup_pxday",
    const char *escape_down_tag = "tau20_sigpb_esc_escdn_pxday",
    const char *escape_tag = "tau20_sigpb_pxday") {
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  std::vector<Row> rows =
      ReadResult(project_root + "/results/ge_" + TString(tag) + ".result");
  if (rows.empty()) {
    std::cerr << "No results for tag '" << tag
              << "'; run CalibrateAndFit.cpp first." << std::endl;
    return;
  }
  if (alt_tag && *alt_tag) {
    std::vector<Row> alt = ReadResult(project_root + "/results/ge_" +
                                      TString(alt_tag) + ".result");
    std::vector<Double_t> alt_mus;
    if (!PartnerMus(rows, alt, alt_tag, alt_mus))
      return;
    for (size_t i = 0; i < rows.size(); i++)
      rows[i].model_shift = alt_mus[i] - rows[i].mu;
    std::cout << "Transfer model, " << alt_tag << " - " << tag << " [eV]:";
    for (size_t i = 0; i < rows.size(); i++)
      std::cout << "  " << rows[i].label << " " << std::fixed
                << std::setprecision(1) << rows[i].model_shift * 1000.0;
    std::cout << std::endl;
  }
  if (escape_up_tag && *escape_up_tag && escape_down_tag && *escape_down_tag) {
    std::vector<Row> up = ReadResult(project_root + "/results/ge_" +
                                     TString(escape_up_tag) + ".result");
    std::vector<Row> down = ReadResult(project_root + "/results/ge_" +
                                       TString(escape_down_tag) + ".result");
    std::vector<Double_t> up_mus, down_mus;
    if (!PartnerMus(rows, up, escape_up_tag, up_mus) ||
        !PartnerMus(rows, down, escape_down_tag, down_mus))
      return;
    for (size_t i = 0; i < rows.size(); i++)
      rows[i].escape_shift = 0.5 * (up_mus[i] - down_mus[i]);
    std::cout << "Escape fractions, half of " << escape_up_tag << " - "
              << escape_down_tag << " [eV]:";
    for (size_t i = 0; i < rows.size(); i++)
      std::cout << "  " << rows[i].label << " " << std::fixed
                << std::setprecision(1) << rows[i].escape_shift * 1000.0;
    std::cout << std::endl;
  }
  if (escape_tag && *escape_tag) {
    std::vector<Row> without = ReadResult(project_root + "/results/ge_" +
                                          TString(escape_tag) + ".result");
    std::vector<Double_t> without_mus;
    if (!PartnerMus(rows, without, escape_tag, without_mus))
      return;
    for (size_t i = 0; i < rows.size(); i++)
      rows[i].escape_correction = rows[i].mu - without_mus[i];
    std::cout << "Escape correction (not charged), " << tag << " - "
              << escape_tag << " [eV]:";
    for (size_t i = 0; i < rows.size(); i++)
      std::cout << "  " << rows[i].label << " " << std::fixed
                << std::setprecision(1) << rows[i].escape_correction * 1000.0;
    std::cout << std::endl;
  }
  // The transfer can be a gain, an offset, or any mix of the two; pinned on
  // its own Pb lines, a run's Ge lies between the two pure models for every
  // mix. Each run is quoted at their midpoint with half their difference as
  // the systematic (after the escape correction above, which is taken on the
  // production run itself).
  if (alt_tag && *alt_tag) {
    for (size_t i = 0; i < rows.size(); i++) {
      rows[i].mu += 0.5 * rows[i].model_shift;
      rows[i].model_shift *= 0.5;
    }
    std::cout << "Each run at the midpoint of " << tag << " and " << alt_tag
              << ", half their difference charged" << std::endl;
  }

  // bkg_err is |cal(precal Ge) - postcal Ge|, how far the calibrated in-situ
  // fit moves Ge from the raw fit's value mapped through the calibration: a
  // diagnostic, printed, never in the budget.
  std::vector<Double_t> all_be, all_fe;
  for (size_t i = 0; i < rows.size(); i++) {
    all_be.push_back(rows[i].bkg_err);
    all_fe.push_back(rows[i].fit_err);
  }
  Double_t background_sys = WeightedMean(all_be, all_fe);
  std::cout << std::fixed << std::setprecision(4);

  std::set<TString> kept = KeptInsituLabels(rows);
  Combination rs = Combine(rows, 2, kept);

  // TWO MEASUREMENTS OF THE SAME QUANTITY, on disjoint datasets and with
  // different calibrations, backgrounds and treatments of the Pb lines, tied
  // only by the shared escape fractions. Their agreement is the analysis's
  // main internal check.
  std::cout << std::endl;
  std::cout << "===== Two measurements of E(Ge-73) =====" << std::endl;
  Combination in_only = Combine(rows, 0, kept);
  if (in_only.valid)
    std::cout << "  Method 1  in-situ simultaneous fit    (" << in_only.n
              << " datasets, 01/13): " << in_only.mean << " +/- " << in_only.err
              << " keV" << std::endl;
  if (rs.valid)
    std::cout << "  Method 2  direct no-shield fit       (" << rs.n
              << " datasets, 01/15): " << rs.mean << " +/- " << rs.err << " keV"
              << std::endl;
  if (in_only.valid && rs.valid) {
    Double_t diff = std::fabs(in_only.mean - rs.mean);
    Double_t ddiff2 = in_only.err * in_only.err + rs.err * rs.err -
                      2.0 * CrossCovariance(in_only, rs);
    Double_t ddiff = std::sqrt(std::max(ddiff2, 0.0));
    std::cout << "  ---> they agree to " << diff * 1000.0 << " eV, against "
              << ddiff * 1000.0 << " eV on the difference ("
              << std::setprecision(2) << (ddiff > 0 ? diff / ddiff : 0)
              << " sigma)" << std::setprecision(4) << std::endl;
  }
  std::cout << "  [diag] |cal(pre)-post| = " << background_sys
            << "  (post-cal drift from seed; NOT in any budget)" << std::endl;

  Combination both = Combine(rows, 1, kept);
  std::cout << std::endl;
  std::cout << "========== Both methods, BLUE ==========" << std::endl;
  std::cout << std::fixed << std::setprecision(5);
  if (both.valid) {
    std::cout << "  n=" << both.n << "  mean " << both.mean << "  err "
              << both.err << "  chi2/ndf " << std::setprecision(2)
              << both.chi2ndf << std::setprecision(5) << std::endl;
    std::cout << "  split of err with the BLUE weights: stat " << both.stat_part
              << " (+) cal offset " << both.off_part
              << " (+) cal multiplicative " << both.mult_part
              << " (+) systematics: Ge tail " << both.sys_part
              << " (+) direct-fit continuum " << both.continuum_part
              << " (+) transfer model " << both.model_part
              << " (+) escape fractions " << both.escape_part << std::endl;
    std::cout
        << "  per run: BLUE weight, Ge - mean, and that in its own total error"
        << std::endl;
    for (Int_t i = 0; i < both.n; i++)
      std::cout << "    " << std::left << std::setw(46) << both.labels[i]
                << std::right << std::setprecision(4) << std::setw(7)
                << both.weights[i] << std::setprecision(1) << std::setw(8)
                << (both.values[i] - both.mean) * 1000.0 << " eV"
                << std::setprecision(2) << std::setw(7)
                << (both.values[i] - both.mean) / both.total_errs[i] << " sigma"
                << std::endl;
    std::cout << std::setprecision(5);
  }

  std::cout << std::endl;
  std::cout << "----- outlier check (printed, not charged) -----" << std::endl;
  Double_t largest_shift =
      both.valid ? LargestOutlierShift(rows, kept, both.mean, both.err) : 0;
  Double_t plain_err = 0;
  Double_t plain = UncorrelatedMean(rows, kept, plain_err);

  std::cout << std::endl;
  std::cout << "========== FINAL: Ge-73 gamma energy ==========" << std::endl;
  std::cout << std::setprecision(4);
  std::cout << "  QUOTED = BLUE of both methods' runs" << std::endl;
  std::cout << "  E = " << both.mean << " +/- " << both.err
            << " keV  (chi2/ndf " << std::setprecision(2) << both.chi2ndf
            << ", error scale " << both.scale << "; largest outlier shift "
            << std::setprecision(1) << largest_shift * 1000.0
            << " eV, not charged)" << std::endl;
  std::cout << std::setprecision(4);
  std::cout << "  [uncorrelated weighted mean] " << plain << " +/- "
            << plain_err << " keV" << std::endl;
  if (in_only.valid)
    std::cout << "  [Method 1 alone] " << in_only.mean << " +/- " << in_only.err
              << " keV" << std::endl;
  std::cout << "  ENSDF 68.752(7)" << std::endl;

  // Comparison table in the collaborator's format: Eg in keV, uncertainties in
  // eV. Offset^2 + Mult.^2 = cal^2, see the file-top note for the definition;
  // Sys. is the direct rows' own systematic (the Ge tail), Model the
  // transfer-model shift and Esc. the escape-fraction systematic. Syst. is a
  // run's systematics together, sys (+) model (+) esc, the paper's per-run
  // column, and Total = fit (+) cal (+) Syst.; the combined row is the quoted
  // BLUE.
  std::cout << std::endl;
  std::cout << "----- Comparison table (Eg keV, uncertainties eV) -----"
            << std::endl;
  std::cout << "  (offset = cal error at its best-constrained energy; mult. = "
               "its growth to the Ge line + gain transfer; cal. = the two in "
               "quadrature)"
            << std::endl;
  std::cout << std::left << std::setw(46) << "Run" << std::right
            << std::setw(10) << "Eg[keV]" << std::setw(8) << "Fit"
            << std::setw(8) << "Offset" << std::setw(8) << "Mult."
            << std::setw(8) << "Cal." << std::setw(8) << "Sys." << std::setw(8)
            << "Cont." << std::setw(8) << "Model" << std::setw(8) << "Esc."
            << std::setw(8) << "Syst." << std::setw(8) << "Total" << std::endl;
  for (size_t i = 0; i < rows.size(); i++) {
    if (rows[i].method != "insitu" && rows[i].method != "direct")
      continue;
    Double_t fit_ev = rows[i].fit_err * 1000.0;
    Double_t cal_ev = rows[i].cal_err * 1000.0;
    Double_t sys_ev = rows[i].sys_err * 1000.0;
    Double_t cont_ev = rows[i].cont_err * 1000.0;
    Double_t model_ev = rows[i].model_shift * 1000.0;
    Double_t esc_ev = rows[i].escape_shift * 1000.0;
    // With the signal-run anchor, the offset is that run's own.
    Double_t off_ev = (rows[i].anchor_err > 0)
                          ? rows[i].anchor_err * 1000.0
                          : std::min(rows[i].cal_off * 1000.0, cal_ev);
    Double_t mult_ev =
        std::sqrt(std::max(0.0, cal_ev * cal_ev - off_ev * off_ev));
    Double_t syst_ev = std::sqrt(sys_ev * sys_ev + cont_ev * cont_ev +
                                 model_ev * model_ev + esc_ev * esc_ev);
    Double_t tot_ev =
        std::sqrt(fit_ev * fit_ev + cal_ev * cal_ev + syst_ev * syst_ev);
    std::cout << std::left << std::setw(46) << rows[i].label << std::right
              << std::fixed << std::setprecision(5) << std::setw(10)
              << rows[i].mu << std::setprecision(2) << std::setw(8) << fit_ev
              << std::setw(8) << off_ev << std::setw(8) << mult_ev
              << std::setw(8) << cal_ev << std::setw(8) << sys_ev
              << std::setw(8) << cont_ev << std::setw(8) << model_ev
              << std::setw(8) << esc_ev << std::setw(8) << syst_ev
              << std::setprecision(1) << std::setw(8) << tot_ev << std::endl;
  }
  Double_t both_syst_ev =
      1000.0 * std::sqrt(both.sys_part * both.sys_part +
                         both.continuum_part * both.continuum_part +
                         both.model_part * both.model_part +
                         both.escape_part * both.escape_part);
  std::cout << std::left << std::setw(46) << "COMBINED (both methods, BLUE)"
            << std::right << std::fixed << std::setprecision(5) << std::setw(10)
            << both.mean << std::setprecision(2) << std::setw(8)
            << both.stat_part * 1000.0 << std::setw(8) << both.off_part * 1000.0
            << std::setw(8) << both.mult_part * 1000.0 << std::setw(8)
            << 1000.0 * std::sqrt(both.off_part * both.off_part +
                                  both.mult_part * both.mult_part)
            << std::setw(8) << both.sys_part * 1000.0 << std::setw(8)
            << both.continuum_part * 1000.0 << std::setw(8)
            << both.model_part * 1000.0 << std::setw(8)
            << both.escape_part * 1000.0 << std::setw(8) << both_syst_ev
            << std::setprecision(1) << std::setw(8) << both.err * 1000.0
            << std::endl;

  // The quoted value and its budget, for evaluation/RecommendedValue.cpp and
  // the write-up.
  if (!both.valid)
    return;
  const TString result_path = project_root + "/results/czt_ge.result";
  std::ofstream out(result_path.Data());
  out << "# Written by czt/CombineGeResult.cpp from results/ge_" << tag
      << ".result and its partners. keV." << std::endl;
  out << std::fixed << std::setprecision(7);
  out << "energy " << both.mean << std::endl;
  out << "energy_err " << both.err << std::endl;
  out << "statistical " << both.stat_part << std::endl;
  out << "calibration_offset " << both.off_part << std::endl;
  out << "calibration_gain " << both.mult_part << std::endl;
  out << "direct_fit_tail " << both.sys_part << std::endl;
  out << "direct_fit_continuum " << both.continuum_part << std::endl;
  out << "transfer_model " << both.model_part << std::endl;
  out << "escape_fractions " << both.escape_part << std::endl;
  out << "blue_chi2_ndf " << both.chi2ndf << std::endl;
  std::cout << "Wrote " << result_path << std::endl;
  if (TString(tag) == PRODUCTION_TAG)
    WriteCovarianceTables(rows, kept, both);
}
