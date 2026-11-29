// The 95.902 keV capture line in the Ge runs against the same day's no-Ge Pb
// runs: a check on the escapes GeBudget.cpp holds to that line. The escapes
// are held at a fraction of the capture line's whole count (CdTeAnalysis.hpp,
// CD_KB_ESCAPE_FRACTION) measured in the no-Ge runs, and in the Ge runs that
// count would be too high if the Ge target added counts under the line, for
// instance the backscatter of its activation lines (75mGe 139.68 keV, 48 s,
// backscattered to about 90 keV; 77mGe 159.70 keV, 53 s, to about 98 keV).
// Per day, rise < 281 ns as the result: the no-Ge runs' events stretched to
// put their capture line on the Ge runs', both spectra scaled to the capture
// line's peak, overlaid over the capture fit's window with their difference,
// and over 60-220 keV on a log axis, where the activation lines themselves
// would show. Prints each spectrum's capture line (width, whole count, and
// whole count per count at its peak) and the activation lines' counts.
//
// Usage: root -b -q 'CaptureOverlay.cpp+'. Writes plots/cdte/capture_overlay.
#include "CdTeAnalysis.hpp"
#include "FigureStyle.hpp"

#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>

namespace CdTeCaptureOverlay {

using namespace CdTe;

const Double_t E_MAX = 220.0;
// The spectra are scaled to match within this of the capture line's centroid.
const Double_t PEAK_HALF_WIDTH = 0.4;
// The capture fit's window (CdTeAnalysis.hpp, FitCaptureLine) and a margin.
const Double_t ZOOM_LO = 86.0, ZOOM_HI = 102.0;
const Int_t ZOOM_REBIN = 2, WIDE_REBIN = 8;
const Double_t WIDE_LO = 60.0, WIDE_HI = E_MAX;

const Int_t N_ACTIVATION = 3;
const Double_t ACTIVATION_KEV[N_ACTIVATION] = {139.68, 159.70, 174.95};
const char *const ACTIVATION_NAME[N_ACTIVATION] = {
    "75mGe 139.68 keV", "77mGe 159.70 keV", "70Ge(n,g) 174.95 keV"};
// The in-run fit's window, where 174.95 keV's Compton edge (71.1 keV) would
// sit, the no-Ge runs scaled there to the Pb K-alpha1 peak.
const Double_t WINDOW_LO = 60.0, WINDOW_HI = 90.0;
const Double_t PB_KA1_LO = 74.6, PB_KA1_HI = 75.4;
const Double_t COMPTON_EDGE_174_KEV = 71.1;

Double_t Stretch(Double_t e, const void *context) {
  return e * *static_cast<const Double_t *>(context);
}

Double_t Counts(TH1D *h, Double_t lo, Double_t hi) {
  return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6));
}

// The counts in [lo, hi] over the straight line through side bands of the
// same width either side, and their Poisson error.
Double_t LineCounts(TH1D *h, Double_t lo, Double_t hi, Double_t &err) {
  const Double_t width = hi - lo;
  Double_t left = Counts(h, lo - width, lo);
  Double_t right = Counts(h, hi, hi + width);
  Double_t in = Counts(h, lo, hi);
  err = TMath::Sqrt(in + 0.25 * (left + right));
  return in - 0.5 * (left + right);
}

PeakFit Capture(TH1D *h, const TString &tag, const TString &label) {
  PeakFit fit = FitCaptureLine(h, tag);
  Double_t peak = Counts(h, fit.mu - PEAK_HALF_WIDTH, fit.mu + PEAK_HALF_WIDTH);
  std::cout << "OVERLAY " << label << ": capture line at " << std::fixed
            << std::setprecision(3) << fit.mu << " keV, sigma " << fit.sigma
            << ", low exp " << fit.tail[0] << " x " << fit.tail[1]
            << " sigma, whole count " << std::setprecision(0) << fit.counts
            << ", per count within " << std::setprecision(1) << PEAK_HALF_WIDTH
            << " keV of the centroid " << std::setprecision(3)
            << fit.counts / peak << std::endl;
  return fit;
}

TH1D *Rebinned(TH1D *h, Int_t factor, const TString &name, Double_t scale) {
  TH1D *r = static_cast<TH1D *>(h->Rebin(factor, name));
  r->SetDirectory(nullptr);
  r->Scale(scale);
  return r;
}

void StyleStep(TH1D *h, Color_t color) {
  h->SetLineColor(color);
  h->SetLineWidth(PlottingUtils::GetLineWidth());
  h->SetMarkerSize(0);
}

void OverlayDay(Int_t day) {
  const TString label = TString::Format("10/%02d", day);
  std::vector<TString> ge_runs = OfDay(GeRuns(), day);
  std::vector<TString> noge_runs = OfDay(NoGePbRuns(), day);
  TH1D *ge = FillRise(ge_runs, Form("overlay_ge_%d", day), 0.0,
                      RESULT_MAX_RISE_NS, nullptr, nullptr, E_MAX);
  TH1D *noge_raw = FillRise(noge_runs, Form("overlay_noge_raw_%d", day), 0.0,
                            RESULT_MAX_RISE_NS, nullptr, nullptr, E_MAX);
  PeakFit ge_fit = Capture(ge, Form("overlay_ge_%d", day), label + " Ge runs");
  PeakFit raw_fit =
      Capture(noge_raw, Form("overlay_noge_raw_%d", day), label + " no-Ge");
  // The no-Ge events stretched onto the Ge runs' capture line.
  Double_t stretch = ge_fit.mu / raw_fit.mu;
  TH1D *noge = FillRise(noge_runs, Form("overlay_noge_%d", day), 0.0,
                        RESULT_MAX_RISE_NS, Stretch, &stretch, E_MAX);
  PeakFit noge_fit = Capture(noge, Form("overlay_noge_%d", day),
                             label + " no-Ge, stretched by " +
                                 TString::Format("%.5f", stretch));
  const Double_t mu = ge_fit.mu;
  Double_t scale = Counts(ge, mu - PEAK_HALF_WIDTH, mu + PEAK_HALF_WIDTH) /
                   Counts(noge, mu - PEAK_HALF_WIDTH, mu + PEAK_HALF_WIDTH);
  std::cout << "OVERLAY " << label << ": no-Ge scaled by "
            << std::setprecision(3) << scale
            << " to the Ge runs' peak; whole counts, Ge runs over "
            << "scaled no-Ge: " << ge_fit.counts / (scale * noge_fit.counts)
            << std::endl;
  for (Int_t k = 0; k < N_ACTIVATION; k++) {
    Double_t lo = ACTIVATION_KEV[k] - 1.5, hi = ACTIVATION_KEV[k] + 1.5;
    Double_t ge_err = 0, noge_err = 0;
    Double_t ge_n = LineCounts(ge, lo, hi, ge_err);
    Double_t noge_n = LineCounts(noge, lo, hi, noge_err);
    std::cout << "OVERLAY " << label << ": " << ACTIVATION_NAME[k]
              << " line counts, Ge runs " << std::setprecision(0) << ge_n
              << " +- " << ge_err << " (" << std::setprecision(4)
              << ge_n / ge_fit.counts << " of the capture line), no-Ge scaled "
              << std::setprecision(0) << scale * noge_n << " +- "
              << scale * noge_err << std::endl;
  }
  // The difference over the capture fit's side windows, as a share of the
  // Ge runs' capture line.
  const Double_t side[2][2] = {{88.0, 94.0}, {97.5, 101.0}};
  for (Int_t k = 0; k < 2; k++) {
    Double_t g = Counts(ge, side[k][0], side[k][1]);
    Double_t n = scale * Counts(noge, side[k][0], side[k][1]);
    Double_t err = TMath::Sqrt(g + scale * n);
    std::cout << "OVERLAY " << label << ": " << std::setprecision(1)
              << side[k][0] << "-" << side[k][1]
              << " keV, Ge runs minus scaled no-Ge " << std::setprecision(0)
              << g - n << " +- " << err << " (" << std::setprecision(4)
              << (g - n) / ge_fit.counts << " of the capture line)"
              << std::endl;
  }

  // The capture region, linear, with the difference below.
  TH1D *ge_zoom = Rebinned(ge, ZOOM_REBIN, Form("zoom_ge_%d", day), 1.0);
  TH1D *noge_zoom =
      Rebinned(noge, ZOOM_REBIN, Form("zoom_noge_%d", day), scale);
  const Double_t bin_ev = 1000.0 * ge_zoom->GetBinWidth(1);
  TGraphErrors *diff = new TGraphErrors();
  Double_t y_max = 0;
  for (Int_t b = 1; b <= ge_zoom->GetNbinsX(); b++) {
    Double_t x = ge_zoom->GetBinCenter(b);
    if (x < ZOOM_LO || x > ZOOM_HI)
      continue;
    Double_t g = ge_zoom->GetBinContent(b), n = noge_zoom->GetBinContent(b);
    y_max = TMath::Max(y_max, TMath::Max(g, n));
    Int_t i = diff->GetN();
    diff->SetPoint(i, x, g - n);
    diff->SetPointError(i, 0, TMath::Sqrt(g + scale * n));
  }
  const Int_t plot_h = 800, panel_h = 350, canvas_w = 1400;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  canvas->SetCanvasSize(canvas_w, plot_h + panel_h);
  TPad *upper = nullptr, *lower = nullptr;
  PlottingUtils::SplitPadForPanel(canvas, panel_h, upper, lower);
  upper->cd();
  PlottingUtils::ConfigureHistogram(
      ge_zoom, kBlack, Form(";Energy [keV];Counts / %.0f eV", bin_ev));
  StyleStep(ge_zoom, kBlack);
  StyleStep(noge_zoom, kRed + 1);
  ge_zoom->GetXaxis()->SetRangeUser(ZOOM_LO, ZOOM_HI);
  ge_zoom->SetMinimum(0);
  ge_zoom->SetMaximum(y_max / 0.6);
  ge_zoom->GetXaxis()->SetLabelSize(0);
  ge_zoom->GetXaxis()->SetTitleSize(0);
  ge_zoom->Draw("HIST");
  noge_zoom->Draw("HIST SAME");
  std::vector<TString> labels;
  labels.push_back(label + " Ge runs, rise < 281 ns");
  labels.push_back(label + " no-Ge runs, scaled to the 95.9 keV peak");
  TLegend *leg = FigureStyle::AddFrameLegend(upper, labels, kTRUE);
  leg->AddEntry(ge_zoom, labels[0], "l");
  leg->AddEntry(noge_zoom, labels[1], "l");
  lower->cd();
  TH1D *frame = new TH1D(Form("diff_frame_%d", day),
                         ";Energy [keV];Ge #minus no-Ge", 1, ZOOM_LO, ZOOM_HI);
  frame->SetDirectory(nullptr);
  Double_t d_max = 0;
  for (Int_t i = 0; i < diff->GetN(); i++)
    d_max = TMath::Max(d_max, TMath::Abs(diff->GetY()[i]) + diff->GetEY()[i]);
  frame->SetMinimum(-1.1 * d_max);
  frame->SetMaximum(1.1 * d_max);
  PlottingUtils::ConfigureHistogram(frame, kBlack,
                                    ";Energy [keV];Ge #minus no-Ge");
  frame->Draw("AXIS");
  TLine *zero = new TLine(ZOOM_LO, 0, ZOOM_HI, 0);
  zero->SetLineStyle(2);
  zero->Draw();
  PlottingUtils::ConfigureGraph(diff, kBlue + 1);
  diff->SetMarkerStyle(20);
  diff->SetMarkerSize(0.8);
  diff->Draw("P SAME");
  PlottingUtils::ScaleFigure(canvas, canvas_w, plot_h);
  PlottingUtils::SaveFigure(canvas, Form("cdte_capture_overlay_10%02d", day),
                            "", PlotSaveOptions::kLINEAR);

  // The in-run window, the no-Ge runs scaled to the Pb K-alpha1 peak.
  Double_t pb_scale =
      Counts(ge, PB_KA1_LO, PB_KA1_HI) / Counts(noge, PB_KA1_LO, PB_KA1_HI);
  std::cout << "OVERLAY " << label << ": in the in-run window, no-Ge scaled "
            << "by " << std::setprecision(3) << pb_scale
            << " to the Pb K-alpha1 peak" << std::endl;
  TH1D *ge_win = Rebinned(ge, ZOOM_REBIN, Form("win_ge_%d", day), 1.0);
  TH1D *noge_win =
      Rebinned(noge, ZOOM_REBIN, Form("win_noge_%d", day), pb_scale);
  TGraphErrors *win_diff = new TGraphErrors();
  Double_t win_max = 0;
  for (Int_t b = 1; b <= ge_win->GetNbinsX(); b++) {
    Double_t x = ge_win->GetBinCenter(b);
    if (x < WINDOW_LO || x > WINDOW_HI)
      continue;
    Double_t g = ge_win->GetBinContent(b), n = noge_win->GetBinContent(b);
    win_max = TMath::Max(win_max, TMath::Max(g, n));
    Int_t i = win_diff->GetN();
    win_diff->SetPoint(i, x, g - n);
    win_diff->SetPointError(i, 0, TMath::Sqrt(g + pb_scale * n));
  }
  TCanvas *win = PlottingUtils::GetConfiguredCanvas(kFALSE);
  win->SetCanvasSize(canvas_w, plot_h + panel_h);
  TPad *win_upper = nullptr, *win_lower = nullptr;
  PlottingUtils::SplitPadForPanel(win, panel_h, win_upper, win_lower);
  win_upper->cd();
  PlottingUtils::ConfigureHistogram(
      ge_win, kBlack, Form(";Energy [keV];Counts / %.0f eV", bin_ev));
  StyleStep(ge_win, kBlack);
  StyleStep(noge_win, kRed + 1);
  ge_win->GetXaxis()->SetRangeUser(WINDOW_LO, WINDOW_HI);
  ge_win->SetMinimum(0);
  ge_win->SetMaximum(win_max / 0.6);
  ge_win->GetXaxis()->SetLabelSize(0);
  ge_win->GetXaxis()->SetTitleSize(0);
  ge_win->Draw("HIST");
  noge_win->Draw("HIST SAME");
  std::vector<TString> win_labels;
  win_labels.push_back(label + " Ge runs, rise < 281 ns");
  win_labels.push_back(label + " no-Ge runs, scaled to Pb K#alpha_{1}");
  win_labels.push_back("174.95 keV Compton edge, 71.1 keV");
  TLegend *win_leg = FigureStyle::AddFrameLegend(win_upper, win_labels, kTRUE);
  win_leg->AddEntry(ge_win, win_labels[0], "l");
  win_leg->AddEntry(noge_win, win_labels[1], "l");
  TLine *edge_key = new TLine();
  edge_key->SetLineStyle(2);
  edge_key->SetLineColor(kGray + 2);
  win_leg->AddEntry(edge_key, win_labels[2], "l");
  win_lower->cd();
  TH1D *win_frame =
      new TH1D(Form("win_frame_%d", day), "", 1, WINDOW_LO, WINDOW_HI);
  win_frame->SetDirectory(nullptr);
  Double_t w_max = 0;
  for (Int_t i = 0; i < win_diff->GetN(); i++)
    w_max = TMath::Max(w_max,
                       TMath::Abs(win_diff->GetY()[i]) + win_diff->GetEY()[i]);
  PlottingUtils::ConfigureHistogram(win_frame, kBlack,
                                    ";Energy [keV];Ge #minus no-Ge");
  win_frame->SetMinimum(-1.1 * w_max);
  win_frame->SetMaximum(1.1 * w_max);
  win_frame->Draw("AXIS");
  TLine *win_zero = new TLine(WINDOW_LO, 0, WINDOW_HI, 0);
  win_zero->SetLineStyle(2);
  win_zero->Draw();
  PlottingUtils::ConfigureGraph(win_diff, kBlue + 1);
  win_diff->SetMarkerStyle(20);
  win_diff->SetMarkerSize(0.8);
  win_diff->Draw("P SAME");
  TLine *edge = new TLine(COMPTON_EDGE_174_KEV, -1.1 * w_max,
                          COMPTON_EDGE_174_KEV, 1.1 * w_max);
  edge->SetLineStyle(2);
  edge->SetLineColor(kGray + 2);
  edge->Draw();
  PlottingUtils::ScaleFigure(win, canvas_w, plot_h);
  PlottingUtils::SaveFigure(win, Form("cdte_inrun_window_overlay_10%02d", day),
                            "", PlotSaveOptions::kLINEAR);

  // 60-220 keV, log.
  TH1D *ge_wide = Rebinned(ge, WIDE_REBIN, Form("wide_ge_%d", day), 1.0);
  TH1D *noge_wide =
      Rebinned(noge, WIDE_REBIN, Form("wide_noge_%d", day), scale);
  TCanvas *wide = PlottingUtils::GetConfiguredCanvas(kTRUE);
  wide->SetCanvasSize(canvas_w, plot_h);
  wide->cd();
  PlottingUtils::ConfigureHistogram(
      ge_wide, kBlack,
      Form(";Energy [keV];Counts / %.0f eV", 1000.0 * ge_wide->GetBinWidth(1)));
  StyleStep(ge_wide, kBlack);
  StyleStep(noge_wide, kRed + 1);
  ge_wide->GetXaxis()->SetRangeUser(WIDE_LO, WIDE_HI);
  ge_wide->SetMinimum(1);
  ge_wide->SetMaximum(50.0 * ge_wide->GetMaximum());
  ge_wide->Draw("HIST");
  noge_wide->Draw("HIST SAME");
  for (Int_t k = 0; k < N_ACTIVATION; k++) {
    TLine *line = new TLine(ACTIVATION_KEV[k], 1, ACTIVATION_KEV[k],
                            ge_wide->GetMaximum());
    line->SetLineStyle(2);
    line->SetLineColor(kGray + 2);
    line->Draw();
  }
  std::vector<TString> wide_labels(labels);
  wide_labels.push_back("75mGe 139.68 keV, 77mGe 159.70 keV");
  TLegend *wide_leg = FigureStyle::AddFrameLegend(wide, wide_labels, kFALSE);
  wide_leg->AddEntry(ge_wide, wide_labels[0], "l");
  wide_leg->AddEntry(noge_wide, wide_labels[1], "l");
  TLine *key = new TLine();
  key->SetLineStyle(2);
  key->SetLineColor(kGray + 2);
  wide_leg->AddEntry(key, wide_labels[2], "l");
  PlottingUtils::SaveFigure(wide, Form("cdte_capture_overlay_wide_10%02d", day),
                            "", PlotSaveOptions::kLOG);
}

} // namespace CdTeCaptureOverlay

void CaptureOverlay() {
  using namespace CdTeCaptureOverlay;
  const TString project_root = Paths::ProjectRootOf(__FILE__);
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                project_root + "/plots/cdte/capture_overlay",
                                project_root + "/root_files");
  PlottingUtils::SetResidualHistPlotsEnabled(kFALSE);
  SetSourceLowTailBelow(RESULT_MAX_RISE_NS);
  g_tails = TAILS_FREE;
  for (Int_t d = 0; d < N_GE_DAYS; d++)
    OverlayDay(GE_DAYS[d]);
}
