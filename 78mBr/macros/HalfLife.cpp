#include "Constants.hpp"
#include "InitUtils.hpp"
#include "PlottingUtils.hpp"
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TEllipse.h>
#include <TF1.h>
#include <TF2.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMarker.h>
#include <TPad.h>
#include <TROOT.h>
#include <TSpectrum.h>
#include <TSystem.h>
#include <TTree.h>
#include <iomanip>
#include <vector>

void CalculatePSPvsLO(std::vector<TString> input_names,
                      Bool_t reprocess = kFALSE) {
  if (!reprocess)
    return;
  Int_t entries = input_names.size();
  for (Int_t i = 0; i < entries; i++) {
    TString input_name = input_names[i];

    TString output_filepath = "root_files/" + input_name + ".root";

    TFile *output = new TFile(output_filepath, "UPDATE");
    TTree *features_tree = static_cast<TTree *>(output->Get("features"));

    Float_t short_integral, long_integral, light_output_keVee, psp;
    features_tree->SetBranchAddress("short_integral", &short_integral);
    features_tree->SetBranchAddress("long_integral", &long_integral);
    features_tree->SetBranchAddress("light_output", &light_output_keVee);
    features_tree->Branch("psp", &psp, "psp/F");

    Int_t num_entries = features_tree->GetEntries();
    for (Int_t j = 0; j < num_entries; j++) {
      features_tree->GetEntry(j);
      psp = long_integral > 1e-3
                ? (long_integral - short_integral) / long_integral
                : 0;
      features_tree->GetBranch("psp")->Fill();
    }

    features_tree->Write("", TObject::kOverwrite);
    output->Close();
  }
}

void PlotPSPvsLO(std::vector<TString> input_names) {
  Int_t entries = input_names.size();
  for (Int_t i = 0; i < entries; i++) {
    TString input_name = input_names[i];

    const Int_t psp_nbins = 100;
    const Float_t psp_min = 0, psp_max = 1;
    const Float_t psp_bin_width = (psp_max - psp_min) / psp_nbins;
    TH2F *PSPvsLO =
        new TH2F("",
                 Form("; Light Output [keVee]; PSP; Counts / %d keV / %.2f",
                      Constants::LO_BIN_WIDTH, psp_bin_width),
                 Constants::LO_HIST_NBINS, Constants::LO_HIST_XMIN,
                 Constants::LO_HIST_XMAX, psp_nbins, psp_min, psp_max);

    TCanvas *canvas = PlottingUtils::GetConfiguredCanvas();

    TString output_filepath = "root_files/" + input_name + ".root";
    TFile *output = new TFile(output_filepath, "UPDATE");
    TTree *features_tree = static_cast<TTree *>(output->Get("features"));
    Float_t light_output_keVee, psp;
    features_tree->SetBranchAddress("light_output", &light_output_keVee);
    features_tree->SetBranchAddress("psp", &psp);

    Int_t num_entries = features_tree->GetEntries();
    for (Int_t j = 0; j < num_entries; j++) {
      features_tree->GetEntry(j);
      PSPvsLO->Fill(light_output_keVee, psp);
    }

    PlottingUtils::ConfigureAndDraw2DHistogram(PSPvsLO, canvas);
    PlottingUtils::SaveFigure(canvas, input_name + "_psp_vs_light_output", "",
                              PlotSaveOptions::kLINEAR);

    PSPvsLO->Write("PSP vs. Light Output", TObject::kOverwrite);
    output->Close();
    delete canvas;
    delete PSPvsLO;
  }
}

const Float_t CANDIDATE_LO_MIN_KEVEE = 125;
const Float_t CANDIDATE_LO_MAX_KEVEE = 175;

// A candidate is a double only if TSpectrum resolves two peaks; their positions
// seed the template fit. Shared with the Monte Carlo so simulated waveforms
// face the same selection as real ones. SearchHighRes overwrites its input, so
// it works on a copy.
Bool_t FindDoublePeaks(const std::vector<Double_t> &waveform,
                       Int_t &peak1_position, Int_t &peak2_position) {
  std::vector<Double_t> work(waveform);
  Int_t old_ignore_level = gErrorIgnoreLevel;
  gErrorIgnoreLevel = kError;
  TSpectrum spectrum(10);
  Int_t npeaks = spectrum.SearchHighRes(
      work.data(), work.data(), (Int_t)work.size(), 2, 5, kFALSE, 3, kTRUE, 3);
  gErrorIgnoreLevel = old_ignore_level;
  if (npeaks < 2)
    return kFALSE;
  Double_t *positions = spectrum.GetPositionX();
  peak1_position = (Int_t)positions[0];
  peak2_position = (Int_t)positions[1];
  return kTRUE;
}

void GetCandidateWaveforms(std::vector<TString> input_names,
                           Bool_t reprocess = kFALSE) {
  if (!reprocess)
    return;

  Int_t entries = input_names.size();

  TString candidates_filepath = "root_files/candidates.root";

  TFile *output = new TFile(candidates_filepath, "RECREATE");
  TTree *output_tree = new TTree("features", "Candidate waveform features.");
  TArrayF *output_samples = nullptr;
  Float_t output_psp, output_light_output_keVee;

  output_tree->Branch("light_output", &output_light_output_keVee,
                      "light_output/F");
  output_tree->Branch("psp", &output_psp, "output_psp/F");
  output_tree->Branch("Samples", &output_samples);

  for (Int_t i = 0; i < entries; i++) {

    TString input_name = input_names[i];

    TString input_filepath = "root_files/" + input_name + ".root";

    TFile *input = new TFile(input_filepath, "READ");
    TTree *features_tree = static_cast<TTree *>(input->Get("features"));

    Float_t light_output_keVee, psp;
    features_tree->SetBranchAddress("light_output", &light_output_keVee);
    features_tree->SetBranchAddress("psp", &psp);

    TArrayF *samples = nullptr;
    features_tree->SetBranchAddress("Samples", &samples);

    Int_t num_entries = features_tree->GetEntries();
    for (Int_t j = 0; j < num_entries; j++) {
      features_tree->GetEntry(j);
      output_psp = psp;
      output_light_output_keVee = light_output_keVee;
      if (0.05 < psp && psp < 0.275 &&
          output_light_output_keVee < CANDIDATE_LO_MAX_KEVEE &&
          output_light_output_keVee > CANDIDATE_LO_MIN_KEVEE) {
        output_samples = new TArrayF(*samples);
        output_tree->Fill();
      }
    }
    input->Close();
  }

  output->cd();
  output_tree->Write("", TObject::kOverwrite);
  output->Close();
}

void CreateTemplateWaveforms(Bool_t reprocess = kFALSE) {
  if (!reprocess)
    return;

  TString template_148keV_filepath = "root_files/calibration_Eu152.root";
  TFile *input_148keV = new TFile(template_148keV_filepath, "READ");
  TTree *features_tree_148keV =
      static_cast<TTree *>(input_148keV->Get("features"));

  TArrayF *samples_148keV = nullptr;
  Float_t pulse_height_148keV;
  features_tree_148keV->SetBranchAddress("Samples", &samples_148keV);
  features_tree_148keV->SetBranchAddress("pulse_height", &pulse_height_148keV);

  Int_t num_entries_148keV = features_tree_148keV->GetEntries();
  std::vector<std::vector<Double_t>> selected_waveforms_148keV;
  Int_t nsamples_148keV = 0;

  for (Int_t i = 0; i < num_entries_148keV; i++) {
    features_tree_148keV->GetEntry(i);

    if (pulse_height_148keV > 1500 && pulse_height_148keV < 1800) {
      nsamples_148keV = samples_148keV->GetSize();
      std::vector<Double_t> waveform(nsamples_148keV);
      for (Int_t j = 0; j < nsamples_148keV; j++) {
        waveform[j] = (Double_t)samples_148keV->At(j);
      }
      selected_waveforms_148keV.push_back(waveform);
    }
  }

  input_148keV->Close();

  std::cout << "Found " << selected_waveforms_148keV.size()
            << " waveforms for template 148 keV" << std::endl;

  std::vector<Double_t> template_waveform_148keV(nsamples_148keV, 0.0);
  for (const auto &wf : selected_waveforms_148keV) {
    for (Int_t j = 0; j < nsamples_148keV; j++) {
      template_waveform_148keV[j] += wf[j];
    }
  }

  for (Int_t j = 0; j < nsamples_148keV; j++) {
    template_waveform_148keV[j] /= selected_waveforms_148keV.size();
  }

  std::vector<Double_t> x_values(nsamples_148keV);
  for (Int_t j = 0; j < nsamples_148keV; j++) {
    x_values[j] = 2 * j;
  }

  TString output_filepath = "root_files/template_waveforms.root";
  TFile *output = new TFile(output_filepath, "RECREATE");
  TGraph *template_graph_148keV = new TGraph(nsamples_148keV, x_values.data(),
                                             template_waveform_148keV.data());
  template_graph_148keV->SetName("template_148keV");
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureGraph(
      template_graph_148keV, kRed,
      "122 keV 152Eu Template Waveform;Time [ns];ADC");
  template_graph_148keV->SetLineWidth(2);
  template_graph_148keV->Draw();
  PlottingUtils::SaveFigure(canvas, "template_148keV", "",
                            PlotSaveOptions::kLINEAR);
  template_graph_148keV->Write("", TObject::kOverwrite);

  TString template_32keV_filepath = "root_files/calibration_Eu152.root";
  TFile *input_32keV = new TFile(template_32keV_filepath, "READ");
  TTree *features_tree_32keV =
      static_cast<TTree *>(input_32keV->Get("features"));

  TArrayF *samples_32keV = nullptr;
  Float_t pulse_height_32keV;
  features_tree_32keV->SetBranchAddress("Samples", &samples_32keV);
  features_tree_32keV->SetBranchAddress("pulse_height", &pulse_height_32keV);

  Int_t num_entries_32keV = features_tree_32keV->GetEntries();
  std::vector<std::vector<Double_t>> selected_waveforms_32keV;
  Int_t nsamples_32keV = 0;

  for (Int_t i = 0; i < num_entries_32keV; i++) {
    features_tree_32keV->GetEntry(i);

    if (pulse_height_32keV > 450 && pulse_height_32keV < 600) {
      nsamples_32keV = samples_32keV->GetSize();
      std::vector<Double_t> waveform(nsamples_32keV);
      for (Int_t j = 0; j < nsamples_32keV; j++) {
        waveform[j] = (Double_t)samples_32keV->At(j);
      }
      selected_waveforms_32keV.push_back(waveform);
    }
  }

  input_32keV->Close();

  std::cout << "Found " << selected_waveforms_32keV.size()
            << " waveforms for template 32 keV" << std::endl;

  std::vector<Double_t> template_waveform_32keV(nsamples_32keV, 0.0);
  for (const auto &wf : selected_waveforms_32keV) {
    for (Int_t j = 0; j < nsamples_32keV; j++) {
      template_waveform_32keV[j] += wf[j];
    }
  }

  for (Int_t j = 0; j < nsamples_32keV; j++) {
    template_waveform_32keV[j] /= selected_waveforms_32keV.size();
  }

  TGraph *template_graph_32keV = new TGraph(nsamples_32keV, x_values.data(),
                                            template_waveform_32keV.data());
  template_graph_32keV->SetName("template_32keV");
  delete canvas;
  canvas = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureGraph(
      template_graph_32keV, kBlue,
      "33.4 keV La K-alpha Template Waveform;Time [ns];ADC");
  template_graph_32keV->SetLineWidth(2);
  template_graph_32keV->Draw();
  PlottingUtils::SaveFigure(canvas, "template_32keV", "",
                            PlotSaveOptions::kLINEAR);
  output->cd();
  template_graph_32keV->Write("", TObject::kOverwrite);

  output->Close();
}

void AnalyzeDoubleWaveforms(Bool_t reprocess = kFALSE) {
  if (!reprocess) {
    return;
  }

  TString input_filepath = "root_files/candidates.root";

  TFile *input = new TFile(input_filepath, "READ");
  TTree *features_tree = static_cast<TTree *>(input->Get("features"));

  TArrayF *samples = nullptr;
  Float_t light_output, psp;
  features_tree->SetBranchAddress("Samples", &samples);
  features_tree->SetBranchAddress("light_output", &light_output);
  features_tree->SetBranchAddress("psp", &psp);

  TString output_filepath = "root_files/double_waveforms.root";
  TFile *output = new TFile(output_filepath, "RECREATE");
  TTree *output_tree = new TTree("features", "Double waveform features.");
  TArrayF *output_samples = nullptr;
  Float_t output_psp, output_light_output;
  Int_t peak1_position, peak2_position;

  output_tree->Branch("light_output", &output_light_output, "light_output/F");
  output_tree->Branch("psp", &output_psp, "psp/F");
  output_tree->Branch("peak1_position", &peak1_position, "peak1_position/I");
  output_tree->Branch("peak2_position", &peak2_position, "peak2_position/I");
  output_tree->Branch("Samples", &output_samples);

  Int_t num_entries = features_tree->GetEntries();

  for (Int_t i = 0; i < num_entries; i++) {
    features_tree->GetEntry(i);

    Int_t nsamples = samples->GetSize();
    std::vector<Double_t> waveform_array(nsamples);
    for (Int_t j = 0; j < nsamples; j++) {
      waveform_array[j] = (Double_t)samples->At(j);
    }

    if (!FindDoublePeaks(waveform_array, peak1_position, peak2_position))
      continue;

    output_psp = psp;
    output_light_output = light_output;
    if (output_samples)
      delete output_samples;
    output_samples = new TArrayF(*samples);
    output_tree->Fill();
  }

  input->Close();
  output->cd();
  output_tree->Write("", TObject::kOverwrite);
  output->Close();
}

struct FitData {
  const std::vector<Double_t> *waveform;
  const Double_t *template_148_y;
  const Double_t *template_32_y;
  Int_t template_npoints;
  Int_t nsamples;
  Int_t candidate_peak_pos;
  Int_t template_148_peak_pos;
  Int_t template_32_peak_pos;
  Double_t calibration_slope;
  Double_t template_148_peak_height;
  Double_t template_32_peak_height;
};

// One template's contribution at a sample: linearly interpolated between the
// template's samples, its last sample as is, and nothing outside it.
Double_t TemplateContribution(const Double_t *template_y,
                              Int_t template_npoints, Double_t exact_index,
                              Double_t scale) {
  if (exact_index >= 0 && exact_index < template_npoints - 1) {
    Int_t idx_low = (Int_t)exact_index;
    Int_t idx_high = idx_low + 1;
    Double_t frac = exact_index - idx_low;

    Double_t interp_val =
        (1.0 - frac) * template_y[idx_low] + frac * template_y[idx_high];
    return interp_val * scale;
  }
  if (exact_index >= 0 && exact_index < template_npoints)
    return template_y[(Int_t)exact_index] * scale;
  return 0.0;
}

// The two pulse templates at sample j for the parameters (energy of the first
// pulse, energy of the second, time between them in ns), each scaled to its
// energy through the calibration. The fit minimizes against their sum.
void TemplateModelAt(const Double_t *params, const FitData &data, Int_t j,
                     Double_t &first_pulse, Double_t &second_pulse) {
  Double_t ph_148 = params[0] / data.calibration_slope;
  Double_t scale_148 = ph_148 / data.template_148_peak_height;

  Double_t ph_32 = params[1] / data.calibration_slope;
  Double_t scale_32 = ph_32 / data.template_32_peak_height;

  Double_t time_diff_samples_exact = params[2] / 2.0;

  Double_t exact_index_148 =
      j - data.candidate_peak_pos + data.template_148_peak_pos;
  first_pulse = TemplateContribution(data.template_148_y, data.template_npoints,
                                     exact_index_148, scale_148);

  Double_t peak_32_pos_exact =
      data.candidate_peak_pos + time_diff_samples_exact;
  Double_t exact_index_32 = j - peak_32_pos_exact + data.template_32_peak_pos;
  second_pulse = TemplateContribution(data.template_32_y, data.template_npoints,
                                      exact_index_32, scale_32);
}

Double_t CalculateChi2(const Double_t *params, const FitData &data) {
  Double_t chi2 = 0.0;

  for (Int_t j = 0; j < data.nsamples; j++) {
    Double_t first_pulse, second_pulse;
    TemplateModelAt(params, data, j, first_pulse, second_pulse);
    Double_t template_val = first_pulse + second_pulse;

    Double_t diff = (*data.waveform)[j] - template_val;
    chi2 += diff * diff;
  }

  return chi2;
}

struct DoubleWaveformFit {
  Double_t energy_148 = 0, energy_32 = 0, time_diff = 0, chi2 = 0;
  Double_t initial_time_diff = 0;
  Bool_t success = kFALSE;
};

// Opens the calibration and template files and fills the templates and
// calibration slope of a FitData; FitDoubleWaveform() sets the rest for each
// waveform. The caller closes both files.
Bool_t LoadFitInputs(FitData &fit_data, TFile *&calib_file,
                     TF1 *&calibration_function, TFile *&template_file) {
  TString calibration_filepath = "root_files/calibration_function.root";
  calib_file = new TFile(calibration_filepath, "READ");
  calibration_function = static_cast<TF1 *>(calib_file->Get("calibration"));

  TString template_filepath = "root_files/template_waveforms.root";
  template_file = new TFile(template_filepath, "READ");
  TGraph *template_graph_148 =
      static_cast<TGraph *>(template_file->Get("template_148keV"));
  TGraph *template_graph_32 =
      static_cast<TGraph *>(template_file->Get("template_32keV"));

  if (!calibration_function || !template_graph_148 || !template_graph_32) {
    std::cout << "Missing the calibration or a template waveform." << std::endl;
    return kFALSE;
  }

  fit_data.template_148_y = template_graph_148->GetY();
  fit_data.template_32_y = template_graph_32->GetY();
  fit_data.template_npoints = template_graph_148->GetN();
  fit_data.template_148_peak_pos =
      TMath::LocMax(fit_data.template_npoints, template_graph_148->GetY());
  fit_data.template_32_peak_pos =
      TMath::LocMax(fit_data.template_npoints, template_graph_32->GetY());
  fit_data.template_148_peak_height =
      fit_data.template_148_y[fit_data.template_148_peak_pos];
  fit_data.template_32_peak_height =
      fit_data.template_32_y[fit_data.template_32_peak_pos];
  fit_data.calibration_slope = calibration_function->GetParameter(1);
  return kTRUE;
}

ROOT::Math::Minimizer *CreateDoubleWaveformMinimizer() {
  ROOT::Math::Minimizer *minimizer =
      ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");

  minimizer->SetMaxFunctionCalls(1000);
  minimizer->SetMaxIterations(1000);
  minimizer->SetTolerance(0.01);
  minimizer->SetPrintLevel(-1);
  return minimizer;
}

// Fits the two templates to one waveform, seeded from its largest sample and
// from the TSpectrum peak positions found when the doubles were selected.
DoubleWaveformFit
FitDoubleWaveform(ROOT::Math::Minimizer *minimizer, FitData &fit_data,
                  TF1 *calibration_function, std::vector<Double_t> &waveform,
                  Int_t peak1_position, Int_t peak2_position) {
  DoubleWaveformFit fit;
  Int_t nsamples = (Int_t)waveform.size();

  Double_t *waveform_ptr = waveform.data();
  Int_t candidate_peak_pos = TMath::LocMax(nsamples, waveform_ptr);
  Double_t candidate_peak_height = waveform[candidate_peak_pos];

  Double_t initial_energy_148 =
      calibration_function->Eval(candidate_peak_height);

  fit.initial_time_diff = TMath::Abs(peak2_position - peak1_position) * 2.0;

  Double_t second_peak_height = 0.0;
  Int_t second_peak_sample = (Int_t)peak2_position;
  if (second_peak_sample >= 0 && second_peak_sample < nsamples) {
    second_peak_height = waveform[second_peak_sample];
  }

  Double_t initial_energy_32 = calibration_function->Eval(second_peak_height);

  fit_data.waveform = &waveform;
  fit_data.nsamples = nsamples;
  fit_data.candidate_peak_pos = candidate_peak_pos;

  ROOT::Math::Functor functor(
      [&fit_data](const Double_t *params) {
        return CalculateChi2(params, fit_data);
      },
      3);

  minimizer->SetFunction(functor);

  minimizer->SetVariable(0, "energy_148", initial_energy_148, 1);
  minimizer->SetVariableLimits(0, initial_energy_148 * 0.8,
                               initial_energy_148 * 1.2);

  minimizer->SetVariable(1, "energy_32", initial_energy_32, 0.01);
  minimizer->SetVariableLimits(1, 0, initial_energy_32 * 1.4);

  Double_t time_step = 0.01;
  minimizer->SetVariable(2, "time_diff", fit.initial_time_diff, time_step);
  minimizer->SetVariableLimits(2, fit.initial_time_diff * 0.95,
                               fit.initial_time_diff * 1.05);

  fit.success = minimizer->Minimize();

  if (fit.success) {
    const Double_t *fit_results = minimizer->X();
    fit.energy_148 = fit_results[0];
    fit.energy_32 = fit_results[1];
    fit.time_diff = fit_results[2];
    fit.chi2 = minimizer->MinValue();
  }
  return fit;
}

// Where AddCornerLegend() puts a legend of n_rows, in the pad's NDC. Text
// placed under a legend needs this: a TLegend's own NDC corners are only
// filled in when it is painted.
Double_t CornerLegendTop(TVirtualPad *pad) {
  return 1.0 - pad->GetTopMargin() - 0.02;
}

Double_t CornerLegendBottom(TVirtualPad *pad, Int_t n_rows) {
  Double_t pad_height_px = pad->GetHNDC() * pad->GetCanvas()->GetWh();
  return CornerLegendTop(pad) - 50.0 * n_rows / pad_height_px;
}

// A legend in a top corner of a pad's frame, sized to its labels in
// AddLegend()'s 34 px font and 50 px rows, in the pad's own NDC.
TLegend *AddCornerLegend(TVirtualPad *pad, const std::vector<TString> &labels,
                         Bool_t at_left) {
  pad->cd();
  Double_t pad_width_px = pad->GetWNDC() * pad->GetCanvas()->GetWw();
  Double_t width = PlottingUtils::LegendWidthPx(labels) / pad_width_px;
  Double_t left = 1.0 - pad->GetRightMargin() - 0.02 - width;
  if (at_left)
    left = pad->GetLeftMargin() + 0.02;
  return PlottingUtils::AddLegend(left, left + width,
                                  CornerLegendBottom(pad, (Int_t)labels.size()),
                                  CornerLegendTop(pad));
}

// The smallest of 1, 2 and 5 times a power of ten that is at least value. A
// panel spanning 1.1 times it each side, with 505 divisions, labels it, zero
// and its negative, as AU's pull panels label 5, 0 and -5 inside +-5.5.
Double_t RoundedLimit(Double_t value) {
  Double_t power = TMath::Power(10.0, TMath::Floor(TMath::Log10(value)));
  const Double_t mantissas[3] = {1.0, 2.0, 5.0};
  for (Int_t m = 0; m < 3; m++) {
    if (mantissas[m] * power >= value)
      return mantissas[m] * power;
  }
  return 10.0 * power;
}

// Sets a frame's y title offset so the title sits just clear of its widest
// tick label, as the 73Ge figures do on both pads of a SplitPadForPanel()
// figure. ScaleFigure() sizes the text but not the offset, which would
// otherwise stay the standard canvas's and run into a short panel's labels.
// Call it after ScaleFigure().
void FitTitleToLabels(TVirtualPad *pad, TH1 *frame,
                      const std::vector<TString> &labels) {
  TAxis *axis = frame->GetYaxis();
  Double_t pad_width_px = pad->GetAbsWNDC() * pad->GetCanvas()->GetWw();
  Double_t pad_height_px = pad->GetAbsHNDC() * pad->GetCanvas()->GetWh();
  Double_t min_px = TMath::Min(pad_width_px, pad_height_px);
  Double_t label_px = axis->GetLabelSize() * min_px;
  Double_t title_px = axis->GetTitleSize() * min_px;
  Double_t widest_px = 0;
  for (size_t t = 0; t < labels.size(); t++)
    widest_px = TMath::Max(widest_px,
                           PlottingUtils::TextWidthPx(labels[t], label_px, 43));
  Double_t frame_width_px =
      pad_width_px * (1.0 - pad->GetLeftMargin() - pad->GetRightMargin());
  Double_t centre_px =
      axis->GetLabelOffset() * frame_width_px + widest_px + title_px;
  axis->SetTitleOffset(centre_px / (1.6 * axis->GetTitleSize() * pad_width_px));
}

// The waveform with the fitted pulses over it and the residual beneath, as
// in AU's fit figures: the main plot keeps the standard 1200 x 800 frame and
// the panel is added below it.
void DrawDoubleWaveformFit(const std::vector<Double_t> &waveform,
                           const FitData &fit_data,
                           const DoubleWaveformFit &fit,
                           const TString &output_name,
                           const TString &output_subdirectory) {
  Int_t nsamples = (Int_t)waveform.size();
  const Double_t params[3] = {fit.energy_148, fit.energy_32, fit.time_diff};

  TGraph *data_graph = new TGraph(nsamples);
  TGraph *total_graph = new TGraph(nsamples);
  TGraph *first_graph = new TGraph(nsamples);
  TGraph *second_graph = new TGraph(nsamples);
  TGraph *residual_graph = new TGraph(nsamples);
  Double_t data_max = 0;
  Double_t residual_max = 0;
  for (Int_t j = 0; j < nsamples; j++) {
    Double_t time_ns = j * 2.0;
    Double_t first_pulse, second_pulse;
    TemplateModelAt(params, fit_data, j, first_pulse, second_pulse);
    Double_t total = first_pulse + second_pulse;
    data_graph->SetPoint(j, time_ns, waveform[j]);
    total_graph->SetPoint(j, time_ns, total);
    first_graph->SetPoint(j, time_ns, first_pulse);
    second_graph->SetPoint(j, time_ns, second_pulse);
    residual_graph->SetPoint(j, time_ns, waveform[j] - total);
    data_max = TMath::Max(data_max, waveform[j]);
    residual_max = TMath::Max(residual_max, TMath::Abs(waveform[j] - total));
  }
  const Double_t time_max_ns = nsamples * 2.0;

  const Int_t plot_height_px = 800, panel_height_px = 300;
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas(kFALSE);
  canvas->SetCanvasSize(1200, plot_height_px + panel_height_px);
  TPad *upper = nullptr;
  TPad *lower = nullptr;
  PlottingUtils::SplitPadForPanel(canvas, panel_height_px, upper, lower);

  upper->cd();
  TH1F *frame =
      new TH1F(PlottingUtils::GetRandomName(), "", 100, 0, time_max_ns);
  frame->SetDirectory(nullptr);
  PlottingUtils::ConfigureHistogram(frame, kBlack,
                                    ";Time [ns];Amplitude [ADC]");
  frame->SetMinimum(-0.05 * data_max);
  frame->SetMaximum(1.45 * data_max);
  frame->GetXaxis()->SetLabelSize(0);
  frame->GetXaxis()->SetTitleSize(0);
  frame->Draw("AXIS");

  PlottingUtils::ConfigureGraph(first_graph, kAzure + 2);
  first_graph->SetLineStyle(2);
  PlottingUtils::ConfigureGraph(second_graph, kGreen + 2);
  second_graph->SetLineStyle(2);
  PlottingUtils::ConfigureGraph(total_graph, kRed + 1);
  PlottingUtils::ConfigureGraph(data_graph, kBlack);
  data_graph->SetMarkerStyle(20);
  data_graph->SetMarkerSize(0.8);
  first_graph->Draw("L SAME");
  second_graph->Draw("L SAME");
  data_graph->Draw("P SAME");
  total_graph->Draw("L SAME");

  std::vector<TString> labels;
  labels.push_back("Waveform");
  labels.push_back("Fit, sum of the two templates");
  labels.push_back("4^{+} #rightarrow 2^{-} pulse");
  labels.push_back("2^{-} #rightarrow 1^{+} pulse");
  TLegend *legend = AddCornerLegend(upper, labels, kFALSE);
  legend->AddEntry(data_graph, labels[0], "p");
  legend->AddEntry(total_graph, labels[1], "l");
  legend->AddEntry(first_graph, labels[2], "l");
  legend->AddEntry(second_graph, labels[3], "l");

  Double_t text_x = 1.0 - upper->GetRightMargin() - 0.02;
  Double_t text_y = CornerLegendBottom(upper, (Int_t)labels.size()) - 0.03;
  Double_t line_step = 50.0 / plot_height_px;
  PlottingUtils::AddText(Form("E_{1} = %.1f keVee, E_{2} = %.1f keVee",
                              fit.energy_148, fit.energy_32),
                         text_x, text_y);
  PlottingUtils::AddText(Form("#Deltat = %.1f ns", fit.time_diff), text_x,
                         text_y - line_step);

  lower->cd();
  TH1F *panel_frame =
      new TH1F(PlottingUtils::GetRandomName(), "", 100, 0, time_max_ns);
  panel_frame->SetDirectory(nullptr);
  PlottingUtils::ConfigureHistogram(panel_frame, kBlack,
                                    ";Time [ns];#delta [ADC]");
  Double_t panel_limit = RoundedLimit(1.1 * TMath::Max(residual_max, 1.0));
  panel_frame->SetMinimum(-1.1 * panel_limit);
  panel_frame->SetMaximum(1.1 * panel_limit);
  panel_frame->GetYaxis()->SetNdivisions(505);
  panel_frame->GetYaxis()->CenterTitle(kTRUE);
  panel_frame->Draw("AXIS");
  TLine *zero_line = new TLine(0, 0, time_max_ns, 0);
  zero_line->SetLineStyle(2);
  zero_line->SetLineWidth(PlottingUtils::GetLineWidth());
  zero_line->Draw();
  PlottingUtils::ConfigureGraph(residual_graph, kAzure);
  residual_graph->Draw("L SAME");

  PlottingUtils::ScaleFigure(canvas, 1200, plot_height_px);
  std::vector<TString> panel_labels;
  panel_labels.push_back(Form("#minus%g", panel_limit));
  FitTitleToLabels(lower, panel_frame, panel_labels);
  std::vector<TString> plot_labels;
  plot_labels.push_back(Form("%.0f", frame->GetMaximum()));
  FitTitleToLabels(upper, frame, plot_labels);
  PlottingUtils::SaveFigure(canvas, output_name, output_subdirectory,
                            PlotSaveOptions::kLINEAR);

  delete canvas;
  delete frame;
  delete panel_frame;
  delete data_graph;
  delete total_graph;
  delete first_graph;
  delete second_graph;
  delete residual_graph;
}

void FitDoubleWaveforms(const TString &input_name = "double_waveforms.root",
                        const TString &output_name = "fitted_doubles.root",
                        Bool_t reprocess = kFALSE) {
  if (!reprocess)
    return;

  FitData fit_data;
  TFile *calib_file = nullptr;
  TFile *template_file = nullptr;
  TF1 *calibration_function = nullptr;
  if (!LoadFitInputs(fit_data, calib_file, calibration_function, template_file))
    return;

  TString input_filepath = "root_files/" + input_name;
  TFile *input = new TFile(input_filepath, "READ");
  TTree *features_tree = static_cast<TTree *>(input->Get("features"));

  TArrayF *samples = nullptr;
  Float_t light_output, psp;
  Int_t peak1_position, peak2_position;
  features_tree->SetBranchAddress("Samples", &samples);
  features_tree->SetBranchAddress("light_output", &light_output);
  features_tree->SetBranchAddress("psp", &psp);
  features_tree->SetBranchAddress("peak1_position", &peak1_position);
  features_tree->SetBranchAddress("peak2_position", &peak2_position);

  TString output_filepath = "root_files/" + output_name;
  TFile *output = new TFile(output_filepath, "RECREATE");
  TTree *output_tree =
      new TTree("features", "Fitted double waveform features.");
  Float_t peak1_light_output, peak2_light_output, time_difference, chi2;

  output_tree->Branch("peak1_light_output", &peak1_light_output,
                      "peak1_light_output/F");
  output_tree->Branch("peak2_light_output", &peak2_light_output,
                      "peak2_light_output/F");
  output_tree->Branch("time_difference", &time_difference, "time_difference/F");
  output_tree->Branch("chi2", &chi2, "chi2/F");

  Int_t feature_tree_entries = features_tree->GetEntries();
  Int_t num_entries = TMath::Min(1000000, feature_tree_entries);
  Int_t plot_count = TMath::Min(100, num_entries);

  std::cout << "Fitting " << num_entries << " candidate waveforms..."
            << std::endl;

  ROOT::Math::Minimizer *minimizer = CreateDoubleWaveformMinimizer();

  // The Monte Carlo fits its simulated doubles through here as well; its
  // example figures get its mc_ prefix so they do not replace the data's.
  TString example_prefix = input_name.BeginsWith("mc_") ? "mc_" : "";

  for (Int_t i = 0; i < num_entries; i++) {
    features_tree->GetEntry(i);

    if (i % 10000 == 0) {
      std::cout << "Processing waveform " << i << "/" << num_entries
                << std::endl;
    }

    Int_t nsamples = samples->GetSize();
    std::vector<Double_t> waveform(nsamples);
    for (Int_t j = 0; j < nsamples; j++) {
      waveform[j] = (Double_t)samples->At(j);
    }

    DoubleWaveformFit fit =
        FitDoubleWaveform(minimizer, fit_data, calibration_function, waveform,
                          peak1_position, peak2_position);

    if (fit.success) {
      peak1_light_output = fit.energy_148;
      peak2_light_output = fit.energy_32;
      time_difference = fit.time_diff;
      chi2 = fit.chi2;
      output_tree->Fill();
    }

    if (i < plot_count && fit.success)
      DrawDoubleWaveformFit(
          waveform, fit_data, fit,
          Form("%sdouble_waveform_fit_%d", example_prefix.Data(), i),
          "double_waveform_fits");
  }

  delete minimizer;

  input->Close();
  template_file->Close();
  calib_file->Close();

  output->cd();
  output_tree->Write();
  output->Close();
}

// Redraws the example fits of chosen double waveforms by refitting just those
// waveforms with FitDoubleWaveforms()' own fit, without refitting the rest or
// touching fitted_doubles.root. Prints each fit for comparison with the
// stored one.
void PlotDoubleWaveformExamples(
    const std::vector<Int_t> &entries,
    const TString &input_name = "double_waveforms.root") {
  FitData fit_data;
  TFile *calib_file = nullptr;
  TFile *template_file = nullptr;
  TF1 *calibration_function = nullptr;
  if (!LoadFitInputs(fit_data, calib_file, calibration_function, template_file))
    return;

  TString input_filepath = "root_files/" + input_name;
  TFile *input = new TFile(input_filepath, "READ");
  TTree *features_tree = static_cast<TTree *>(input->Get("features"));

  TArrayF *samples = nullptr;
  Int_t peak1_position, peak2_position;
  features_tree->SetBranchAddress("Samples", &samples);
  features_tree->SetBranchAddress("peak1_position", &peak1_position);
  features_tree->SetBranchAddress("peak2_position", &peak2_position);
  Long64_t num_entries = features_tree->GetEntries();

  ROOT::Math::Minimizer *minimizer = CreateDoubleWaveformMinimizer();

  for (size_t k = 0; k < entries.size(); k++) {
    Int_t i = entries[k];
    if (i < 0 || i >= num_entries)
      continue;
    features_tree->GetEntry(i);

    Int_t nsamples = samples->GetSize();
    std::vector<Double_t> waveform(nsamples);
    for (Int_t j = 0; j < nsamples; j++) {
      waveform[j] = (Double_t)samples->At(j);
    }

    DoubleWaveformFit fit =
        FitDoubleWaveform(minimizer, fit_data, calibration_function, waveform,
                          peak1_position, peak2_position);
    if (!fit.success) {
      std::cout << "example " << i << ": fit failed" << std::endl;
      continue;
    }
    std::cout << "example " << i << ": " << std::setprecision(7)
              << (Float_t)fit.energy_148 << " " << (Float_t)fit.energy_32 << " "
              << (Float_t)fit.time_diff << " " << (Float_t)fit.chi2
              << std::endl;
    DrawDoubleWaveformFit(waveform, fit_data, fit,
                          Form("double_waveform_fit_%d", i),
                          "double_waveform_fits");
  }

  delete minimizer;
  input->Close();
  template_file->Close();
  calib_file->Close();
}

void PlotDoublePeaks(const TString &fitted_name = "fitted_doubles.root",
                     const TString &plot_prefix = "",
                     Bool_t reprocess = kFALSE) {
  if (!reprocess)
    return;

  TString output_filepath = "root_files/" + fitted_name;
  TFile *output = new TFile(output_filepath, "UPDATE");
  TTree *features_tree = static_cast<TTree *>(output->Get("features"));

  Float_t peak1_light_output, peak2_light_output;

  features_tree->SetBranchAddress("peak1_light_output", &peak1_light_output);
  features_tree->SetBranchAddress("peak2_light_output", &peak2_light_output);

  const Int_t peak1_nbins = 150, peak1_min = 100, peak1_max = 200;
  const Int_t peak2_nbins = 150, peak2_min = 0, peak2_max = 50;
  const Float_t peak1_bin_width =
      (Float_t)(peak1_max - peak1_min) / peak1_nbins;
  const Float_t peak2_bin_width =
      (Float_t)(peak2_max - peak2_min) / peak2_nbins;
  TH2F *LO1vsLO2 = new TH2F(
      "",
      Form("; Peak 1 Light Output [keVee]; Peak 2 Light Output [keVee]; "
           "Counts / %.2f keV / %.2f keV",
           peak1_bin_width, peak2_bin_width),
      peak1_nbins, peak1_min, peak1_max, peak2_nbins, peak2_min, peak2_max);
  TH1F *peak1_hist = new TH1F(
      "",
      Form("; Peak 1 Light Output [keVee]; Counts / %.2f keV", peak1_bin_width),
      peak1_nbins, peak1_min, peak1_max);
  TH1F *peak2_hist = new TH1F(
      "",
      Form("; Peak 2 Light Output [keVee]; Counts / %.2f keV", peak2_bin_width),
      peak2_nbins, peak2_min, peak2_max);

  Int_t num_entries = features_tree->GetEntries();
  for (Int_t j = 0; j < num_entries; j++) {
    features_tree->GetEntry(j);
    LO1vsLO2->Fill(peak1_light_output, peak2_light_output);
    peak1_hist->Fill(peak1_light_output);
    peak2_hist->Fill(peak2_light_output);
  }

  TCanvas *canvas2d = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureAndDraw2DHistogram(LO1vsLO2, canvas2d);
  PlottingUtils::SaveFigure(canvas2d,
                            plot_prefix + "peak1_vs_peak2_light_output", "",
                            PlotSaveOptions::kLINEAR);

  TCanvas *canvas1 = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureAndDrawHistogram(peak1_hist, kBlue + 1);
  PlottingUtils::SaveFigure(canvas1, plot_prefix + "peak1_light_output");

  TCanvas *canvas2 = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureAndDrawHistogram(peak2_hist, kRed + 1);
  PlottingUtils::SaveFigure(canvas2, plot_prefix + "peak2_light_output");

  output->cd();
  LO1vsLO2->Write("Peak1 vs Peak2 Light Output", TObject::kOverwrite);
  peak1_hist->Write("Peak1 Light Output", TObject::kOverwrite);
  peak2_hist->Write("Peak2 Light Output", TObject::kOverwrite);

  delete canvas2d;
  delete canvas1;
  delete canvas2;
  delete LO1vsLO2;
  delete peak1_hist;
  delete peak2_hist;

  output->Close();
  delete output;
}

struct HalfLifeResult {
  Double_t value = 0, error = 0;
  Bool_t valid = kFALSE;
};

struct ClusterCut {
  Double_t mean_x = 0, sigma_x = 1, mean_y = 0, sigma_y = 1;
  TF2 *gaussian2d = nullptr;
};

const Int_t TIME_LOWER_NS = 0, TIME_UPPER_NS = 300, TIME_BIN_WIDTH_NS = 2;
// 100 ns, not 65: on simulated doubles the waveform fit reshapes the
// distribution below ~100 ns and the exponential comes out 0.2 ns long there;
// from 100 ns the input half-life is recovered. Above ~200 ns the second pulse
// runs off the end of the recorded window and the acceptance falls.
const Int_t FIT_LOWER_NS = 100, FIT_UPPER_NS = 200;
const Double_t NOMINAL_CUT_SIGMA = 2.0;

ClusterCut FitCluster(TH2F *LO1vsLO2) {
  ClusterCut cut;
  cut.gaussian2d =
      new TF2("gaussian2d", "[0]*TMath::Gaus(x,[1],[2])*TMath::Gaus(y,[3],[4])",
              0, 200, 0, 200);
  cut.gaussian2d->SetParameters(LO1vsLO2->GetMaximum(), LO1vsLO2->GetMean(1),
                                LO1vsLO2->GetRMS(1), LO1vsLO2->GetMean(2),
                                LO1vsLO2->GetRMS(2));
  LO1vsLO2->Fit(cut.gaussian2d, "Q");
  cut.mean_x = cut.gaussian2d->GetParameter(1);
  cut.sigma_x = TMath::Abs(cut.gaussian2d->GetParameter(2));
  cut.mean_y = cut.gaussian2d->GetParameter(3);
  cut.sigma_y = TMath::Abs(cut.gaussian2d->GetParameter(4));
  std::cout << "2D Gaussian fit: " << std::endl;
  std::cout << "Peak 1 mean: " << cut.mean_x << " +/- " << cut.sigma_x
            << std::endl;
  std::cout << "Peak 2 mean: " << cut.mean_y << " +/- " << cut.sigma_y
            << std::endl;
  return cut;
}

// Time differences of the events within cut_sigma of the cluster centre, in
// units of the fitted widths.
TH1F *SelectTimeDifferences(TTree *features_tree, const ClusterCut &cut,
                            Double_t cut_sigma) {
  Float_t peak1_light_output, peak2_light_output, time_difference;
  features_tree->SetBranchAddress("peak1_light_output", &peak1_light_output);
  features_tree->SetBranchAddress("peak2_light_output", &peak2_light_output);
  features_tree->SetBranchAddress("time_difference", &time_difference);

  TH1F *time_diff_hist = new TH1F(
      "", Form("; Time Difference [ns]; Counts / %d ns", TIME_BIN_WIDTH_NS),
      (TIME_UPPER_NS - TIME_LOWER_NS) / TIME_BIN_WIDTH_NS, TIME_LOWER_NS,
      TIME_UPPER_NS);
  time_diff_hist->Sumw2();

  Int_t num_entries = features_tree->GetEntries();
  for (Int_t j = 0; j < num_entries; j++) {
    features_tree->GetEntry(j);
    Double_t dist_x = (peak1_light_output - cut.mean_x) / cut.sigma_x;
    Double_t dist_y = (peak2_light_output - cut.mean_y) / cut.sigma_y;
    if (TMath::Sqrt(dist_x * dist_x + dist_y * dist_y) < cut_sigma)
      time_diff_hist->Fill(time_difference);
  }
  return time_diff_hist;
}

// Likelihood, not chi2: the tail bins hold tens of counts, and a chi2 fit
// with errors taken from the bin contents overweights downward fluctuations
// there. On simulated doubles that shortened the recovered half-life by
// 0.3 ns; the likelihood fit recovers the input.
HalfLifeResult FitExponential(TH1F *time_diff_hist, TF1 *exponential) {
  HalfLifeResult result;
  exponential->SetRange(FIT_LOWER_NS, FIT_UPPER_NS);
  exponential->SetParameters(time_diff_hist->GetMaximum(), 100);
  exponential->SetParNames("Amplitude", "Lifetime");
  TFitResultPtr fit = time_diff_hist->Fit(exponential, "RLQS");
  if (!fit.Get() || !fit->IsValid())
    return result;
  result.value = exponential->GetParameter(1) * TMath::Log(2);
  result.error = exponential->GetParError(1) * TMath::Log(2);
  // Minuit reports success on fits that ran away on a starved histogram;
  // only a half-life in the physical range with a finite, smaller error
  // counts.
  result.valid = TMath::Finite(result.value) && TMath::Finite(result.error) &&
                 result.value > 1.0 && result.value < 100.0 &&
                 result.error > 0 && result.error < result.value;
  return result;
}

HalfLifeResult
FitAndExtractHalfLife(const TString &fitted_name = "fitted_doubles.root",
                      const TString &results_name = "half_life_results.root",
                      const TString &plot_prefix = "",
                      Bool_t reprocess = kFALSE,
                      Double_t cut_sigma = NOMINAL_CUT_SIGMA) {
  HalfLifeResult result;
  if (!reprocess)
    return result;
  TString input_filepath = "root_files/" + fitted_name;
  TFile *input = new TFile(input_filepath, "READ");
  TTree *features_tree = static_cast<TTree *>(input->Get("features"));
  TH2F *LO1vsLO2 =
      static_cast<TH2F *>(input->Get("Peak1 vs Peak2 Light Output"));

  ClusterCut cut = FitCluster(LO1vsLO2);
  TH1F *time_diff_hist = SelectTimeDifferences(features_tree, cut, cut_sigma);
  TF1 *exponential = new TF1("exponential", "[0]*TMath::Exp(-x/[1])",
                             FIT_LOWER_NS, FIT_UPPER_NS);
  result = FitExponential(time_diff_hist, exponential);
  std::cout << "Lifetime: " << exponential->GetParameter(1) << " +/- "
            << exponential->GetParError(1) << " ns" << std::endl;
  std::cout << "Half-life: " << result.value << " +/- " << result.error
            << " ns   (cut " << cut_sigma << " sigma)" << std::endl;

  // The cut drawn as what it is: an ellipse cut_sigma fitted widths from the
  // cluster centre on each axis. The histogram drawn is a copy without the
  // fitted Gaussian, which ROOT would otherwise paint over the cluster.
  TH2F *shown_2d =
      static_cast<TH2F *>(LO1vsLO2->Clone(PlottingUtils::GetRandomName()));
  shown_2d->SetDirectory(nullptr);
  shown_2d->GetListOfFunctions()->Clear();
  TCanvas *canvas_2d = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureAndDraw2DHistogram(shown_2d, canvas_2d);
  TEllipse *cut_ellipse = new TEllipse(
      cut.mean_x, cut.mean_y, cut_sigma * cut.sigma_x, cut_sigma * cut.sigma_y);
  cut_ellipse->SetFillStyle(0);
  cut_ellipse->SetLineColor(kBlack);
  cut_ellipse->SetLineWidth(PlottingUtils::GetLineWidth());
  cut_ellipse->Draw();
  std::vector<TString> cut_labels;
  cut_labels.push_back(Form("Fiducial cut, %.1f#sigma", cut_sigma));
  TLegend *cut_legend = AddCornerLegend(canvas_2d, cut_labels, kTRUE);
  cut_legend->AddEntry(cut_ellipse, cut_labels[0], "l");
  PlottingUtils::SaveFigure(canvas_2d, plot_prefix + "fitted_2d_gaussian", "",
                            PlotSaveOptions::kLINEAR);

  // The fit is drawn over its own range only: below it the waveform fit
  // reshapes the distribution and above it the acceptance falls, so the curve
  // carried on there would sit off the data for reasons that are not decay.
  TH1F *shown_hist = static_cast<TH1F *>(
      time_diff_hist->Clone(PlottingUtils::GetRandomName()));
  shown_hist->SetDirectory(nullptr);
  shown_hist->GetListOfFunctions()->Clear();
  PlottingUtils::ConfigureHistogram(shown_hist, kBlack);
  shown_hist->SetMarkerStyle(20);
  shown_hist->SetMarkerSize(0.9);
  Double_t data_max = shown_hist->GetMaximum();

  TF1 *fit_curve =
      static_cast<TF1 *>(exponential->Clone(PlottingUtils::GetRandomName()));
  fit_curve->SetRange(FIT_LOWER_NS, FIT_UPPER_NS);
  fit_curve->SetNpx(400);
  fit_curve->SetLineColor(kRed + 1);
  fit_curve->SetLineStyle(1);
  fit_curve->SetLineWidth(PlottingUtils::GetLineWidth());

  TCanvas *canvas_time = PlottingUtils::GetConfiguredCanvas();
  shown_hist->SetMinimum(0);
  shown_hist->SetMaximum(1.4 * data_max);
  shown_hist->Draw("E");
  fit_curve->Draw("SAME");

  std::vector<TString> time_labels;
  time_labels.push_back(Form("Data, %.1f#sigma cut", cut_sigma));
  time_labels.push_back(
      Form("Exponential fit, %d#minus%d ns", FIT_LOWER_NS, FIT_UPPER_NS));
  TLegend *time_legend = AddCornerLegend(canvas_time, time_labels, kFALSE);
  time_legend->AddEntry(shown_hist, time_labels[0], "lep");
  time_legend->AddEntry(fit_curve, time_labels[1], "l");
  PlottingUtils::AddText(
      Form("t_{1/2} = %.2f #pm %.2f ns", result.value, result.error),
      1.0 - canvas_time->GetRightMargin() - 0.02,
      CornerLegendBottom(canvas_time, (Int_t)time_labels.size()) - 0.03);

  // The log variant needs a positive minimum, which the linear one should
  // not have, so the two are saved separately.
  PlottingUtils::SaveFigure(canvas_time, plot_prefix + "time_difference_fit",
                            "", PlotSaveOptions::kLINEAR);
  shown_hist->SetMinimum(0.5);
  shown_hist->SetMaximum(20.0 * data_max);
  PlottingUtils::SaveFigure(canvas_time, plot_prefix + "time_difference_fit",
                            "", PlotSaveOptions::kLOG);

  exponential->SetRange(TIME_LOWER_NS, TIME_UPPER_NS);

  TString output_filepath = "root_files/" + results_name;
  TFile *output = new TFile(output_filepath, "RECREATE");
  LO1vsLO2->Write("2D_Gaussian_Fit");
  time_diff_hist->Write("Time_Difference");
  cut.gaussian2d->Write("gaussian2d_fit");
  exponential->Write("exponential_fit");
  output->Close();

  delete canvas_2d;
  delete canvas_time;
  delete shown_hist;
  delete shown_2d;
  delete fit_curve;
  delete time_diff_hist;
  delete cut.gaussian2d;
  delete exponential;
  delete output;

  input->Close();
  delete input;
  return result;
}

// The quoted uncertainty is the sensitivity of the half-life to where the
// fiducial cut is drawn, not the parabolic error of one fit: refit with the
// cut radius stepped from 0.5 to 5 sigma (below that the fit is noise-limited,
// above it the selection no longer changes) and take the spread. This is the
// perturbation analysis of Fondement et al., Nucl. Phys. A 1075 (2026) 123485.
HalfLifeResult ScanCutWidth(const TString &fitted_name = "fitted_doubles.root",
                            const TString &results_name = "cut_scan.root",
                            const TString &plot_prefix = "",
                            Bool_t reprocess = kFALSE) {
  HalfLifeResult summary;
  if (!reprocess)
    return summary;
  TString input_filepath = "root_files/" + fitted_name;
  TFile *input = new TFile(input_filepath, "READ");
  TTree *features_tree = static_cast<TTree *>(input->Get("features"));
  TH2F *LO1vsLO2 =
      static_cast<TH2F *>(input->Get("Peak1 vs Peak2 Light Output"));
  ClusterCut cut = FitCluster(LO1vsLO2);

  const Double_t k_min = 0.5, k_max = 5.0, k_step = 0.1;
  std::vector<Double_t> ks, values, errors;
  TF1 *exponential = new TF1("exponential_scan", "[0]*TMath::Exp(-x/[1])",
                             FIT_LOWER_NS, FIT_UPPER_NS);
  std::cout << "Cut-width scan:" << std::endl;
  for (Double_t k = k_min; k <= k_max + 1e-9; k += k_step) {
    TH1F *time_diff_hist = SelectTimeDifferences(features_tree, cut, k);
    HalfLifeResult r = FitExponential(time_diff_hist, exponential);
    if (r.valid) {
      ks.push_back(k);
      values.push_back(r.value);
      errors.push_back(r.error);
      std::cout << "  k = " << std::fixed << std::setprecision(1) << k
                << "   t1/2 = " << std::setprecision(3) << r.value << " +/- "
                << r.error << " ns   (" << (Int_t)time_diff_hist->GetEntries()
                << " events)" << std::endl;
    }
    delete time_diff_hist;
  }
  delete exponential;

  Int_t n = (Int_t)ks.size();
  if (n == 0) {
    input->Close();
    delete input;
    return summary;
  }
  Double_t sw = 0, swx = 0, sx = 0, sxx = 0;
  for (Int_t i = 0; i < n; i++) {
    Double_t w = 1.0 / (errors[i] * errors[i]);
    sw += w;
    swx += w * values[i];
    sx += values[i];
    sxx += values[i] * values[i];
  }
  Double_t mean = swx / sw;
  Double_t spread = TMath::Sqrt(TMath::Max(0.0, sxx / n - (sx / n) * (sx / n)));
  Double_t lo = *std::min_element(values.begin(), values.end());
  Double_t hi = *std::max_element(values.begin(), values.end());
  summary.value = mean;
  summary.error = spread;
  summary.valid = kTRUE;
  std::cout << "Cut-width scan summary (" << n << " cuts from " << k_min
            << " to " << k_max << " sigma):" << std::endl;
  std::cout << "  weighted mean t1/2 = " << std::setprecision(3) << mean
            << " ns   spread (rms) = " << spread << " ns   range " << lo
            << " to " << hi << " ns" << std::endl;

  TGraphErrors *graph =
      new TGraphErrors(n, ks.data(), values.data(), nullptr, errors.data());
  TCanvas *canvas = PlottingUtils::GetConfiguredCanvas();
  PlottingUtils::ConfigureGraph(graph, kBlue + 1,
                                "; Cut radius [#sigma]; t_{1/2} [ns]");
  Double_t y_lo = values[0] - errors[0];
  Double_t y_hi = values[0] + errors[0];
  for (Int_t i = 1; i < n; i++) {
    y_lo = TMath::Min(y_lo, values[i] - errors[i]);
    y_hi = TMath::Max(y_hi, values[i] + errors[i]);
  }
  Double_t y_span = y_hi - y_lo;
  Double_t y_min = y_lo - 0.05 * y_span;
  Double_t y_max = y_hi + 0.5 * y_span;
  graph->SetMinimum(y_min);
  graph->SetMaximum(y_max);
  graph->Draw("APE");

  TLine *nominal_line =
      new TLine(NOMINAL_CUT_SIGMA, y_min, NOMINAL_CUT_SIGMA, y_max);
  nominal_line->SetLineColor(kGray + 2);
  nominal_line->SetLineStyle(3);
  nominal_line->SetLineWidth(PlottingUtils::GetLineWidth());
  nominal_line->Draw();
  TLine *mean_line = new TLine(k_min, mean, k_max, mean);
  mean_line->SetLineColor(kRed + 1);
  mean_line->SetLineStyle(2);
  mean_line->SetLineWidth(PlottingUtils::GetLineWidth());
  mean_line->Draw();

  std::vector<TString> labels;
  labels.push_back("Fit at each cut radius");
  labels.push_back(Form("Weighted mean, %.2f ns", mean));
  labels.push_back(Form("Nominal cut, %.0f#sigma", NOMINAL_CUT_SIGMA));
  TLegend *legend = AddCornerLegend(canvas, labels, kFALSE);
  legend->AddEntry(graph, labels[0], "lep");
  legend->AddEntry(mean_line, labels[1], "l");
  legend->AddEntry(nominal_line, labels[2], "l");

  PlottingUtils::SaveFigure(canvas, plot_prefix + "half_life_vs_cut_width", "",
                            PlotSaveOptions::kLINEAR);

  TString output_filepath = "root_files/" + results_name;
  TFile *output = new TFile(output_filepath, "RECREATE");
  graph->Write("half_life_vs_cut_width");
  output->Close();

  delete canvas;
  delete mean_line;
  delete nominal_line;
  delete graph;
  delete cut.gaussian2d;
  delete output;
  input->Close();
  delete input;
  return summary;
}

void HalfLife() {
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF);

  Bool_t reprocess_initial = kTRUE;
  Bool_t reprocess_candidate = kTRUE;
  Bool_t reprocess_waveform = kTRUE;
  Bool_t reprocess_halflife = kTRUE;

  std::vector<TString> input_names = Constants::ALL_OUTPUT_NAMES;

  CalculatePSPvsLO(input_names, reprocess_initial);
  if (reprocess_initial)
    PlotPSPvsLO(input_names);

  std::vector<TString> irradiation_names = Constants::IRRADIATION_DATASETS;

  GetCandidateWaveforms(irradiation_names, reprocess_candidate);
  AnalyzeDoubleWaveforms(reprocess_waveform);
  if (reprocess_waveform)
    PlotPSPvsLO({"double_waveforms"});
  CreateTemplateWaveforms(reprocess_waveform);
  FitDoubleWaveforms("double_waveforms.root", "fitted_doubles.root",
                     reprocess_waveform);
  PlotDoublePeaks("fitted_doubles.root", "", reprocess_halflife);
  FitAndExtractHalfLife("fitted_doubles.root", "half_life_results.root", "",
                        reprocess_halflife);
  ScanCutWidth("fitted_doubles.root", "cut_scan.root", "", reprocess_halflife);
}

// Redraws the half-life stage's figures from the stored double-waveform fits,
// and the first 100 example fits by refitting just those waveforms, without
// rerunning the earlier stages. Run with
//   root -l -b -q -e '.L HalfLife.cpp+' -e 'RedrawHalfLifePlots()'
void RedrawHalfLifePlots() {
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF);

  PlotDoublePeaks("fitted_doubles.root", "", kTRUE);
  FitAndExtractHalfLife("fitted_doubles.root", "half_life_results.root", "",
                        kTRUE);
  ScanCutWidth("fitted_doubles.root", "cut_scan.root", "", kTRUE);

  std::vector<Int_t> example_entries;
  for (Int_t i = 0; i < 100; i++)
    example_entries.push_back(i);
  PlotDoubleWaveformExamples(example_entries);
}
