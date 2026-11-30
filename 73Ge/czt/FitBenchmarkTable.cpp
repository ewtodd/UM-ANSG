// The dissertation appendix's table of fit times on each RooFit backend, from
// FitBenchmark.cpp's results/fit_benchmark_<backend>_<cores>.result: the CPU
// build on one core, the CPU build on every core and the CUDA build, each
// fit's mean wall time and its speed-up over the CPU on one core, and the
// same for the four production fits together (the direct fit and the three
// 01/13 in-situ fits). The numbers the appendix text quotes go to
// fit_benchmark_macros.tex as LaTeX macros: the events fitted, the cores the
// CPU fits kept busy and how far Ge moves between backends.
//
// Usage: root -b -q 'FitBenchmarkTable.cpp+'
#include "ProjectPaths.hpp"

#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

const TString TABLE_PATH =
    TString(gSystem->HomeDirectory()) +
    "/Dissertation/appendices/appendix_au/fit_benchmark_table.tex";
// The numbers the appendix text quotes, as LaTeX macros.
const TString MACROS_PATH =
    TString(gSystem->HomeDirectory()) +
    "/Dissertation/appendices/appendix_au/fit_benchmark_macros.tex";

// One result file: each line a key and the rest of the line its value.
struct BenchmarkRun {
  TString backend;
  Int_t cores = 0;
  std::map<std::string, std::string> values;
  Double_t Number(const std::string &key) const {
    std::map<std::string, std::string>::const_iterator it = values.find(key);
    return it == values.end() ? 0.0 : atof(it->second.c_str());
  }
  std::string Text(const std::string &key) const {
    std::map<std::string, std::string>::const_iterator it = values.find(key);
    return it == values.end() ? std::string("unknown") : it->second;
  }
};

BenchmarkRun ReadRun(const TString &path) {
  BenchmarkRun run;
  std::ifstream in(path.Data());
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    size_t space = line.find(' ');
    if (space == std::string::npos)
      continue;
    run.values[line.substr(0, space)] = line.substr(space + 1);
  }
  run.backend = run.Text("backend").c_str();
  run.cores = (Int_t)run.Number("cores");
  return run;
}

// CPU runs by their cores, fewest first, then the CUDA runs.
Bool_t TableOrder(const BenchmarkRun &a, const BenchmarkRun &b) {
  if (a.backend != b.backend)
    return a.backend == "cpu";
  return a.cores < b.cores;
}

// The four production fits' mean wall times added; 0 if any is missing.
const Int_t N_PRODUCTION_FITS = 4;
const char *const PRODUCTION_FITS[N_PRODUCTION_FITS] = {
    "direct", "insitu", "insitu_cd10", "insitu_cd25"};

Double_t ProductionTotal(const BenchmarkRun &run) {
  Double_t total = 0;
  for (Int_t f = 0; f < N_PRODUCTION_FITS; f++) {
    const Double_t time =
        run.Number(std::string(PRODUCTION_FITS[f]) + "_wall_mean");
    if (!(time > 0))
      return 0;
    total += time;
  }
  return total;
}

// A value for the text, or "??" where a configuration has not timed it yet.
TString MacroValue(Double_t value, Int_t precision) {
  if (!(value > 0))
    return "??";
  return TString::Format("%.*f", precision, value);
}

// Events in millions, from a run's event count.
TString Millions(const BenchmarkRun &run, const std::string &key) {
  return MacroValue(run.Number(key) / 1e6, 2);
}

// The appendix's quoted numbers: the events of the two tabulated fits, the
// cores the CPU fits kept busy on every core, and how far Ge moves between
// backends (rounded up to 0.01 eV).
void WriteMacros(const std::vector<BenchmarkRun> &runs,
                 const BenchmarkRun &reference) {
  const BenchmarkRun *cpu_all = nullptr;
  for (size_t r = 0; r < runs.size(); r++)
    if (runs[r].backend == "cpu" &&
        (cpu_all == nullptr || runs[r].cores > cpu_all->cores))
      cpu_all = &runs[r];
  Double_t ge_spread_ev = 0;
  for (size_t r = 0; r < runs.size(); r++)
    for (Int_t f = 0; f < N_PRODUCTION_FITS; f++) {
      const std::string key = std::string(PRODUCTION_FITS[f]) + "_ge_kev";
      if (!(runs[r].Number(key) > 0) || !(reference.Number(key) > 0))
        continue;
      ge_spread_ev =
          TMath::Max(ge_spread_ev, 1000.0 * TMath::Abs(runs[r].Number(key) -
                                                       reference.Number(key)));
    }
  const Double_t ge_bound_ev =
      TMath::Max(0.01, TMath::Ceil(100.0 * ge_spread_ev) / 100.0);

  std::ofstream out(MACROS_PATH.Data());
  if (!out.is_open()) {
    std::cerr << "ERROR: cannot write " << MACROS_PATH << std::endl;
    return;
  }
  out << "% Written by UM-ANSG 73Ge/czt/FitBenchmarkTable.cpp from "
         "FitBenchmark.cpp's results; \"??\" until a configuration has run."
      << std::endl;
  out << "\\newcommand{\\auDirectEvents}{"
      << Millions(reference, "direct_events") << "}" << std::endl;
  out << "\\newcommand{\\auCuSigEvents}{"
      << Millions(reference, "insitu_sig_events") << "}" << std::endl;
  out << "\\newcommand{\\auCuBkgEvents}{"
      << Millions(reference, "insitu_bkg_events") << "}" << std::endl;
  out << "\\newcommand{\\auCpuAllCores}{"
      << (cpu_all ? TString::Format("%d", cpu_all->cores) : TString("??"))
      << "}" << std::endl;
  out << "\\newcommand{\\auCoresBusyDirect}{"
      << MacroValue(cpu_all ? cpu_all->Number("direct_cores_busy") : 0, 1)
      << "}" << std::endl;
  out << "\\newcommand{\\auCoresBusySimultaneous}{"
      << MacroValue(cpu_all ? cpu_all->Number("insitu_cores_busy") : 0, 1)
      << "}" << std::endl;
  out << "\\newcommand{\\auGeAgreementEv}{" << MacroValue(ge_bound_ev, 2) << "}"
      << std::endl;
  std::cout << "Wrote " << MACROS_PATH << std::endl;
}

TString RowLabel(const BenchmarkRun &run) {
  if (run.backend == "cuda")
    return "CUDA (GPU)";
  return TString::Format("CPU, %d thread%s", run.cores,
                         run.cores == 1 ? "" : "s");
}

} // namespace

void FitBenchmarkTable() {
  const TString results_dir = Paths::ProjectRootOf(__FILE__) + "/results";
  std::vector<BenchmarkRun> runs;
  void *dir = gSystem->OpenDirectory(results_dir);
  if (!dir) {
    std::cerr << "ERROR: cannot open " << results_dir << std::endl;
    return;
  }
  const char *entry = nullptr;
  while ((entry = gSystem->GetDirEntry(dir)) != nullptr) {
    TString name = entry;
    if (!name.BeginsWith("fit_benchmark_") || !name.EndsWith(".result"))
      continue;
    BenchmarkRun run = ReadRun(results_dir + "/" + name);
    if (run.cores > 0 && (run.backend == "cpu" || run.backend == "cuda"))
      runs.push_back(run);
  }
  gSystem->FreeDirectory(dir);
  std::sort(runs.begin(), runs.end(), TableOrder);
  if (runs.empty() || runs[0].backend != "cpu") {
    std::cerr << "ERROR: no CPU benchmark to compare with; run FitBenchmark.cpp"
              << std::endl;
    return;
  }
  const BenchmarkRun &reference = runs[0];
  const char *fits[2] = {"direct", "insitu"};

  std::ofstream out(TABLE_PATH.Data());
  if (!out.is_open()) {
    std::cerr << "ERROR: cannot write " << TABLE_PATH << std::endl;
    return;
  }
  out << "% Written by UM-ANSG 73Ge/czt/FitBenchmarkTable.cpp from "
         "FitBenchmark.cpp's results."
      << std::endl;
  out << "\\begin{tabular}{@{}lcccccc@{}}" << std::endl;
  out << "\t\\toprule" << std::endl;
  out << "\t& \\multicolumn{2}{c}{Direct fit, day~2} & "
         "\\multicolumn{2}{c}{Simultaneous fit, day~1} & "
         "\\multicolumn{2}{c}{All four fits} \\\\"
      << std::endl;
  out << "\t\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}"
      << std::endl;
  out << "\tBackend & Time [s] & Speed-up & Time [s] & Speed-up & Time [s] & "
         "Speed-up \\\\"
      << std::endl;
  out << "\t\\midrule" << std::endl;
  const Double_t reference_total = ProductionTotal(reference);
  for (size_t r = 0; r < runs.size(); r++) {
    out << "\t" << RowLabel(runs[r]);
    for (Int_t f = 0; f < 2; f++) {
      const std::string key = std::string(fits[f]) + "_wall_mean";
      const Double_t time = runs[r].Number(key);
      const Double_t speedup = time > 0 ? reference.Number(key) / time : 0;
      out << " & " << std::fixed << std::setprecision(1) << time << " & "
          << speedup;
    }
    // Dashes for a configuration that has not timed all four fits.
    const Double_t total = ProductionTotal(runs[r]);
    if (total > 0 && reference_total > 0)
      out << " & " << std::fixed << std::setprecision(1) << total << " & "
          << reference_total / total;
    else
      out << " & --- & ---";
    out << " \\\\" << std::endl;
  }
  out << "\t\\bottomrule" << std::endl;
  out << "\\end{tabular}" << std::endl;
  out.close();
  std::cout << "Wrote " << TABLE_PATH << std::endl;

  WriteMacros(runs, reference);

  std::cout << "Events fitted: direct " << reference.Text("direct_events")
            << ", simultaneous " << reference.Text("insitu_sig_events")
            << " (signal) + " << reference.Text("insitu_bkg_events")
            << " (background)" << std::endl;
  for (size_t r = 0; r < runs.size(); r++) {
    std::cout << RowLabel(runs[r]) << ": CPU " << runs[r].Text("cpu_model")
              << ", GPU " << runs[r].Text("gpu_model");
    for (Int_t f = 0; f < 2; f++) {
      const std::string fit = fits[f];
      const Double_t shift_ev = 1000.0 * (runs[r].Number(fit + "_ge_kev") -
                                          reference.Number(fit + "_ge_kev"));
      std::cout << "; " << fit << " " << std::fixed << std::setprecision(1)
                << runs[r].Number(fit + "_wall_min") << "-"
                << runs[r].Number(fit + "_wall_max") << " s, "
                << runs[r].Number(fit + "_cores_busy") << " cores busy, Ge "
                << std::setprecision(5) << runs[r].Number(fit + "_ge_kev")
                << " keV (" << std::showpos << std::setprecision(3) << shift_ev
                << std::noshowpos << " eV from the reference)"
                << (runs[r].Number(fit + "_converged") > 0 ? "" : " [FAILED]");
    }
    std::cout << std::endl;
  }
}
