/*
 * root_writer.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file root_writer.cpp
 * @brief ROOT output: TTree of the results, configuration, and RC plots (see header).
 */
#include "rcslacpol/io/root_writer.hpp"

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TObjString.h>
#include <TPad.h>
#include <TMultiGraph.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace rcslacpol::output {

namespace {

const int kColors[] = {kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kBlack, kViolet + 1,
                       kAzure + 7, kPink + 9};
int color(std::size_t i) { return kColors[i % (sizeof kColors / sizeof kColors[0])]; }

/// A group of points drawn as curves (same beam energy and same angle, or same Q2).
struct Series {
  std::string label;
  std::vector<std::size_t> idx;
};

std::vector<Series> make_series(const std::vector<PointResult>& rows) {
  auto same = [](double a, double b, double rel) { return std::fabs(a - b) <= rel * std::max(std::fabs(a), 1e-12); };
  std::vector<Series> out;
  int mode = 0;  // 0 undefined, 1 constant angle, 2 constant Q2
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto& r = rows[i];
    bool join = false;
    if (!out.empty()) {
      const auto& f = rows[out.back().idx.front()];
      if (same(r.E_GeV, f.E_GeV, 1e-6)) {
        const bool th = std::fabs(r.theta_deg - f.theta_deg) < 1e-3;
        const bool q2 = same(r.Q2_GeV2, f.Q2_GeV2, 0.01);
        if (mode == 0 && out.back().idx.size() == 1) mode = th ? 1 : (q2 ? 2 : 0);
        join = (mode == 1 && th) || (mode == 2 && q2);
      }
    }
    if (join) {
      out.back().idx.push_back(i);
    } else {
      out.push_back({"", {i}});
      mode = 0;
    }
  }
  // Too fragmented (e.g. every point at its own angle and Q2): one series per beam energy.
  std::size_t singles = 0;
  for (const auto& s : out) singles += (s.idx.size() == 1);
  if (out.size() > 1 && 2 * singles > rows.size()) {
    out.clear();
    for (std::size_t i = 0; i < rows.size(); ++i) {
      auto it = std::find_if(out.begin(), out.end(),
                             [&](const Series& s) { return same(rows[s.idx.front()].E_GeV, rows[i].E_GeV, 1e-6); });
      if (it == out.end())
        out.push_back({"", {i}});
      else
        it->idx.push_back(i);
    }
  }
  for (auto& s : out) {
    const auto& f = rows[s.idx.front()];
    char b[128];
    bool const_th = true, const_q2 = true;
    for (auto i : s.idx) {
      const_th = const_th && std::fabs(rows[i].theta_deg - f.theta_deg) < 1e-3;
      const_q2 = const_q2 && same(rows[i].Q2_GeV2, f.Q2_GeV2, 0.01);
    }
    if (const_th && s.idx.size() > 1)
      std::snprintf(b, sizeof b, "E = %.3f GeV, #theta = %.2f^{o}", f.E_GeV, f.theta_deg);
    else if (const_q2 && s.idx.size() > 1)
      std::snprintf(b, sizeof b, "E = %.3f GeV, Q^{2} = %.3f GeV^{2}", f.E_GeV, f.Q2_GeV2);
    else
      std::snprintf(b, sizeof b, "E = %.3f GeV", f.E_GeV);
    s.label = b;
  }
  return out;
}

class RootWriter : public ResultWriter {
 public:
  RootWriter(bool tree, bool pdf) : want_tree_(tree), want_pdf_(pdf) {}

  void begin(const RunInfo& info) override {
    info_ = info;
    gROOT->SetBatch(kTRUE);
    const auto& cols = result_columns();
    values_.assign(cols.size(), 0.0);
    if (!want_tree_) return;
    root_name_ = join_path(info.output_dir, "results.root");
    if (!info.overwrite && std::ifstream(root_name_).good())
      throw std::runtime_error("output file " + root_name_ + " exists (set run.overwrite = true or use --force)");
    file_ = std::make_unique<TFile>(root_name_.c_str(), "RECREATE");
    if (!file_ || file_->IsZombie()) throw std::runtime_error("could not create " + root_name_);
    tree_ = new TTree("rc", ("RCSLACPOL radiative corrections: " + info.title).c_str());
    tree_->Branch("point", &point_, "point/I")->SetTitle("kinematic point (input order)");
    tree_->Branch("status", &status_, "status/i")->SetTitle(status_legend());
    for (std::size_t i = 0; i < cols.size(); ++i) {
      std::string title = cols[i].description;
      if (cols[i].unit[0] != '\0') title += std::string(" [") + cols[i].unit + "]";
      tree_->Branch(cols[i].name, &values_[i], (std::string(cols[i].name) + "/D").c_str())->SetTitle(title.c_str());
    }
  }

  void write(const PointResult& r) override {
    rows_.push_back(r);
    if (!tree_) return;
    point_ = r.point;
    status_ = r.status;
    const auto& cols = result_columns();
    for (std::size_t i = 0; i < cols.size(); ++i) values_[i] = r.*cols[i].member;
    tree_->Fill();
    if (rows_.size() % 10 == 0) tree_->AutoSave("SaveSelf");  // keep the file usable if the run stops
  }

  void end() override {
    if (file_) {
      file_->cd();
      tree_->Write("", TObject::kOverwrite);
      TObjString(info_.config_toml.c_str()).Write("run_config");
      TObjString((info_.version + "; started " + info_.started).c_str()).Write("program");
    }
    make_plots();
    if (file_) file_->Close();
  }

  std::vector<std::string> files() const override {
    std::vector<std::string> f;
    if (want_tree_) f.push_back(root_name_);
    if (want_pdf_) f.push_back(join_path(info_.output_dir, "rc_plots.pdf"));
    return f;
  }

 private:
  /// "auto": W if most points are in the resonance region (W < 2 GeV), else x.
  void choose_axis() {
    use_W_ = info_.plot_x_axis == "W";
    if (info_.plot_x_axis == "auto") {
      std::size_t res = 0;
      for (const auto& r : rows_) res += (r.W_GeV < 2.0);
      use_W_ = 2 * res > rows_.size();
    }
  }
  double xval(const PointResult& r) const { return use_W_ ? r.W_GeV : r.x; }
  const char* xtitle() const { return use_W_ ? "W [GeV]" : "x"; }

  /// Graph of f(point) vs the plot abscissa for the points `idx`, sorted, non-finite skipped.
  template <class F>
  TGraph* graph(const std::vector<std::size_t>& idx, F f, const char* name, int col, int marker) {
    std::vector<std::pair<double, double>> xy;
    for (auto i : idx) {
      const double x = xval(rows_[i]), y = f(rows_[i]);
      if (std::isfinite(x) && std::isfinite(y)) xy.emplace_back(x, y);
    }
    std::sort(xy.begin(), xy.end());
    auto* g = new TGraph(static_cast<int>(xy.size()));
    for (std::size_t k = 0; k < xy.size(); ++k) g->SetPoint(static_cast<int>(k), xy[k].first, xy[k].second);
    g->SetName(name);
    g->SetLineColor(col);
    g->SetMarkerColor(col);
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(0.7);
    g->SetLineWidth(2);
    return g;
  }

  /// One panel: several graphs in a TMultiGraph with a legend.
  void panel(TVirtualPad* pad, const std::string& title, const std::vector<std::pair<TGraph*, std::string>>& gs) {
    pad->cd();
    pad->SetGrid();
    auto* mg = new TMultiGraph();
    mg->SetTitle(title.c_str());
    std::vector<double> ys;
    bool any = false;
    for (const auto& [g, label] : gs) {
      if (g->GetN() == 0) continue;
      mg->Add(static_cast<TGraph*>(g->Clone()), "LP");
      for (int k = 0; k < g->GetN(); ++k) ys.push_back(g->GetPointY(k));
      any = true;
    }
    if (!any) return;
    mg->Draw("A");
    // Robust vertical range: near the pion threshold or the elastic peak the corrections
    // diverge (sigma_Born -> 0); the canvas shows the 5-95 % band (+50 %), the graphs in
    // the file keep every point.
    std::sort(ys.begin(), ys.end());
    const double lo = ys[ys.size() * 5 / 100], hi = ys[(ys.size() * 95) / 100 == ys.size() ? ys.size() - 1 : ys.size() * 95 / 100];
    double span = hi - lo;
    if (span <= 0.0) span = std::max(std::fabs(hi), 1e-6);
    const double ymin = std::max(ys.front(), lo - 0.5 * span), ymax = std::min(ys.back(), hi + 0.5 * span);
    if (ymax > ymin) {
      mg->SetMinimum(ymin - 0.05 * (ymax - ymin));
      mg->SetMaximum(ymax + 0.05 * (ymax - ymin));
    }
    if (gs.size() > 1) {
      auto* leg = new TLegend(0.32, 0.20);  // width, height: automatic placement (ROOT >= 6.18)
      leg->SetBorderSize(0);
      leg->SetFillStyle(1001);
      leg->SetFillColorAlpha(kWhite, 0.8);
      leg->SetTextSize(0.045);
      for (const auto& [g, label] : gs)
        if (g->GetN() > 0) leg->AddEntry(g, label.c_str(), "lp");
      leg->Draw();
      keep_.push_back(leg);
    }
    keep_.push_back(mg);
  }

  /// Canvas with a page title and a sub-pad divided into nx x ny panels.
  TPad* titled_canvas(const std::string& name, const std::string& title, int nx, int ny) {
    auto* c = new TCanvas(name.c_str(), title.c_str(), 1400, 1000);
    c->cd();
    auto* lab = new TLatex(0.5, 0.975, title.c_str());
    lab->SetNDC();
    lab->SetTextAlign(22);
    lab->SetTextSize(0.028);
    lab->Draw();
    auto* body = new TPad((name + "_body").c_str(), "", 0.0, 0.0, 1.0, 0.95);
    body->Draw();
    body->Divide(nx, ny, 0.004, 0.004);
    keep_.push_back(lab);
    canvases_.push_back(c);
    return body;
  }

  void make_plots() {
    if (rows_.empty()) return;
    choose_axis();
    gStyle->SetOptStat(0);
    gStyle->SetTitleFontSize(0.06);
    gStyle->SetLabelSize(0.045, "XY");
    gStyle->SetTitleSize(0.05, "XY");
    gStyle->SetTitleOffset(1.25, "Y");
    gStyle->SetPadLeftMargin(0.15);
    gStyle->SetPadBottomMargin(0.13);
    gStyle->SetPadTopMargin(0.10);
    gStyle->SetPaperSize(28.0, 20.0);  // PDF page matching the 1400 x 1000 canvases
    const auto series = make_series(rows_);
    TDirectory* top = nullptr;
    if (file_) top = file_->mkdir("plots", "radiative-correction plots");
    const std::string pdf = join_path(info_.output_dir, "rc_plots.pdf");
    const std::string xt = xtitle();

    // ---- overview: coverage and all series overlaid ----
    TPad* cov = titled_canvas("c_overview", "RCSLACPOL: " + info_.title, 2, 2);
    std::vector<std::pair<TGraph*, std::string>> g_cov, g_du, g_arc, g_frc;
    for (std::size_t s = 0; s < series.size(); ++s) {
      const auto& idx = series[s].idx;
      const int col = color(s);
      std::vector<std::pair<double, double>> pts;
      auto* gq = new TGraph();
      gq->SetName(("g_coverage_" + std::to_string(s + 1)).c_str());
      for (auto i : idx) gq->SetPoint(gq->GetN(), rows_[i].x, rows_[i].Q2_GeV2);
      gq->SetMarkerStyle(20);
      gq->SetMarkerSize(0.6);
      gq->SetMarkerColor(col);
      gq->SetLineColor(col);
      g_cov.push_back({gq, series[s].label});
      g_du.push_back({graph(idx, [](const PointResult& r) { return 100 * r.delta_unpol; }, "g", col, 20), series[s].label});
      g_arc.push_back({graph(idx, [](const PointResult& r) { return r.A_rc_additive; }, "g", col, 20), series[s].label});
      g_frc.push_back({graph(idx, [](const PointResult& r) { return r.f_rc; }, "g", col, 20), series[s].label});
    }
    // coverage drawn as markers only
    {
      cov->cd(1);
      gPad->SetGrid();
      auto* mg = new TMultiGraph();
      mg->SetTitle("kinematic coverage;x;Q^{2} [GeV^{2}]");
      double qmin = 1e300, qmax = -1e300;
      for (auto& [g, l] : g_cov) {
        mg->Add(static_cast<TGraph*>(g->Clone()), "P");
        for (int k = 0; k < g->GetN(); ++k) qmin = std::min(qmin, g->GetPointY(k)), qmax = std::max(qmax, g->GetPointY(k));
      }
      mg->Draw("A");
      if (qmax > 0 && qmax - qmin < 0.1 * qmax) {  // (nearly) constant Q2: do not zoom on the rounding
        mg->SetMinimum(0.8 * qmin);
        mg->SetMaximum(1.2 * qmax);
      }
      keep_.push_back(mg);
    }
    panel(cov->cd(2), "#delta_{u} = #sigma_{rad}/#sigma_{Born} - 1 (unpolarized);" + xt + ";#delta_{u} [%]", g_du);
    panel(cov->cd(3), "A_{rc} = A_{Born} - A_{rad};" + xt + ";A_{rc}", g_arc);
    panel(cov->cd(4), "radiative dilution f_{rc};" + xt + ";f_{rc}", g_frc);
    if (top) {
      top->cd();
      canvases_.back()->Write();
      for (auto* v : {&g_cov, &g_du, &g_arc, &g_frc})
        for (std::size_t s = 0; s < v->size(); ++s) {
          const char* base = v == &g_cov ? "g_coverage_" : v == &g_du ? "g_delta_unpol_" : v == &g_arc ? "g_A_rc_additive_" : "g_f_rc_";
          (*v)[s].first->SetName((base + std::to_string(s + 1)).c_str());
          (*v)[s].first->SetTitle(series[s].label.c_str());
          (*v)[s].first->Write();
        }
    }
    if (want_pdf_) canvases_.back()->Print((pdf + "(").c_str(), "pdf");

    // ---- one directory and one summary canvas per series ----
    for (std::size_t s = 0; s < series.size(); ++s) {
      const auto& idx = series[s].idx;
      char dname[32];
      std::snprintf(dname, sizeof dname, "series_%02zu", s + 1);
      auto G = [&](auto f, const char* name, int col, int marker) { return graph(idx, f, name, col, marker); };
      const int c1 = kBlue + 1, c2 = kRed + 1, c3 = kGreen + 2;
      auto* du_i = G([](const PointResult& r) { return 100 * r.delta_unpol_int; }, "g_delta_unpol_int", c1, 24);
      auto* du = G([](const PointResult& r) { return 100 * r.delta_unpol; }, "g_delta_unpol", c2, 20);
      auto* dp_i = G([](const PointResult& r) { return 100 * r.delta_pol_int; }, "g_delta_pol_int", c1, 24);
      auto* dp = G([](const PointResult& r) { return 100 * r.delta_pol; }, "g_delta_pol", c2, 20);
      auto frac = [](double tail, double sig) { return 100 * tail / sig; };
      auto* te = G([&](const PointResult& r) { return frac(r.tail_elastic_unpol, r.sigma_int_unpol); }, "g_tail_elastic", c1, 20);
      auto* tq = G([&](const PointResult& r) { return frac(r.tail_quasielastic_unpol, r.sigma_int_unpol); },
                   "g_tail_quasielastic", c3, 21);
      auto* ti = G([&](const PointResult& r) { return frac(r.tail_inelastic_unpol, r.sigma_int_unpol); }, "g_tail_inelastic",
                   c2, 22);
      auto* ab = G([](const PointResult& r) { return r.A_born; }, "g_A_born", kBlack, 20);
      auto* ai = G([](const PointResult& r) { return r.A_int; }, "g_A_int", c1, 24);
      auto* ar = G([](const PointResult& r) { return r.A_rad; }, "g_A_rad", c2, 21);
      auto* rca = G([](const PointResult& r) { return r.A_rc_additive; }, "g_A_rc_additive", c1, 20);
      auto* rcf = G([](const PointResult& r) { return r.A_rc_with_frc; }, "g_A_rc_with_frc", c2, 24);
      auto* frc = G([](const PointResult& r) { return r.f_rc; }, "g_f_rc", kBlack, 20);
      auto* tb = G([](const PointResult& r) { return r.t_before_X0; }, "g_t_before", c1, 20);
      auto* ta = G([](const PointResult& r) { return r.t_after_X0; }, "g_t_after", c2, 21);

      TPad* c = titled_canvas("c_summary_" + std::to_string(s + 1), series[s].label, 3, 2);
      panel(c->cd(1), "unpolarized correction;" + xt + ";#delta_{u} [%]",
            {{du_i, "internal"}, {du, "internal + external"}});
      panel(c->cd(2), "polarized correction;" + xt + ";#delta_{p} [%]", {{dp_i, "internal"}, {dp, "internal + external"}});
      panel(c->cd(3), "internal tails / #sigma_{int} (unpolarized);" + xt + ";fraction [%]",
            {{te, "elastic"}, {tq, "quasi-elastic"}, {ti, "inelastic"}});
      panel(c->cd(4), "asymmetries;" + xt + ";A", {{ab, "Born"}, {ai, "internal"}, {ar, "internal + external"}});
      panel(c->cd(5), "asymmetry corrections;" + xt + ";A_{rc}",
            {{rca, "A_{Born} - A_{rad}"}, {rcf, "A_{Born} - A_{rad}/f_{rc}"}});
      panel(c->cd(6), "radiative dilution;" + xt + ";f_{rc}", {{frc, "f_{rc}"}});
      if (top) {
        TDirectory* d = top->mkdir(dname, series[s].label.c_str());
        d->cd();
        for (TGraph* g : {du_i, du, dp_i, dp, te, tq, ti, ab, ai, ar, rca, rcf, frc, tb, ta}) {
          g->SetTitle(series[s].label.c_str());
          g->Write();
        }
        canvases_.back()->SetName("c_summary");
        canvases_.back()->Write();
      }
      if (want_pdf_)  // ")" closes the file
        canvases_.back()->Print((s + 1 == series.size() ? pdf + ")" : pdf).c_str(), "pdf");
    }
  }

  bool want_tree_, want_pdf_;
  RunInfo info_;
  std::unique_ptr<TFile> file_;
  TTree* tree_ = nullptr;  // owned by file_
  int point_ = 0;
  unsigned status_ = 0;
  std::vector<double> values_;
  std::vector<PointResult> rows_;
  std::vector<TObject*> keep_;  // multigraphs, legends, labels (released at exit)
  std::vector<TCanvas*> canvases_;
  bool use_W_ = false;
  std::string root_name_;
};

}  // namespace

std::unique_ptr<ResultWriter> make_root_writer(bool tree, bool pdf) { return std::make_unique<RootWriter>(tree, pdf); }

}  // namespace rcslacpol::output
