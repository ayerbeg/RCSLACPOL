/*
 * make_figures.C
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// make_figures.C -- figures of the Physics manual computed with rcslacpol_cpp.
//
// Reads the result tables of the two runs of this directory and writes
//   fig_anatomy_res.pdf  (res_eg1b.toml: resonance region, versus W)
//   fig_anatomy_dis.pdf  (dis_e155.toml: DIS region, versus x)
//
// Usage (from this directory, after the two runs):
//   rcslacpol_cpp res_eg1b.toml --force
//   rcslacpol_cpp dis_e155.toml --force
//   root -l -b -q make_figures.C
//
// Column numbers are those of the header of results.txt (1-based).

#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TColor.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

// One table: rows of numbers, comment lines (#) skipped.
std::vector<std::vector<double>> read_table(const char* path) {
  std::vector<std::vector<double>> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream s(line);
    std::vector<double> row;
    double v;
    while (s >> v) row.push_back(v);
    if (!row.empty()) rows.push_back(row);
  }
  return rows;
}

// Graph of column ycol versus column xcol (1-based), with an optional transformation of y.
TGraph* graph(const std::vector<std::vector<double>>& t, int xcol, int ycol, int color, int style,
              int width = 2, double scale = 1.0) {
  auto* g = new TGraph();
  for (const auto& r : t) g->AddPoint(r[xcol - 1], scale * r[ycol - 1]);
  g->SetLineColor(color);
  g->SetLineStyle(style);
  g->SetLineWidth(width);
  return g;
}

// Graph of (column a - column b) versus xcol.
TGraph* graph_diff(const std::vector<std::vector<double>>& t, int xcol, int a, int b, int color,
                   int style) {
  auto* g = new TGraph();
  for (const auto& r : t) g->AddPoint(r[xcol - 1], r[a - 1] - r[b - 1]);
  g->SetLineColor(color);
  g->SetLineStyle(style);
  g->SetLineWidth(2);
  return g;
}

void frame(TPad* pad, double x0, double x1, double y0, double y1, const char* xt, const char* yt,
           bool logx = false) {
  pad->cd();
  pad->SetLogx(logx);
  TH1* h = pad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt);
  h->GetYaxis()->SetTitle(yt);
  h->GetXaxis()->SetTitleSize(0.075);
  h->GetYaxis()->SetTitleSize(0.075);
  h->GetXaxis()->SetLabelSize(0.065);
  h->GetYaxis()->SetLabelSize(0.065);
  h->GetYaxis()->SetTitleOffset(0.75);
  h->GetXaxis()->SetTitleOffset(1.0);
  h->GetXaxis()->SetMoreLogLabels(logx);
  h->GetYaxis()->SetNdivisions(505);
}

TLegend* legend(double x0, double y0, double x1, double y1) {
  auto* l = new TLegend(x0, y0, x1, y1);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextSize(0.06);
  return l;
}

void label(const char* text) {
  TLatex t;
  t.SetNDC();
  t.SetTextSize(0.07);
  t.DrawLatex(0.16, 0.86, text);
}

}  // namespace

void make_figures() {
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  const int teal = TColor::GetColor("#1F5E73"), copper = TColor::GetColor("#B5651D"),
            grey = TColor::GetColor("#5E6B70"), green = TColor::GetColor("#4E8F3A");

  // ---------------------------------------------------------------- resonance region
  {
    const auto t = read_table("res_eg1b_out/results.txt");
    auto* c = new TCanvas("res", "res", 700, 900);
    const double edges[4] = {1.0, 0.66, 0.36, 0.0};
    TPad* p[3];
    for (int i = 0; i < 3; ++i) {
      c->cd();
      p[i] = new TPad(Form("p%d", i), "", 0, edges[i + 1], 1, edges[i]);
      p[i]->SetLeftMargin(0.13);
      p[i]->SetRightMargin(0.03);
      p[i]->SetTopMargin(0.03);
      p[i]->SetBottomMargin(0.17);
      p[i]->Draw();
    }
    // (a) unpolarized cross sections: Born (16), internal (26), full (29), internal elastic tail (20)
    frame(p[0], 1.08, 2.0, 0, 1350, "W (GeV)", "#sigma^{u} (nb/sr/GeV)");
    auto* l = legend(0.50, 0.58, 0.97, 0.96);
    auto* g0 = graph(t, 9, 16, kBlack, 1);
    auto* gi = graph(t, 9, 26, teal, 2);
    auto* gr = graph(t, 9, 29, copper, 1, 3);
    auto* ge = graph(t, 9, 20, green, 3);
    for (auto* g : {g0, gi, gr, ge}) g->Draw("L");
    l->AddEntry(g0, "Born #sigma_{0}", "l");
    l->AddEntry(gi, "internally radiated #sigma_{r}", "l");
    l->AddEntry(gr, "fully radiated #sigma_{R}", "l");
    l->AddEntry(ge, "elastic tail (internal)", "l");
    l->Draw();
    label("(a)");
    // (b) asymmetries: Born (18), internal (28), full (32)
    frame(p[1], 1.08, 2.0, -0.2, 0.42, "W (GeV)", "A_{#parallel}");
    auto* l2 = legend(0.62, 0.66, 0.97, 0.96);
    auto* a0 = graph(t, 9, 18, kBlack, 1);
    auto* ai = graph(t, 9, 28, teal, 2);
    auto* ar = graph(t, 9, 32, copper, 1, 3);
    for (auto* g : {a0, ai, ar}) g->Draw("L");
    l2->AddEntry(a0, "A_{0} (Born)", "l");
    l2->AddEntry(ai, "A_{r} (internal)", "l");
    l2->AddEntry(ar, "A_{R} (full)", "l");
    l2->Draw();
    label("(b)");
    // (c) f_rc (37) and A_rc additive (38)
    frame(p[2], 1.08, 2.0, -0.2, 1.05, "W (GeV)", "f_{rc},  A_{rc}");
    auto* l3 = legend(0.60, 0.25, 0.97, 0.50);
    auto* f = graph(t, 9, 37, teal, 1);
    auto* arc = graph(t, 9, 38, copper, 1, 3);
    TLine zero(1.08, 0, 2.0, 0);
    zero.SetLineColor(grey);
    zero.SetLineStyle(3);
    zero.Draw();
    f->Draw("L");
    arc->Draw("L");
    l3->AddEntry(f, "f_{rc}", "l");
    l3->AddEntry(arc, "A_{rc} = A_{0} #minus A_{R}", "l");
    l3->Draw();
    label("(c)");
    c->Print("fig_anatomy_res.pdf");
  }

  // ---------------------------------------------------------------- DIS region
  {
    const auto t = read_table("dis_e155_out/results.txt");
    auto* c = new TCanvas("dis", "dis", 700, 900);
    const double edges[4] = {1.0, 0.66, 0.36, 0.0};
    TPad* p[3];
    for (int i = 0; i < 3; ++i) {
      c->cd();
      p[i] = new TPad(Form("q%d", i), "", 0, edges[i + 1], 1, edges[i]);
      p[i]->SetLeftMargin(0.13);
      p[i]->SetRightMargin(0.03);
      p[i]->SetTopMargin(0.03);
      p[i]->SetBottomMargin(0.17);
      p[i]->Draw();
    }
    // (a) corrections: delta_unpol_int (33), delta_unpol (35), delta_pol_int (34), delta_pol (36)
    frame(p[0], 0.02, 0.8, -0.5, 2.7, "x", "#delta = #sigma/#sigma_{0} #minus 1", true);
    auto* l = legend(0.55, 0.55, 0.97, 0.96);
    auto* du_i = graph(t, 7, 33, teal, 2);
    auto* du = graph(t, 7, 35, teal, 1, 3);
    auto* dp_i = graph(t, 7, 34, copper, 2);
    auto* dp = graph(t, 7, 36, copper, 1, 3);
    TLine zero(0.02, 0, 0.8, 0);
    zero.SetLineColor(grey);
    zero.SetLineStyle(3);
    zero.Draw();
    for (auto* g : {du_i, du, dp_i, dp}) g->Draw("L");
    l->AddEntry(du_i, "unpolarized, internal", "l");
    l->AddEntry(du, "unpolarized, internal + external", "l");
    l->AddEntry(dp_i, "polarized, internal", "l");
    l->AddEntry(dp, "polarized, internal + external", "l");
    l->Draw();
    label("(a)");
    // (b) asymmetries
    frame(p[1], 0.02, 0.8, 0.0, 0.2, "x", "A_{#parallel}", true);
    auto* l2 = legend(0.60, 0.20, 0.97, 0.54);
    auto* a0 = graph(t, 7, 18, kBlack, 1);
    auto* ai = graph(t, 7, 28, teal, 2);
    auto* ar = graph(t, 7, 32, copper, 1, 3);
    for (auto* g : {a0, ai, ar}) g->Draw("L");
    l2->AddEntry(a0, "A_{0} (Born)", "l");
    l2->AddEntry(ai, "A_{r} (internal)", "l");
    l2->AddEntry(ar, "A_{R} (full)", "l");
    l2->Draw();
    label("(b)");
    // (c) f_rc and 10 x A_rc
    frame(p[2], 0.02, 0.8, 0.0, 1.05, "x", "f_{rc},  10 #times A_{rc}", true);
    auto* l3 = legend(0.60, 0.40, 0.97, 0.66);
    auto* f = graph(t, 7, 37, teal, 1);
    auto* arc = graph(t, 7, 38, copper, 1, 3, 10.0);
    f->Draw("L");
    arc->Draw("L");
    l3->AddEntry(f, "f_{rc}", "l");
    l3->AddEntry(arc, "10 #times A_{rc}", "l");
    l3->Draw();
    label("(c)");
    c->Print("fig_anatomy_dis.pdf");
  }
}
