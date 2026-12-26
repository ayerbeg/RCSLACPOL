/*
 * make_figures.C
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// make_figures.C -- figures of the Physics manual computed with rcslacpol_cpp.
//
// Reads the result tables of the four runs of this directory and writes
//   fig_anatomy_res.pdf      (res_eg1b.toml: resonance region, versus W)
//   fig_anatomy_dis.pdf      (dis_e155.toml: DIS region, versus x)
//   fig_anatomy_nuclear.pdf  (res_eg1b_nd3.toml, dis_e142_he3.toml: deuteron and 3He)
// The model figures are made by make_model_figures.C.
//
// Usage (from this directory, after the runs):
//   rcslacpol_cpp res_eg1b.toml --force
//   rcslacpol_cpp dis_e155.toml --force
//   rcslacpol_cpp res_eg1b_nd3.toml --force    (about 15 min)
//   rcslacpol_cpp dis_e142_he3.toml --force    (about 5 min)
//   root -l -b -q make_figures.C
//
// Column numbers are those of the header of results.txt (1-based).

#include <TCanvas.h>
#include <TH1.h>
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

// Axis settings of the four-panel nuclear figure: room for the y title, plain x labels.
void tidy(TPad* pad) {
  auto* h = static_cast<TH1*>(pad->GetListOfPrimitives()->FindObject("hframe"));
  if (!h) return;
  h->GetYaxis()->SetTitleOffset(1.25);
  h->GetXaxis()->SetMoreLogLabels(pad->GetLogx());
  h->GetXaxis()->SetNoExponent(true);
  pad->Modified();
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

  // ---------------------------------------------------------------- nuclear targets
  {
    const auto p = read_table("res_eg1b_out/results.txt");
    const auto d = read_table("res_eg1b_nd3_out/results.txt");
    const auto h = read_table("dis_e142_he3_out/results.txt");
    auto* c = new TCanvas("nuc", "nuc", 1000, 860);
    TPad* q[4];
    for (int i = 0; i < 4; ++i) {
      c->cd();
      const double x0 = 0.5 * (i % 2), y1 = i < 2 ? 1.0 : 0.5;
      q[i] = new TPad(Form("q%d", i), "", x0, y1 - 0.5, x0 + 0.5, y1);
      q[i]->SetLeftMargin(0.20);
      q[i]->SetRightMargin(0.03);
      q[i]->SetTopMargin(0.04);
      q[i]->SetBottomMargin(0.17);
      q[i]->Draw();
    }
    // (a) ND3: Born (16), fully radiated (29), deuteron elastic tail (20), log scale
    frame(q[0], 1.08, 2.0, 0.1, 3e4, "W (GeV)", "#sigma^{u} (nb/sr/GeV)");
    tidy(q[0]);
    q[0]->SetLogy();
    auto* l = legend(0.42, 0.22, 0.97, 0.45);
    auto* g0 = graph(d, 9, 16, kBlack, 1);
    auto* gr = graph(d, 9, 29, copper, 1, 3);
    auto* ge = graph(d, 9, 20, green, 3);
    for (auto* g : {g0, gr, ge}) g->Draw("L");
    l->AddEntry(g0, "Born #sigma_{0}", "l");
    l->AddEntry(gr, "fully radiated #sigma_{R}", "l");
    l->AddEntry(ge, "deuteron elastic tail", "l");
    l->Draw();
    TLatex().DrawLatexNDC(0.25, 0.87, "(a) ND_{3}");
    // (b) f_rc (37) and 5 A_rc (38), NH3 and ND3
    frame(q[1], 1.08, 2.0, -0.9, 1.35, "W (GeV)", "f_{rc},  5 #times A_{rc}");
    tidy(q[1]);
    TLine zero(1.08, 0, 2.0, 0);
    zero.SetLineColor(grey);
    zero.SetLineStyle(3);
    zero.Draw();
    auto* l2 = legend(0.52, 0.19, 0.97, 0.43);
    auto* fp = graph(p, 9, 37, teal, 1);
    auto* fd = graph(d, 9, 37, copper, 1);
    auto* ap = graph(p, 9, 38, teal, 2, 2, 5.0);
    auto* ad = graph(d, 9, 38, copper, 2, 2, 5.0);
    for (auto* g : {fp, fd, ap, ad}) g->Draw("L");
    l2->AddEntry(fp, "f_{rc} NH_{3}", "l");
    l2->AddEntry(fd, "f_{rc} ND_{3}", "l");
    l2->AddEntry(ap, "5 A_{rc} NH_{3}", "l");
    l2->AddEntry(ad, "5 A_{rc} ND_{3}", "l");
    l2->Draw();
    TLatex().DrawLatexNDC(0.25, 0.87, "(b)");
    // (c) 3He: Born (16), fully radiated (29), elastic (20) and quasi-elastic (22) tails
    frame(q[2], 0.014, 0.45, 1e-3, 3e5, "x", "#sigma^{u} (nb/sr/GeV)", true);
    tidy(q[2]);
    q[2]->SetLogy();
    auto* l3 = legend(0.22, 0.22, 0.75, 0.50);
    auto* h0 = graph(h, 7, 16, kBlack, 1);
    auto* hr = graph(h, 7, 29, copper, 1, 3);
    auto* he = graph(h, 7, 20, green, 3);
    auto* hq = graph(h, 7, 22, teal, 4);
    for (auto* g : {h0, hr, he, hq}) g->Draw("L");
    l3->AddEntry(h0, "Born #sigma_{0}", "l");
    l3->AddEntry(hr, "fully radiated #sigma_{R}", "l");
    l3->AddEntry(he, "^{3}He elastic tail", "l");
    l3->AddEntry(hq, "quasi-elastic tail", "l");
    l3->Draw();
    TLatex().DrawLatexNDC(0.25, 0.87, "(c) ^{3}He");
    // (d) f_rc (37), 100 A_rc (38), 100 A_0 (18)
    frame(q[3], 0.014, 0.45, -1.6, 1.35, "x", "f_{rc},  100 #times A", true);
    tidy(q[3]);
    TLine zero2(0.014, 0, 0.45, 0);
    zero2.SetLineColor(grey);
    zero2.SetLineStyle(3);
    zero2.Draw();
    auto* l4 = legend(0.50, 0.22, 0.97, 0.45);
    auto* hf = graph(h, 7, 37, teal, 1);
    auto* ha = graph(h, 7, 38, copper, 1, 3, 100.0);
    auto* hb = graph(h, 7, 18, kBlack, 2, 2, 100.0);
    for (auto* g : {hf, ha, hb}) g->Draw("L");
    l4->AddEntry(hf, "f_{rc}", "l");
    l4->AddEntry(ha, "100 #times A_{rc}", "l");
    l4->AddEntry(hb, "100 #times A_{0}", "l");
    l4->Draw();
    TLatex().DrawLatexNDC(0.25, 0.87, "(d)");
    c->Print("fig_anatomy_nuclear.pdf");
  }
}
