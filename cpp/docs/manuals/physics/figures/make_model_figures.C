/*
 * make_model_figures.C
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 *
 * Model figures of the Physics manual (kinematic plane, transition weight, F2, R, A1, g1
 * and g2, form factors and Pauli suppression, energy loss).  Plots the tables written by
 * model_tables.cpp; the kinematic curves and the transition weight are computed here.
 *     root -l -b -q make_model_figures.C
 */
#include <TCanvas.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH2D.h>
#include <TAxis.h>
#include <TBox.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TColor.h>
#include <TLatex.h>
#include <TMath.h>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Table = std::vector<std::vector<double>>;
const double Mn = 0.938272;
int C0, C1, C2, C3, C4, C5;

Table read_table(const char* name) {
  Table rows;
  std::ifstream in(std::string("model_tables/") + name);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream s(line);
    std::vector<double> row;
    double v;
    while (s >> v) row.push_back(v);
    if (!row.empty()) rows.push_back(row);
  }
  if (rows.empty()) Error("read_table", "empty or missing model_tables/%s (run model_tables first)", name);
  return rows;
}

// Graph of column yc versus xc (0-based) for the rows whose column sc equals sel (sc < 0: all rows).
TGraph* graph(const Table& t, int xc, int yc, int color, int style = 1, int sc = -1, double sel = 0,
              double scale = 1.0, int width = 2) {
  auto* g = new TGraph();
  for (const auto& r : t)
    if (sc < 0 || std::fabs(r[sc] - sel) < 1e-9)
      if (std::isfinite(r[yc])) g->AddPoint(r[xc], scale * r[yc]);
  g->SetLineColor(color);
  g->SetLineStyle(style);
  g->SetLineWidth(width);
  return g;
}

// Band y +- e (columns yc, ec) for the selected rows.
TGraph* band(const Table& t, int xc, int yc, int ec, int color, int sc = -1, double sel = 0) {
  std::vector<double> x, lo, hi;
  for (const auto& r : t)
    if (sc < 0 || std::fabs(r[sc] - sel) < 1e-9) {
      x.push_back(r[xc]);
      lo.push_back(r[yc] - r[ec]);
      hi.push_back(r[yc] + r[ec]);
    }
  auto* g = new TGraph();
  for (size_t i = 0; i < x.size(); ++i) g->AddPoint(x[i], hi[i]);
  for (size_t i = x.size(); i-- > 0;) g->AddPoint(x[i], lo[i]);
  g->SetFillColorAlpha(color, 0.2);
  g->SetLineWidth(0);
  return g;
}

std::vector<TPad*> row(TCanvas* c, int n, double right = 0.02) {
  std::vector<TPad*> p;
  for (int i = 0; i < n; ++i) {
    c->cd();
    auto* pad = new TPad(Form("%s_%d", c->GetName(), i), "", double(i) / n, 0, double(i + 1) / n, 1);
    pad->SetLeftMargin(0.17);
    pad->SetRightMargin(i == n - 1 ? right : 0.02);
    pad->SetTopMargin(0.09);
    pad->SetBottomMargin(0.16);
    pad->Draw();
    p.push_back(pad);
  }
  return p;
}

void frame(TPad* pad, double x0, double x1, double y0, double y1, const char* xt, const char* yt,
           const char* title, bool logx = false, bool logy = false) {
  pad->cd();
  pad->SetLogx(logx);
  pad->SetLogy(logy);
  pad->SetTickx(1);
  pad->SetTicky(1);
  TH1* h = pad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt);
  h->GetYaxis()->SetTitle(yt);
  for (TAxis* a : {h->GetXaxis(), h->GetYaxis()}) {
    a->SetTitleSize(0.06);
    a->SetLabelSize(0.055);
  }
  h->GetYaxis()->SetTitleOffset(1.35);
  h->GetXaxis()->SetTitleOffset(1.1);
  // intermediate log labels only over short ranges; plain numbers (0.01, 0.1, ...) on x
  h->GetXaxis()->SetMoreLogLabels(logx && x1 / x0 < 50);
  h->GetXaxis()->SetNoExponent(logx && x0 >= 1e-3);
  h->GetYaxis()->SetNdivisions(505);
  h->GetXaxis()->SetNdivisions(505);
  TLatex t;
  t.SetNDC();
  t.SetTextSize(0.058);
  t.DrawLatex(0.17, 0.93, title);
}

TLegend* legend(double x0, double y0, double x1, double y1, double size = 0.045) {
  auto* l = new TLegend(x0, y0, x1, y1);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextSize(size);
  return l;
}

void hline(double x0, double x1, double y) {
  auto* l = new TLine(x0, y, x1, y);
  l->SetLineColor(kGray + 1);
  l->SetLineStyle(3);
  l->Draw();
}

double xW(double W2, double Q2) { return Q2 / (W2 - Mn * Mn + Q2); }

double blend_weight(double W2, double Q2, double q2lo, double q2hi, double w2lo, double w2hi) {
  if (Q2 >= q2hi || W2 >= w2hi) return 1.0;
  double a = Q2 > q2lo ? (Q2 - q2lo) / (q2hi - q2lo) : 0.0;
  if (W2 > w2lo) a = a + (1 - a) * (W2 - w2lo) / (w2hi - w2lo);
  return std::pow(std::sin(a * TMath::Pi() / 2), 2);
}

// ------------------------------------------------------------------------ figures
void fig_plane() {
  auto* c = new TCanvas("plane", "plane", 1400, 620);
  auto p = row(c, 2);
  frame(p[0], 0.8, 80, 0.01, 30, "W^{2} (GeV^{2})", "Q^{2} (GeV^{2})", "(a) model regions and test kinematics", true, true);
  auto box = [](double x0, double y0, double x1, double y1, int col, double alpha) {
    auto* b = new TBox(x0, y0, x1, y1);
    b->SetFillColorAlpha(col, alpha);
    b->SetLineWidth(0);
    b->Draw();
  };
  box(1.159, 0.01, 6, 8, C1, 0.15);
  box(6, 0.01, 10, 12, C0, 0.12);
  box(1.159, 8, 6, 12, C0, 0.12);
  auto* l2021 = new TGraph();
  for (auto [x, y] : std::vector<std::pair<double, double>>{{1.159, 12}, {10, 12}, {10, 0.01}}) l2021->AddPoint(x, y);
  l2021->SetLineColor(C0);
  l2021->SetLineWidth(2);
  l2021->Draw("L");
  auto* l2012 = new TGraph();
  for (auto [x, y] : std::vector<std::pair<double, double>>{{1.159, 10}, {9, 10}, {9, 0.01}}) l2012->AddPoint(x, y);
  l2012->SetLineColor(C5);
  l2012->SetLineStyle(2);
  l2012->SetLineWidth(2);
  l2012->Draw("L");
  for (double v : {Mn * Mn, 1.159, 4.0}) {
    auto* l = new TLine(v, 0.01, v, 30);
    l->SetLineStyle(3);
    l->SetLineColor(C5);
    l->Draw();
  }
  TLatex t;
  t.SetTextSize(0.04);
  t.SetTextColor(C1);
  t.DrawLatex(1.5, 1.0, "resonance fit");
  t.SetTextColor(C0);
  t.SetTextAngle(90);
  t.DrawLatex(8.3, 0.02, "blend");
  t.SetTextAngle(0);
  t.SetTextColor(kBlack);
  t.DrawLatex(18, 1.0, "DIS model");
  t.SetTextColor(C5);
  t.DrawLatex(1.3, 15, "dashed: 2012 limits");
  struct Pt { double E, Ep, th; };
  const std::vector<std::pair<const char*, std::vector<Pt>>> pts = {
      {"E142", {{22.66, 12, 4.5}, {22.66, 8, 7}, {22.66, 16, 4.5}}},
      {"E143", {{29.1, 20, 4.5}, {29.1, 12, 7}, {29.1, 15, 4.5}}},
      {"E154", {{5.7, 2, 15.5}, {5.7, 1.5, 18}, {5.7, 1, 35}, {5.7, 0.8, 45}}},
      {"E155", {{48.3, 20, 5.5}, {48.3, 15, 2.75}, {48.3, 10, 10.5}}},
      {"EG1b", {{5.735, 3, 20}, {5.735, 2, 30}, {5.735, 4, 12}}}};
  const int col[5] = {C0, C1, C2, C3, C4}, mk[5] = {20, 21, 33, 22, 23};
  auto* lg = legend(0.80, 0.14, 0.97, 0.46, 0.038);
  lg->SetHeader("test cases");
  for (size_t i = 0; i < pts.size(); ++i) {
    auto* g = new TGraph();
    for (const auto& q : pts[i].second) {
      const double s2 = std::pow(std::sin(q.th * TMath::DegToRad() / 2), 2), Q2 = 4 * q.E * q.Ep * s2;
      g->AddPoint(Mn * Mn + 2 * Mn * (q.E - q.Ep) - Q2, Q2);
    }
    g->SetMarkerColor(col[i]);
    g->SetMarkerStyle(mk[i]);
    g->SetMarkerSize(1.3);
    g->Draw("P");
    lg->AddEntry(g, pts[i].first, "p");
  }
  lg->Draw();

  frame(p[1], 0.01, 1.05, 0.01, 20, "x", "Q^{2} (GeV^{2})", "(b) kinematics sampled by the tails", true, true);
  auto* lg2 = legend(0.19, 0.66, 0.75, 0.89, 0.04);
  struct Meas { double E, Ep, th; const char* lab; };
  const Meas ms[2] = {{29.1, 12.0, 7.0, "E143: 29.1 GeV, E'=12 GeV, 7#circ"}, {2.3, 1.2, 20.0, "EG1b: 2.3 GeV, E'=1.2 GeV, 20#circ"}};
  for (int i = 0; i < 2; ++i) {
    const auto& m = ms[i];
    const double s2 = std::pow(std::sin(m.th * TMath::DegToRad() / 2), 2);
    auto* gs = new TGraph();
    auto* gp = new TGraph();
    for (int k = 0; k <= 2000; ++k) {
      const double Es = m.E - (m.E - m.Ep) * k / 2000.0;  // s-peak: lower beam energy
      double q = 4 * Es * m.Ep * s2, w = Mn * Mn + 2 * Mn * (Es - m.Ep) - q;
      if (w >= Mn * Mn) gs->AddPoint(xW(w, q), q);
      const double Ep = m.Ep + (m.E - m.Ep) * k / 2000.0;  // p-peak: higher scattered energy
      q = 4 * m.E * Ep * s2;
      w = Mn * Mn + 2 * Mn * (m.E - Ep) - q;
      if (w >= Mn * Mn) gp->AddPoint(xW(w, q), q);
    }
    for (auto* g : {gs, gp}) {
      g->SetLineColor(i ? C1 : C0);
      g->SetLineWidth(2);
    }
    gp->SetLineStyle(2);
    gs->Draw("L");
    gp->Draw("L");
    const double Q2 = 4 * m.E * m.Ep * s2;
    auto* dot = new TGraph();
    dot->AddPoint(xW(Mn * Mn + 2 * Mn * (m.E - m.Ep) - Q2, Q2), Q2);
    dot->SetMarkerStyle(20);
    dot->SetMarkerColor(i ? C1 : C0);
    dot->Draw("P");
    lg2->AddEntry(gs, Form("%s, s-peak", m.lab), "l");
    lg2->AddEntry(gp, "    p-peak", "l");
  }
  for (double W : {1.2, 2.0}) {
    auto* g = new TGraph();
    for (double lx = -2; lx < -0.0005; lx += 0.01) {
      const double x = std::pow(10, lx);
      g->AddPoint(x, (W * W - Mn * Mn) * x / (1 - x));
    }
    g->SetLineColor(C5);
    g->SetLineStyle(W < 1.5 ? 3 : 4);
    g->Draw("L");
  }
  TLatex t2;
  t2.SetTextSize(0.04);
  t2.SetTextColor(C5);
  t2.DrawLatex(0.5, 0.05, "W = 1.2");
  t2.DrawLatex(0.13, 0.025, "W = 2");
  lg2->Draw();
  c->Print("fig_plane.pdf");
}

void fig_blend() {
  double stops[3] = {0.0, 0.5, 1.0}, r[3] = {0.98, 0.55, 0.12}, gr[3] = {0.95, 0.75, 0.37}, b[3] = {0.88, 0.80, 0.45};
  TColor::CreateGradientColorTable(3, stops, r, gr, b, 10);  // cream (resonance fit) to teal (DIS model)
  auto* c = new TCanvas("blend", "blend", 1400, 600);
  auto p = row(c, 2, 0.14);
  const char* titles[2] = {"2012 set", "2021 set (SFchoice 10-22)"};
  const double lim[2][4] = {{4, 10, 6, 9}, {8, 12, 6, 10}};
  for (int k = 0; k < 2; ++k) {
    auto* h = new TH2D(Form("hb%d", k), "", 260, 1, 14, 320, 0, 16);
    for (int i = 1; i <= 260; ++i)
      for (int j = 1; j <= 320; ++j)
        h->SetBinContent(i, j, blend_weight(h->GetXaxis()->GetBinCenter(i), h->GetYaxis()->GetBinCenter(j),
                                            lim[k][0], lim[k][1], lim[k][2], lim[k][3]));
    frame(p[k], 1, 14, 0, 16, "W^{2} (GeV^{2})", "Q^{2} (GeV^{2})", titles[k]);
    h->SetContour(10);
    h->SetMinimum(-1e-6);  // so that the bins of weight 0 are drawn too
    h->SetMaximum(1);
    h->Draw(k ? "COLZ SAME" : "COL SAME");
    auto* hc = static_cast<TH2D*>(h->Clone(Form("hc%d", k)));
    double lv[1] = {0.5};
    hc->SetContour(1, lv);
    hc->SetLineColor(kBlack);
    hc->Draw("CONT3 SAME");
    if (k) {
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.045);
      t.SetTextAngle(90);
      t.DrawLatex(0.985, 0.3, "weight of the DIS model");
    }
    p[k]->RedrawAxis();
  }
  c->Print("fig_blend.pdf");
}

void fig_F2p() {
  const auto t = read_table("F2p.dat");
  auto* c = new TCanvas("F2p", "F2p", 1500, 560);
  auto p = row(c, 3);
  const double Q2s[3] = {0.5, 2.0, 6.0}, ymax[3] = {0.4, 0.4, 0.25};
  for (int k = 0; k < 3; ++k) {
    frame(p[k], 1.0, 3.3, 0, ymax[k], "W (GeV)", "F_{2}^{p}", Form("Q^{2} = %g GeV^{2}", Q2s[k]));
    auto* l = legend(0.45, 0.18, 0.97, 0.5);
    const int cols[4] = {C0, C5, C1, C2};
    const char* labs[4] = {"CB09 (default)", "CB07", "CK14", "Christy21"};
    for (int m = 0; m < 4; ++m) {
      auto* g = graph(t, 1, 2 + m, cols[m], m == 1 ? 2 : 1, 0, Q2s[k], 1.0, m == 0 ? 3 : 2);
      g->Draw("L");
      if (k == 0) l->AddEntry(g, labs[m], "l");
    }
    auto* ga = graph(t, 1, 6, kBlack, 3, 0, Q2s[k]);
    ga->Draw("L");
    if (k == 0) {
      l->AddEntry(ga, "ALLM07 alone", "l");
      l->Draw();
    }
  }
  c->Print("fig_F2p.pdf");
}

void fig_targets() {
  const auto t = read_table("targets.dat");
  auto* c = new TCanvas("targets", "targets", 1400, 600);
  auto p = row(c, 2);
  frame(p[0], 1.0, 3.0, 0, 0.4, "W (GeV)", "F_{2} per nucleon", "(a) Q^{2} = 1.5 GeV^{2}, 2021 set, CB09");
  auto* l = legend(0.55, 0.18, 0.97, 0.45);
  const char* labs[4] = {"p", "n", "^{3}He / 3", "d (smeared p+n) / 2"};
  const int cols[4] = {C0, C1, C2, C3};
  for (int m = 0; m < 4; ++m) {
    auto* g = graph(t, 0, 1 + m, cols[m]);
    g->Draw("L");
    l->AddEntry(g, labs[m], "l");
  }
  l->Draw();
  frame(p[1], 0, 0.92, 0, 1.05, "x", "#sigma_{n}/#sigma_{p}", "(b) #sigma_{n}/#sigma_{p} of the DIS model");
  auto* l2 = legend(0.65, 0.7, 0.97, 0.88);
  const double Q2s[3] = {1.0, 5.0, 20.0};
  for (int k = 0; k < 3; ++k) {
    auto* g = new TGraph();
    for (double x = 0.02; x <= 0.9; x += 0.0075) {  // the parametrization of F1F2new (checked by model_tables)
      const double a = 0.979 - 1.692 * x + 2.797 * x * x - 4.313 * std::pow(x, 3) + 3.075 * std::pow(x, 4);
      const double b = -0.171 * x * x + 0.244 * std::pow(x, 3);
      g->AddPoint(x, std::min(1.0, std::max(0.0, a * (1 + x * x / Q2s[k]) * std::pow(Q2s[k] / 20, b))));
    }
    g->SetLineColor(cols[k]);
    g->SetLineWidth(2);
    g->Draw("L");
    l2->AddEntry(g, Form("Q^{2} = %g", Q2s[k]), "l");
  }
  l2->Draw();
  c->Print("fig_targets.pdf");
}

void fig_R() {
  const auto td = read_table("R_dis.dat"), tr = read_table("R_res.dat");
  auto* c = new TCanvas("R", "R", 1400, 600);
  auto p = row(c, 2);
  frame(p[0], 0.003, 1.0, 0, 0.8, "x", "R = #sigma_{L}/#sigma_{T}", "(a) R1998 (DIS) with its #deltaR", true);
  auto* l = legend(0.7, 0.68, 0.97, 0.88);
  const double Q2s[3] = {0.5, 2.0, 10.0};
  const int cols[3] = {C0, C1, C2};
  for (int k = 0; k < 3; ++k) {
    band(td, 1, 2, 3, cols[k], 0, Q2s[k])->Draw("F");
    auto* g = graph(td, 1, 2, cols[k], 1, 0, Q2s[k]);
    g->Draw("L");
    l->AddEntry(g, Form("Q^{2} = %g", Q2s[k]), "l");
  }
  l->Draw();
  frame(p[1], 1.1, 2.6, 0, 0.55, "W (GeV)", "R (proton)", "(b) resonance region");
  auto* l2 = legend(0.45, 0.62, 0.97, 0.88, 0.04);
  for (int k = 0; k < 2; ++k) {
    const double Q2 = k ? 5.0 : 0.5;
    auto* a = graph(tr, 1, 2, cols[k], 1, 0, Q2);
    auto* b = graph(tr, 1, 3, cols[k], 2, 0, Q2);
    a->Draw("L");
    b->Draw("L");
    l2->AddEntry(a, Form("Q^{2} = %g, CB09 + R table", Q2), "l");
    l2->AddEntry(b, Form("Q^{2} = %g, CB09 own R", Q2), "l");
  }
  l2->Draw();
  c->Print("fig_R.pdf");
}

void fig_A1() {
  const auto tw = read_table("A1_W.dat"), tx = read_table("A1_x.dat");
  auto* c = new TCanvas("A1", "A1", 1500, 560);
  auto p = row(c, 3);
  frame(p[0], 1.05, 2.85, -0.5, 1.0, "W (GeV)", "A_{1}^{p}", "(a) proton: tables #rightarrow DIS fit");
  auto* bx = new TBox(2.005, -0.5, 2.035, 1.0);
  bx->SetFillColorAlpha(C5, 0.3);
  bx->Draw();
  auto* l = legend(0.6, 0.2, 0.97, 0.42);
  const double Q2w[3] = {0.3, 1.0, 3.0};
  const int cols[3] = {C0, C1, C2};
  for (int k = 0; k < 3; ++k) {
    auto* g = graph(tw, 1, 2, cols[k], 1, 0, Q2w[k]);
    g->Draw("L");
    l->AddEntry(g, Form("Q^{2} = %g", Q2w[k]), "l");
  }
  l->Draw();
  frame(p[1], 0, 0.92, -0.1, 1.1, "x", "A_{1}^{p} (DIS fits)", "(b) proton DIS fits");
  band(tx, 1, 2, 3, C1, 0, 5.0)->Draw("F");
  auto* l2 = legend(0.19, 0.62, 0.7, 0.88, 0.042);
  for (int k = 0; k < 2; ++k) {
    const double Q2 = k ? 5.0 : 1.0;
    auto* a = graph(tx, 1, 2, cols[k], 1, 0, Q2);
    auto* b = graph(tx, 1, 4, cols[k], 2, 0, Q2);
    a->Draw("L");
    b->Draw("L");
    l2->AddEntry(a, Form("Q^{2} = %g sek_me", Q2), "l");
    l2->AddEntry(b, Form("Q^{2} = %g sek_2021", Q2), "l");
  }
  l2->Draw();
  frame(p[2], 0, 0.92, -0.6, 1.0, "x", "A_{1}^{n} (sek_me)", "(c) neutron DIS fit");
  hline(0, 0.92, 0);
  auto* l3 = legend(0.19, 0.72, 0.6, 0.88);
  for (int k = 0; k < 2; ++k) {
    const double Q2 = k ? 5.0 : 1.0;
    band(tx, 1, 6, 7, cols[k], 0, Q2)->Draw("F");
    auto* g = graph(tx, 1, 6, cols[k], 1, 0, Q2);
    g->Draw("L");
    l3->AddEntry(g, Form("Q^{2} = %g", Q2), "l");
  }
  l3->Draw();
  c->Print("fig_A1.pdf");
}

void fig_g1g2() {
  const auto t = read_table("g1g2.dat");
  auto* c = new TCanvas("g1g2", "g1g2", 1400, 600);
  auto p = row(c, 2);
  // x g1 and x g2: scale by x via a copy of the table
  Table tx = t;
  for (auto& r : tx) {
    r[2] *= r[1];
    r[3] *= r[1];
  }
  frame(p[0], 0, 0.78, 0.0, 0.075, "x", "x g_{1}^{p}", "(a) Q^{2} = 3 GeV^{2}");
  frame(p[1], 0, 0.78, -0.03, 0.06, "x", "x g_{2}^{p}", "(b) the g_{2} options");
  hline(0, 0.78, 0);
  auto* l = legend(0.55, 0.62, 0.97, 0.88);
  const int codes[4] = {1, 2, 7, 4}, styles[4] = {1, 2, 3, 4};
  const char* labs[4] = {"WW (default)", "WW + twist-3", "Soffer limit", "g_{2} = 0"};
  for (int m = 0; m < 4; ++m) {
    p[0]->cd();
    graph(tx, 1, 2, C0, styles[m], 0, codes[m])->Draw("L");
    p[1]->cd();
    auto* g = graph(tx, 1, 3, C1, styles[m], 0, codes[m]);
    g->Draw("L");
    l->AddEntry(g, labs[m], "l");
  }
  l->Draw();
  c->Print("fig_g1g2.pdf");
}

void fig_ff() {
  const auto tn = read_table("ff_nucleon.dat"), tu = read_table("ff_nuclear.dat"), tp = read_table("pauli.dat");
  auto* c = new TCanvas("ff", "ff", 1500, 560);
  auto p = row(c, 3);
  frame(p[0], 0.01, 10, 0, 1.6, "Q^{2} (GeV^{2})", "ratio to dipole", "(a) nucleon (model 21 solid)", true);
  auto* l = legend(0.2, 0.16, 0.62, 0.50, 0.042);
  const int cols[3] = {C0, C1, C2};
  const char* labs[3] = {"G_{E}^{p}", "G_{M}^{p}/#mu_{p}", "G_{M}^{n}/#mu_{n}"};
  for (int m = 0; m < 3; ++m) {
    auto* a = graph(tn, 0, 1 + m, cols[m], 1);
    auto* b = graph(tn, 0, 4 + m, cols[m], 2);
    a->Draw("L");
    b->Draw("L");
    l->AddEntry(a, labs[m], "l");
  }
  l->Draw();
  frame(p[1], 0.01, 2, 1e-6, 2, "Q^{2} (GeV^{2})", "|G|", "(b) nuclear (as used in the code)", true, true);
  auto* l2 = legend(0.2, 0.16, 0.62, 0.50, 0.042);
  const char* nl[4] = {"d: |G_{E}|", "d: |G_{M}|", "^{3}He: |G_{E}|", "^{3}He: |G_{M}|"};
  for (int m = 0; m < 4; ++m) {
    auto* g = graph(tu, 0, 1 + m, m < 2 ? C3 : C4, m % 2 ? 2 : 1);
    g->Draw("L");
    l2->AddEntry(g, nl[m], "l");
  }
  l2->Draw();
  frame(p[2], 0.001, 1, 0, 1.05, "Q^{2} (GeV^{2})", "suppression of W_{2}", "(c) Pauli, ^{3}He, k_{F} = 0.17 GeV", true);
  auto* l3 = legend(0.5, 0.2, 0.97, 0.42);
  const char* pl[3] = {"Stein", "Tsai", "De Forest-Walecka"};
  for (int m = 0; m < 3; ++m) {
    auto* g = graph(tp, 0, 1 + m, cols[m], m == 2 ? 2 : 1);
    g->Draw("L");
    l3->AddEntry(g, pl[m], "l");
  }
  l3->Draw();
  c->Print("fig_ff.pdf");
}

void fig_eloss() {
  const auto t = read_table("eloss.dat");
  auto* c = new TCanvas("eloss", "eloss", 1400, 600);
  auto p = row(c, 2);
  frame(p[0], 1e-4, 1, 0.005, 0.1, "fraction of energy lost y", "y dP/dy", "(a) external bremsstrahlung, Z = 7", true, true);
  auto* l = legend(0.2, 0.7, 0.75, 0.88, 0.042);
  const char* labs[3] = {"t = 0.009 (EG1b before)", "t = 0.026 (E143 before)", "t = 0.047 (E143 after, 4.5#circ)"};
  const int cols[4] = {C0, C1, C2, C3};
  for (int m = 0; m < 3; ++m) {
    auto* g = graph(t, 0, 1 + m, cols[m]);
    g->Draw("L");
    l->AddEntry(g, labs[m], "l");
  }
  l->Draw();
  frame(p[1], 0.1, 20, 0.0, 0.08, "Q^{2} (GeV^{2})", "radiation lengths", "(b) internal vs external", true);
  auto* g = new TGraph();
  const double me = 0.000511;
  for (double lq = -1; lq <= 1.301; lq += 0.01) {
    const double Q2 = std::pow(10, lq);
    g->AddPoint(Q2, (std::log(Q2 / (me * me)) - 1) / TMath::Pi() / 137.036 / (4.0 / 3.0));
  }
  g->SetLineColor(C0);
  g->SetLineWidth(2);
  g->Draw("L");
  auto* l2 = legend(0.2, 0.66, 0.7, 0.90, 0.042);
  l2->AddEntry(g, "internal: t_{eq} = t_{r}/b", "l");
  const double tv[3] = {0.0089, 0.0264, 0.0473};
  const char* tl[3] = {"EG1b t_{b}", "E143 t_{b}", "E143 t_{a} (4.5#circ)"};
  for (int m = 0; m < 3; ++m) {
    auto* h = new TGraph();
    h->AddPoint(0.1, tv[m]);
    h->AddPoint(20, tv[m]);
    h->SetLineColor(cols[m + 1]);
    h->SetLineStyle(2);
    h->SetLineWidth(2);
    h->Draw("L");
    l2->AddEntry(h, tl[m], "l");
  }
  l2->Draw();
  c->Print("fig_eloss.pdf");
}

}  // namespace

void make_model_figures() {
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetNumberContours(10);
  C0 = TColor::GetColor("#1F5E73");
  C1 = TColor::GetColor("#B5651D");
  C2 = TColor::GetColor("#5E8C31");
  C3 = TColor::GetColor("#7A4F9A");
  C4 = TColor::GetColor("#B23A48");
  C5 = TColor::GetColor("#5E6B70");
  fig_plane();
  fig_blend();
  fig_F2p();
  fig_targets();
  fig_R();
  fig_A1();
  fig_g1g2();
  fig_ff();
  fig_eloss();
}
