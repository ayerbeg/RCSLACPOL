/*
 * oracle.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// extern "C" declarations of Fortran oracle routines (gfortran: lower case + '_',
// all arguments by reference, LOGICAL = int32, CHARACTER*n adds hidden length args
// (size_t) at the end of the argument list).
#pragma once
#include <cstddef>

extern "C" {
// r1998.f, rdcorr.f
void r1998_(double* x, double* q2, double* r, double* dr, int* goodfit);
double dr1998_(double* x, double* q2);
void rdcorr_(double* w2, double* q2, double* drd);
// f2allm.f
void sigmatot_param_(double* xbj, double* qsqr, double* wsqr, int* flag, double* sigtot,
                     double* esigtot, double* f2, double* ef2);
}

extern "C" {
// F1F209.f and f1f209_dr.f
void f1f2in09_(double* Z, double* A, double* qsq, double* wsq, double* F1, double* F2, double* rc);
void f1f2qe09_(double* Z, double* A, double* qsq, double* wsq, double* F1, double* F2);
void f1f2in09dr_(double* Z, double* A, double* qsq, double* wsq, double* F1, double* F2, double* rc);
void f1f2qe09dr_(double* Z, double* A, double* qsq, double* wsq, double* F1, double* F2);
void christy507_(double* w2, double* q2, double* F1, double* R, double* sigt, double* sigl);
float fitemc_(float* x, float* a, int* goodfit);
}

// COMMON blocks (instruct.inc, radcon.inc)
extern "C" {
struct InstructL {
  int intpeaking, fl_pol, fl_unpol, nmc, nores, bodek1, error, targneg, targpos, deltest, ztest, tail_on,
      extpeaking, depol, multisoft;
};
struct InstructI {
  int iunpol, ipol, iffmod, ipauli, ipolres, ia1, iexternal, asymchoice, sfchoice;
};
struct InstructC { char exper[4]; };
struct RadConstC {
  double M, ML, AOP, EU2, ED2, M2, ML2, MMU2, MTAU2, MPITHR, PI2, EPS, H1, HMIN, PFERMI;
};
extern InstructL instructl_;
extern InstructI instructi_;
extern InstructC instructc_;
extern RadConstC radconst_;

// newSFs.f
void a1new_(double* x, double* q2, char* targ, double* signp, double* a1, std::size_t);
void elasnew_(int* iffmod, int* ipauli, double* q2, double* e0, char* targ, int* itail, double* m, double* w1,
              double* w2, double* g1, double* g2, std::size_t);
void ffdnew_(double* q2, double* ge, double* gm);
void ffhe3new_(double* q2, double* ge, double* gm);
void f1f2new_(double* x, double* q2, char* targ, double* f1, double* f2, double* signp, int* suppress, std::size_t);
void g1g2dis_(double* x, double* q2, double* th, char* targ, double* g1, double* g2, double* a1, double* a2,
              double* g1f1, double* ix, std::size_t);
void g1g2new_(double* x, double* q2, double* th, char* targ, double* g1, double* g2, double* a1, double* a2,
              std::size_t);
void g2tw3new_(double* x, double* q2, char* targ, int* ip, double* mod, std::size_t);
void inelnew_(double* e, double* ep, double* th, char* targ, double* w1, double* w2, double* g1, double* g2,
              std::size_t);
void newform_(int* ig, double* qqg, double* gep, double* gen, double* gmp, double* gmn);
void pauli_suppnew_(int* ipauli, int* ia, double* qsq, double* e0, double* ps1, double* ps2);
void q_e_vanordennew_(double* q2, double* e, double* supp);
void q_e_vanorden_initnew_(double* z, double* a, double* kf, int* iopt);
// DSFs.f, Yoni.f, sek_me.f
void dsfs_(double* x, double* q2, int* yi, double* f1, double* f2, double* r, double* g1, double* g2, double* a1,
           double* a2, int* suppress);
void yoni_(double* x, double* q2, char* t, int* yi, double* f1, double* f2, double* r, double* g1, double* g2,
           double* a1, double* a2, int* suppress, std::size_t);
void sek_me_(double* wsq, double* q2, char* targ, double* signp, double* a1, double* dela1, std::size_t);
}

// ---- RC core (sigmarNEW.f, eloss_prob.f, externnew.f, extern.f, util_opt3.f) ----
extern "C" {
struct RadVarFix2C { char poltype[4], lepton[4], targ[3]; };
struct RadVarFix3C {
  double E, EP, THETAD, THETAR, K1[4], K2[4], P1[4], XI[4], ETA[4], Q[4], QDOTXI, QDOTETA, XIDOTETA, P1DOTETA,
      P1DOTXI, P1DOTQ, K1DOTETA, K2DOTETA, K2DOTXI, Q2, XS, YS, PL, PN, S, X, Y, W2, SX, LAMBDAS, RTLAMBDAS,
      LAMBDAX, RTLAMBDAX, NN, LAMBDAM, RTLAMBDAM, YM, LM, LMTAU, TR, LITLM, J0, SP, XP, NUMAX, LAMBDASP,
      LAMBDAXP, RTLAMBDASP, RTLAMBDAXP, LSP, LXP, AZ, SSP, DELTA, C1, C2, C1HAT, C2HAT, SIG0KIN, SIG0KINA,
      SIG0KINP, XCUT, TS_ALPHA, TS_BETA, SCAT_PHIR;
};
struct InfoC { int external; int next; };
struct PrinPlotC {
  double SIGA[500], SIGELTAILA[500], SIGQTAILA[500], SIGINTAILA[500], SIGRADA[500], SIGRADANOTAIL[500],
      DELTA_I[500], DELTA_E[500], SIGP[500], SIGELTAILP[500], SIGQTAILP[500], SIGINTAILP[500], SIGRADP[500],
      DELTP_I[500], DELTP_E[500], X[500], Y[500], DVR[500], A0[500], ARAD_I[500], ARAD_E[500], RAT1_I[500],
      RAT1_E[500], RAT2[500], RAT3[500], ADIFF_I[500], ADIFF_E[500], FRC_I[500], ARC_I[500], FRC_E[500],
      ARC_E[500];
};
struct KinListC { double E0, EPFINAL, THETA, E, Z, XCUT; };
struct KinList2C { double DELTA, W2, TB, TA; };
struct BElossC { double FZ, BZ; };
extern RadVarFix2C radvarfix2_;
extern RadVarFix3C radvarfix3_;
extern InfoC info_;
extern PrinPlotC prinplot_;
extern KinListC kinlist_;
extern KinList2C kinlist2_;
extern double kinlist3_;
extern BElossC b_eloss_;

typedef void (*FFun)(double* x, double* dum, double* res);
void quadmo1_(double* answer, FFun f, double* lower, double* upper, double* eps, int* nlvl);
void odeint_ex1_(double* ystart, int* nvar, double* x1, double* x2, double* eps, double* h1, double* hmin,
                 int* nok, int* nbad, FFun derivs, void (*rkqc)());
void rkqc_ex1_();
double eloss_prob_(double* e0, double* e, double* t, double* z, int* fl_ion);
double brems_(double* y, double* z, double* fz, double* b);
double gamma_(double* x);
double depolarization_(double* e0, double* e, double* z);
double spence_(double* x);
double sigmar_(double* e, double* ep, double* th);
void extern1new_(double* ta, double* answer);
void extern2new_(double* tb, double* ta, double* answer);
void extern1_(double* ta, double* answer);
void extern2_(double* tb, double* ta, double* answer);
}
