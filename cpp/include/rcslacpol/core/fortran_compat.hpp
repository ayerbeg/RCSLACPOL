/*
 * fortran_compat.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file fortran_compat.hpp
 * @brief Helpers that reproduce gfortran arithmetic semantics in C++.
 *
 * Precision: the faithful port of the translation (see the Translation guide) wrote
 * the Fortran's single-precision (REAL*4) literals with an `f` suffix and its REAL*4
 * variables as float, so that results were bit-identical to gfortran.  Since phase 2 all
 * constants and arithmetic are double precision (the Translation guide).
 * The helpers below still reproduce gfortran's operation order:
 *  - `x**n` with a constant integer n is expanded by gfortran through __builtin_powi,
 *    i.e. a fixed chain of multiplications.  `ipow<n>(x)` reproduces the same chain so
 *    the rounding is identical.  `x**y` with real y maps to std::pow (same libm).
 */
#pragma once
#include <cmath>
#include <cstdlib>

namespace rcslacpol::fc {

/// x**N for compile-time N >= 0, same multiplication chain as GCC's powi expansion
/// (gcc/tree-ssa-math-opts.cc, powi_table).  Used for N <= 16 and N = 20 (DR1990); the
/// chain for 20 = (x^10)^2 was checked bit by bit against gfortran's x**20 (2e5 values).
template <int N, typename T>
constexpr T ipow(T x) {
  static_assert(N >= 0 && (N <= 16 || N == 20), "extend ipow table if needed (and verify it)");
  if constexpr (N == 0) return T(1);
  else if constexpr (N == 1) return x;
  else {
    // powi_table[n] for n = 0..16 and 20 (GCC): split n = k + (n-k); 17-19 not used (0)
    constexpr int table[21] = {0, 1, 1, 2, 2, 3, 3, 4, 4, 6, 5, 6, 6, 10, 7, 9, 8, 0, 0, 0, 10};
    constexpr int k = table[N];
    if constexpr (k == N - k) {
      T h = ipow<k>(x);
      return h * h;
    } else {
      return ipow<k>(x) * ipow<N - k>(x);
    }
  }
}

/// Runtime integer power x**n for a NON-constant integer exponent n, as emitted by
/// gfortran: a call to libgcc's __powisf2 (float) / __powidf2 (double), reproduced here
/// exactly (libgcc2.c).  Note the multiplication order differs from ipow<N> for some n
/// (e.g. n=5: x*x^4 here, x^2*x^3 in ipow), so the two are NOT interchangeable.
/// Verified by disassembly of FITEMC in the oracle (8 calls to __powisf2).
template <typename T>
inline T powi_rt(T x, int m) {
  unsigned n = m < 0 ? -static_cast<unsigned>(m) : static_cast<unsigned>(m);
  T y = (n % 2) ? x : T(1);
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? T(1) / y : y;
}

/// pow() of two lanes as computed by glibc libmvec _ZGVbN2vv_pow (SSE2, 2 lanes).
/// gfortran (>= 12 at -O2) auto-vectorises some loops containing x**y and calls the
/// libmvec SIMD variant, whose rounding may differ from scalar pow by an ulp.  The only
/// such loop in the linked RCSLACPOL code is the height(i) loop of RESMODD (found by
/// scanning the oracle objects for _ZGV* calls).  With RCSLACPOL_LIBMVEC=0 the scalar
/// std::pow is used (differences at the 1e-16 level, documented).
#ifndef RCSLACPOL_LIBMVEC
#define RCSLACPOL_LIBMVEC 0
#endif
#if RCSLACPOL_LIBMVEC
}  // namespace rcslacpol::fc
#include <emmintrin.h>
extern "C" __m128d _ZGVbN2vv_pow(__m128d x, __m128d y);
namespace rcslacpol::fc {
inline void pow_simd2(double b0, double e0, double b1, double e1, double& r0, double& r1) {
  const __m128d r = _ZGVbN2vv_pow(_mm_set_pd(b1, b0), _mm_set_pd(e1, e0));
  r0 = _mm_cvtsd_f64(r);
  r1 = _mm_cvtsd_f64(_mm_unpackhi_pd(r, r));
}
#else
inline void pow_simd2(double b0, double e0, double b1, double e1, double& r0, double& r1) {
  r0 = std::pow(b0, e0);
  r1 = std::pow(b1, e1);
}
#endif

/// COS(ATAN(x)) as compiled by gfortran -O2: GCC's match.pd folds cos(atan(x)) into
///   |x| < 0x1.fffffffffffffp+511 ? 1/sqrt(x*x+1) : 0
/// (gfortran runs with -fno-math-errno, which enables the fold; g++ by default does not
/// fold, and atan+cos differ from the folded form by ~1 ulp).  Verified on the oracle
/// object rle155.o (no atan call, sqrtsd + comisd against 0x5FEFFFFFFFFFFFFF).
/// Used once: RLE155 hanger (rle155.f:506).
inline double cos_atan_gfortran(double x) {
  constexpr double cutoff = 0x1.fffffffffffffp+511;
  return std::fabs(x) < cutoff ? 1.0 / std::sqrt(x * x + 1.0) : 0.0;
}

/// Fortran SIGN(a,b): |a| with the sign of b.
inline double sign(double a, double b) { return b >= 0.0 ? std::fabs(a) : -std::fabs(a); }

}  // namespace rcslacpol::fc
