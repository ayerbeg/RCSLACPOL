/*
 * fortran_format.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file fortran_format.hpp
 * @brief Emulation of the Fortran edit descriptors used by the RCSLACPOL main program,
 *        with gfortran's conventions, so that test.out / test.top are reproduced
 *        character for character.
 *
 * Output (WRITE):
 *  - Fw.d : fixed point; rounding from the exact binary value (glibc printf, as
 *           libgfortran); the optional leading zero of |x| < 1 is dropped if it does not
 *           fit; negative values that round to zero keep the sign (gfortran default
 *           -fsign-zero); NaN -> "NaN", +-Inf -> "Infinity"/"Inf" (right-justified);
 *           field overflow -> w asterisks.
 *  - Ew.d : 0.dddddE+ee (exponent form +eee without the E for |e| > 99).
 *  - Aw   : right-justified (output) when w exceeds the string length, else leftmost w.
 * Input (READ, BLANK='NULL', PAD='YES' defaults):
 *  - Fw.d/Dw.d/Ew.d : blanks ignored, implied decimal point if the field has none,
 *                     exponent letters E/D/Q or a bare sign; empty field -> 0.
 *  - Iw              : blanks ignored, empty field -> 0.
 *  - list-directed LOGICAL: first token, optional leading '.', T/F decides.
 */
#pragma once
#include <string>

namespace rcslacpol::io {

std::string fmt_F(double x, int w, int d);  ///< Fw.d
std::string fmt_E(double x, int w, int d);  ///< Ew.d
std::string fmt_I(long v, int w);           ///< Iw
std::string fmt_A(const std::string& s, int w);  ///< Aw (output)

/// Field of width w starting at 1-based column `col` of `record` (blank padded).
std::string field(const std::string& record, int col, int w);
double read_D(const std::string& fld, int d);  ///< Dw.d / Fw.d / Ew.d input of one field
long read_I(const std::string& fld);           ///< Iw input of one field
bool read_list_logical(const std::string& record, bool& ok);  ///< READ(u,*) L

}  // namespace rcslacpol::io
