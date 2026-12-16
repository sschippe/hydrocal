// SPDX-License-Identifier: MIT
/**
 * @file RRDRconvolve.h
 *
 * @brief Convolutions of RR and DR cross sections
 */
#pragma once

#include "hydroconst.h"
#include <string>
#include <vector>

void RRDRconvolve_PlasmaRateCoeff(void);

void RRDRconvolve_MBrateCoeff(int);

/////////////////////////////////////////////////////////////////////
/**
 * @brief reads x-y data from a file, with an optional third error column
 *
 * A single pass over the file: a line whose first non-whitespace character
 * is '#' is a comment and is skipped (echoed to the console if
 * echo_comments is set); blank lines are skipped silently. Data lines are
 * parsed into x and y, and, if err is not nullptr, into *err as well
 * (*has_errors is set to true as soon as any data line has a third value).
 * If echo_data is set, each data line is echoed to the console.
 *
 * A data line with fewer values than expected leaves the missing ones at
 * 0 (the values are initialized to 0 before the read, and a failed
 * extraction does not change them).
 *
 * @return false, with x and y left empty, if the file cannot be opened
 */
bool read_xy_file(const std::string &filename, std::vector<double> &x, std::vector<double> &y, std::vector<double> *err,
                  bool *has_errors, bool echo_data, bool echo_comments);

/////////////////////////////////////////////////////////////////////
/**
 * @brief mass, prefactor, velocity and kernel expressions of the Maxwellian
 * plasma convolution
 *
 * This struct and the Gauss-quadrature engine (convolute()/fsigma() in
 * RRDRratecoef.cxx, with fmaxwell() from fele.cxx) implement the same
 * Maxwellian plasma convolution
 *
 *     alpha(kt) = prefactor * integral kernel(E, kt) * sigma(E) dE
 *
 * in the electron-ion limit (m1_eV = hydroconst::mec2_eV, mm = 1). The
 * Gauss engine was deliberately left with its own expressions (a different
 * floating-point order) so that its tested output stays byte-identical.
 */
struct MaxwellianConvolution
  {
  double m1_eV = hydroconst::mec2_eV; // projectile mass in eV/c^2
  double mm = 1.0;                    // mass ratio (reduced mass)/m1
  bool xsec_mode = false;             // true: input is a cross section, false: a rate
                                      // coefficient

  double prefactor() const;                     // 2.0*mm*sqrt(mm/hydroconst::pi)
  double velocity_factor() const;               // xsec_mode ?
                                                // sqrt(2.0/m1_eV)*hydroconst::clight_cm_s
                                                // : 1.0
  double velocity(double E_eV) const;           // hydroconst::clight_cm_s*
                                                // sqrt(2.0*E_eV/m1_eV)
  double kernel(double E_eV, double kt) const;  // sqrt(E_eV)*exp(-E_eV*mm/kt)
  double to_alpha(double sum, double kt) const; // sum/kt/sqrt(kt), left to
                                                // right
  };
