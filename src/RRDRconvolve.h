/**
 * @file RRDRconvolve.h
 *
 * @brief Convolutions of RR and DR cross sections
 *
// SPDX-License-Identifier: MIT
 */
#pragma once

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
bool read_xy_file(const std::string &filename, std::vector<double> &x,
                  std::vector<double> &y, std::vector<double> *err,
                  bool *has_errors, bool echo_data, bool echo_comments);
