// SPDX-License-Identifier: MIT
#pragma once
//
// outputheader.h — standard header block for hydrocal output files
//
// Every data file written by hydrocal starts with the same header:
//
//   ####...####  (100 '#')
//   ### <description>
//   ###
//   ###           hydrocal version : 1.0.5
//   ###          hydrocal revision : 2152
//   ###                     git id : v1.0.4-28-g2350065
//   ###                  filename : result.sig
//   ###          start date & time : Mon Dec 14 15:52:11 2026
//   ###              <extra label> : <extra value>
//   ###
//
// Labels are right-justified to a fixed 27-character column so that the
// " : " separators line up in every file, independent of the label length.  Callers append file-specific metadata lines
// (publication, DOI, input parameters, ...) via `meta`, in the order given.
// A `meta` entry with an empty value is written as a bare section line
// ("### <label>") without a " : " separator.
//
// All header lines start with '#', so program-internal readers can skip
// them, and the test suite strips file headers with `grep -v '^#'`.

#include <ctime>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "buildinfo.h" // generated at build time: HYDROCAL_VERSION, HYDROCAL_REVISION, HYDROCAL_GITID

namespace outputheader
  {

using line_t = std::pair<std::string, std::string>;

inline void write(std::ostream &out, const std::string &description, const std::string &filename,
                  const std::vector<line_t> &meta = {})
  {
  auto field = [&out](const std::string &label)
  {
    if (label.size() > 27)
      out << "### " << label; // longer labels keep one space, colon shifts
    else
      out << "###" << std::string(27 - label.size(), ' ') << label;
    out << " : ";
  };

  out << std::string(100, '#') << "\n";
    {
    std::string rest = description;
    std::size_t pos;
    do
      {
      pos = rest.find('\n');
      out << "### " << (pos == std::string::npos ? rest : rest.substr(0, pos)) << "\n";
      if (pos != std::string::npos)
        rest.erase(0, pos + 1);
      } while (pos != std::string::npos);
    }
  out << "###\n";

  time_t rawtime;
  time(&rawtime);
  std::string stamp;
  if (struct tm *timeinfo = localtime(&rawtime))
    {
    if (char *s = asctime(timeinfo))
      {
      stamp = s;
      if (!stamp.empty() && stamp.back() == '\n')
        stamp.pop_back();
      }
    }

  field("hydrocal version");
  out << HYDROCAL_VERSION << "\n";
  field("hydrocal revision");
  out << HYDROCAL_REVISION << "\n";
  field("git id");
  out << HYDROCAL_GITID << "\n";
  field("filename");
  out << filename << "\n";
  field("start date & time");
  out << stamp << "\n";
  for (const auto &m : meta)
    {
    if (m.second.empty())
      {
      // empty value marks a section line, e.g. "lowest occupied subshell"
      out << "### " << m.first << "\n";
      }
    else
      {
      field(m.first);
      out << m.second << "\n";
      }
    }
  out << "###\n";
  }

  } // namespace outputheader
