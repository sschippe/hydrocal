// SPDX-License-Identifier: MIT
/**
 * @file RRDRconvolve.cxx
 *
 * @brief convolutions of cross sections with electron energy distributions
 *
 * @author Stefan Schippers
 *
 * RRDRconvolve_PlasmaRateCoeff() computes Maxwellian plasma rate
 * coefficients from rate coefficients or cross sections read from a file,
 * from the analytic SCL cross section, or from SCL/NRD/DID/DIR cross
 * sections evaluated once on an energy grid.
 *
 * RRDRconvolve_MBrateCoeff() convolves x-y data with a flattened
 * Maxwellian, a Gaussian, or a normalized trapezoid electron energy
 * distribution, yielding a merged-beams rate coefficient.
 */

#include "RRDRconvolve.h"
#include "RRDRxsec.h"
#include "fele.h"
#include "hydroconst.h"
#include "hydromath.h"
#include "buildinfo.h"
#include "outputheader.h"
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "stdin_guard.h"

using namespace std;

/**
 * @brief Convolution yielding a plasma rate coefficient
 *
 * The convolution is carried out numerically. Input data do not have to be
 * spaced equidistantly. Lines starting with '#' are treated as comments and
 * skipped. An optional third column may hold the statistical uncertainty of
 * the rate coefficients or cross sections; if present, the uncertainties of
 * the resulting plasma rate coefficient (and of alpha*kt^3/2) are propagated
 * by standard error propagation (independent errors) and written to the
 * output file in the columns following each of the corresponding values.
 */
void RRDRconvolve_PlasmaRateCoeff(void)
  {
  string line, filename;
  ifstream ftemp;
  ofstream fout;
  int n = 0, choice = 0;
  double elo = 0.0, ehi = 0.0;
  cout << "\n Convolution of cross sections with a Maxwellian electron energy";
  cout << "\n distribution yielding the rate coefficient in a plasma as a";
  cout << "\n function of electron temperature kT (in eV).\n";

  cout << "\n Cross section data are read in from files containing at least";
  cout << "\n two columns. The first one is assumed to contain energies";
  cout << "\n in eV and the second either cross sections in cm^2 or rate";
  cout << "\n coefficients in cm^3/s. Before being convoluted the latter";
  cout << "\n are converted in to cross sections by division by the electron";
  cout << "\n velocity. The convolution is carried out numerically. Energies";
  cout << "\n do not have to be spaced equidistantly. Lines starting with"
       << "'#'";
  cout << "\n are treated as comments and skipped. An optional third";
  cout << "\n column may contain the statistical uncertainty of the rate";
  cout << "\n coefficients or cross sections. If present, the uncertainties of";
  cout << "\n the resulting plasma rate coefficient and of alpha*kt^3/2 are";
  cout << "\n propagated (assuming independent errors) and written to the";
  cout << "\n output file in the columns directly following each value.\n";

  cout << "\n The calculation of the plasma rate coefficients from";
  cout << "\n semiclassical RR cross sections with Stobbe corrections (option 3)";
  cout << "\n is carried out analytically without numerical convolution.\n";

  cout << "\n The RR cross sections of options 4-7 (SCL, NRD, DID, DIR)";
  cout << "\n are calculated internally once on an energy grid and convolved";
  cout << "\n numerically like the cross sections read from a file.";
  cout << "\n This is the faster route for the slow DID/DIR models.";
  cout << "\n The same integral is also available from 'Plasma";
  cout << "\n rate coeff. from theoretical cross sections' (group 6 item 4):";
  cout << "\n adaptive Gauss quadrature re-evaluates sigma at every temperature";
  cout << "\n and is the only scheme that can convolve narrow DR resonances.\n";
  cout << "\n Convolute what?";
  cout << "\n Cross section models used in options 3-7:";
  print_cross_section_models();
  cout << "\n   1: plasma rate coefficient from rate coefficients in a file";
  cout << "\n   2: plasma rate coefficient from cross sections in a file";
  cout << "\n   3: SCL cross section, analytic Maxwellian convolution (exact)";
  cout << "\n   4: SCL cross section on an energy grid, numerical convolution";
  cout << "\n   5: NRD cross section on an energy grid, numerical convolution";
  cout << "\n   6: DID cross section on an energy grid, numerical convolution (slow)";
  cout << "\n   7: DIR cross section on an energy grid, numerical convolution (very slow)";
  cout << "\n   8: nuclear reaction cross sections from file";
  while ((choice < 1) || (choice > 8))
    {
    cout << "\n Make a choice (0 quits) ...................................: ";
    choice = read_menu_choice();
    if (choice == 0)
      return;
    }

  double m1 = hydroconst::mec2_eV; // projectile mass
  double mm = 1.0;                 // mass ratio (reduced mass)/m1;
  int xsec_mode = 0;
  // for choice 3: analytic Maxwellian convolution of the SCL cross section
  bool analytic = false;
  // for choices 4-7: RR cross sections generated on an energy grid
  bool gen_xsec = false;
  SIGMARR sigfn = nullptr;
  double z = 0.0, emin = 0.0, emax = 0.0, edelta = 0.0;
  int nmin = 0, lmin = 0, nmax = 0, nele = 0;
  std::vector<double> fraction(2, 1.0);
  switch (choice)
    {
    case 8:
      xsec_mode = 1;
      double m2;
      cout << "\n Give target mass in atomic mass units ....: ";
      cin >> m2;
      cout << "\n Give projectile mass in atomic mass units : ";
      cin >> m1;
      mm = m2 / (m1 + m2);       // mass ratio (reduced mass)/m1;
      m1 *= hydroconst::muc2_eV; // conversion to eV
      cout << "\n Give name of file containing";
      cout << " energies (in eV) and cross sections ..: ";
      cin >> filename;
      break;
    case 3:
      {
      analytic = true;
      xsec_mode = 1; // electron-ion recombination: projectile is the electron
      cout << "\n Give effective nuclear charge ....................: ";
      cin >> z;
      z = fabs(z);
      cout << "\n Give nmin, nmax ..................................: ";
      cin >> nmin >> nmax;
      cout << "\n Give number of electrons already in nmin-shell ...: ";
      cin >> nele;
      break;
      }
    case 4:
    case 5:
    case 6:
    case 7:
      {
      gen_xsec = true;
      xsec_mode = 1; // electron-ion recombination: projectile is the electron
      switch (choice)
        {
        case 4:
          sigfn = (SIGMARR)sigmarrscl;
          break;
        case 5:
          sigfn = (SIGMARR)sigmarrnrd;
          break;
        case 6:
          sigfn = (SIGMARR)sigmarrdid;
          break;
        default:
          sigfn = (SIGMARR)sigmarrdir;
          break;
        }
      cout << "\n Give effective nuclear charge ....................: ";
      cin >> z;
      z = fabs(z);
      cout << "\n Give nmin, lmin, nmax ............................: ";
      cin >> nmin >> lmin >> nmax;
      cout << "\n Give number of electrons in minimum n,l shell ....: ";
      cin >> nele;
      // fraction of holes in the minimum n,l subshell; all subshells above it
      // are assumed to be empty, the ones below to be filled
      fraction[0] = 1.0 - nele / (4.0 * lmin + 2.0);
      cout << "\n Give energy range emin, emax, delta in eV";
      cout << " (emin<0: log scale) ..: ";
      cin >> emin >> emax >> edelta;
      break;
      }
    case 2:
      xsec_mode = 1;
      cout << "\n Give name of file containing";
      cout << " energies (in eV) and cross sections ..: ";
      cin >> filename;
      break;
    case 1:
      cout << "\n Give name of file containing";
      cout << " energies (in eV) and rate coefficients: ";
      cin >> filename;
      break;
    }

  MaxwellianConvolution conv;
  conv.m1_eV = m1;
  conv.mm = mm;
  conv.xsec_mode = xsec_mode;

  std::vector<double> ecm, alpha;
  std::vector<double> sig; // optional statistical uncertainties
  int nlines = 0;
  bool has_input_errors = false; // true if a 3rd (uncertainty) column exists
  if (gen_xsec)
    {
    // calculate the RR cross sections on an energy grid
    nlines = int((emax - emin) / edelta) + 1;
    ecm.resize(nlines);
    alpha.resize(nlines);
    sig.assign(nlines, 0.0);
    cout << "\n " << nlines << " cross sections will be calculated.\n";
    for (n = 0; n < nlines; n++)
      {
      double eV = emin + n * edelta;
      if (emin < 0)
        eV = exp(log(10.0) * eV);
      ecm[n] = eV;
      // the sigmarr* functions return E*sigma (eV cm^2)
      alpha[n] = sigfn(eV, z, fraction, 0, nmin, nmax, lmin) / eV;
      cout << setw(10) << uppercase << defaultfloat << setprecision(4) << eV << " " << setw(10) << uppercase
           << defaultfloat << setprecision(4) << alpha[n] << "\n";
      }
    cout << "\n " << setw(5) << nlines << " cross sections calculated !\n";
    }
  else if (!analytic)
    {
    // read the file into memory: lines whose first non-whitespace character
    // is '#' are comments and are skipped, as are blank lines
    read_xy_file(filename, ecm, alpha, &sig, &has_input_errors, true, false);
    nlines = (int)ecm.size();
    cout << "\n " << setw(5) << nlines << " lines read !\n";
    }
  if (!analytic && nlines < 2)
    {
    cerr << "\n Error: at least two data lines are required (found " << nlines << ").\n";
    return;
    }

  if (!analytic)
    {
    elo = ecm[0];
    ehi = ecm[nlines - 1];
    }
  double tmin, tmax, dt, t, kt;
  string infile = filename; // save the input file name ('filename' is reused below)
  cout << "\n Give name of output file ..................................: ";
  cin >> filename;
  string outfile = filename;
  fout.open(filename);

  int steps;
  cout << "\n Read temperatures from file? Give filename (0=no file) ....: ";
  cin >> filename;
  int read_temp = (filename != "0");
  string tempfile = filename;
  if (read_temp)
    {
    ftemp.open(filename);
    if (!ftemp.is_open())
      {
      read_temp = 0;
      cout << "\n file " << filename << " not found!";
      }
    else
      { // count the number of energies given in the data file
      steps = 0;
      while (getline(ftemp, line))
        steps++;
      steps--;
      ftemp.close();
      }
    }

  if (read_temp)
    {
    ftemp.open(filename);
    }
  else
    {
    cout << "\n Give log min, max, delta kT in eV (separated by spaces) ...: ";
    cin >> tmin >> tmax >> dt;
    steps = int((tmax - tmin) / dt);
    }

  // write the file header
  auto fnum = [](int prec, double v)
  {
    ostringstream s;
    s << defaultfloat << setprecision(prec) << v;
    return s.str();
  };
  string description;
  if (analytic)
    description = "Plasma rate coefficient from SCL cross sections, analytic "
                  "Maxwellian convolution";
  else if (gen_xsec)
    description = string("Plasma rate coefficient from ") +
                  (choice == 4   ? "SCL"
                   : choice == 5 ? "NRD"
                   : choice == 6 ? "DID"
                                 : "DIR") +
                  " cross sections convolved with a Maxwellian";
  else
    description = "Plasma rate coefficient from tabulated data convolved with a "
                  "Maxwellian";
  vector<outputheader::line_t> meta;
  switch (choice)
    {
    case 1:
      meta.push_back({"input", "rate coefficients in cm^3/s (electron-ion "
                               "recombination)"});
      break;
    case 2:
      meta.push_back({"input", "cross sections in cm^2 (electron-ion recombination)"});
      break;
    case 3:
      meta.push_back({"input", "RR cross sections in cm^2, semiclassical with Stobbe "
                               "corrections (SCL), analytic"});
      break;
    case 4:
      meta.push_back({"input", "RR cross sections in cm^2, semiclassical with Stobbe "
                               "corrections (SCL)"});
      break;
    case 5:
      meta.push_back({"input", "RR cross sections in cm^2, nonrelativistic dipole "
                               "approx. (NRD)"});
      break;
    case 6:
      meta.push_back({"input", "RR cross sections in cm^2, relativistic dipole "
                               "approx. (DID)"});
      break;
    case 7:
      meta.push_back({"input", "RR cross sections in cm^2, fully retarded "
                               "relativistic (DIR)"});
      break;
    default:
      meta.push_back({"input", "cross sections in cm^2 (nuclear reactions)"});
    }
  if (gen_xsec || analytic)
    {
    meta.push_back({"nuclear charge", fnum(6, z)});
    meta.push_back({"nmin", to_string(nmin)});
    if (gen_xsec)
      meta.push_back({"lmin", to_string(lmin)});
    meta.push_back({"nmax", to_string(nmax)});
    if (gen_xsec)
      meta.push_back({"nele (nmin,lmin shell)", to_string(nele)});
    else
      meta.push_back({"nele (nmin shell)", to_string(nele)});
    if (gen_xsec)
      {
      // for a log grid the spacing refers to log10(E/eV)
      meta.push_back({"grid spacing", fnum(4, edelta)});
      meta.push_back({"grid scale", emin < 0 ? "log10" : "linear"});
      }
    }
  else
    {
    meta.push_back({"input file", infile});
    }
  if (!analytic)
    {
    meta.push_back({"min energy (eV)", fnum(4, elo)});
    meta.push_back({"max energy (eV)", fnum(4, ehi)});
    meta.push_back({"no. of data pts", to_string(nlines)});
    }
  if (choice == 1 || choice == 2)
    meta.push_back({"input uncertainties", has_input_errors ? "yes" : "no"});
  meta.push_back({"mass ratio mm", fnum(6, mm)});
  meta.push_back({"projectile mass (eV)", fnum(6, m1)});
  if (read_temp)
    {
    meta.push_back({"temperature file", tempfile});
    meta.push_back({"no. of temperatures", to_string(steps + 1)});
    }
  else
    {
    meta.push_back({"log10(kTmin/eV)", fnum(4, tmin)});
    meta.push_back({"log10(kTmax/eV)", fnum(4, tmax)});
    meta.push_back({"no. of temperatures", to_string(steps + 1)});
    }
  outputheader::write(fout, description, outfile, meta);
  fout << "###  T (K) [1]  kT (eV) [2]  alpha (cm^3/s) [3]";
  if (choice == 1 || choice == 2)
    fout << "  d_alpha (cm^3/s) [4]  alpha*kt^3/2 [5]  d_(alpha*kt^3/2) [6]";
  else
    fout << "  alpha*kt^3/2 [4]";
  if (analytic)
    fout << "  beta (cm^3/s) [5]  kt^(5/2)*beta [6]\n";
  else
    fout << "\n";
  fout << "###-----------------------------------------------------------------------------------------------\n";

  for (int i = 0; i <= steps; i++)
    {
    if (read_temp)
      {
      getline(ftemp, line);
      istringstream ss(line);
      ss >> kt;
      }
    else
      {
      t = tmin + i * dt;
      kt = exp(log(10.0) * t);
      }
    double sum, ssum;
    if (analytic)
      {
      // closed-form Maxwellian average of the SCL cross section; no
      // numerical convolution, hence no propagated uncertainty
      sum = alphaRRplasmaSCL(kt, z, nmin, nmax, nele) * kt * sqrt(kt);
      ssum = 0.0;
      }
    else
      {
      double delta = 0.5 * (ecm[1] - ecm[0]);
      double f = conv.kernel(ecm[0], kt);
      if (xsec_mode)
        f *= sqrt(ecm[0]);
      sum = ecm[0] < elo ? 0.0 : delta * f * alpha[0];
      // standard error propagation: the sum is a linear combination of the
      // input values, so (with independent errors) the variance of the
      // contribution of each point is the square of the weighted uncertainty
      double sumsig2 = ecm[0] < elo ? 0.0 : (delta * f * sig[0]) * (delta * f * sig[0]);
      for (n = 1; n < nlines - 1; n++)
        {
        if ((elo < ecm[n]) && (ecm[n] < ehi))
          {
          delta = 0.5 * (ecm[n + 1] - ecm[n - 1]);
          f = conv.kernel(ecm[n], kt);
          if (xsec_mode)
            f *= sqrt(ecm[n]);
          sum += delta * f * alpha[n];
          sumsig2 += (delta * f * sig[n]) * (delta * f * sig[n]);
          }
        }
      if (ecm[nlines - 1] <= ehi)
        {
        delta = 0.5 * (ecm[nlines - 1] - ecm[nlines - 2]);
        f = conv.kernel(ecm[nlines - 1], kt);
        if (xsec_mode)
          f *= sqrt(ecm[nlines - 1]);
        sum += delta * f * alpha[nlines - 1];
        sumsig2 += (delta * f * sig[nlines - 1]) * (delta * f * sig[nlines - 1]);
        }
      double gfac = conv.prefactor();
      if (conv.xsec_mode)
        gfac *= conv.velocity_factor();
      sum *= gfac;
      ssum = gfac * sqrt(sumsig2); // uncertainty of alpha*kt^3/2
      }
    double salpha = conv.to_alpha(ssum, kt); // uncertainty of alpha
    fout << setw(10) << uppercase << defaultfloat << setprecision(4) << kt / hydroconst::kB_eV_K << "   " << setw(10)
         << uppercase << defaultfloat << setprecision(4) << kt << "    " << setw(10) << uppercase << defaultfloat
         << setprecision(4) << conv.to_alpha(sum, kt);
    if (choice == 1 || choice == 2)
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4) << salpha;
    fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4) << sum;
    if (analytic)
      {
      double beta = betaRRplasmaSCL(kt, z, nmin, nmax, nele);
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4) << beta << "   " << setw(10)
           << uppercase << defaultfloat << setprecision(4) << beta * kt * kt * sqrt(kt);
      }
    else if (choice == 1 || choice == 2)
      {
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4) << ssum;
      }
    fout << "\n";
    }
  fout.close();
  if (read_temp)
    ftemp.close();
  }

/***************************************************************************/
/**
 * @brief Convolution yielding a convolved cross section and a merged-beams rate
 * coefficient
 *
 * @param data_type = 1: convolve cross section data
 * @param data_type = 2: convolve rate coefficient data
 *
 * The convolution is carried out numerically. Input data do not have to be
 * spaced equidistantly.
 */
void RRDRconvolve_MBrateCoeff(int datatype)
  {
  if (datatype == 1)
    {
    cout << "\n Convolution of cross sections contained as x-, y- columns";
    cout << "\n separated by a <space> in a file ";
    }
  if (datatype == 2)
    {
    cout << "\n Derivation of an experimental cross section from a rate "
            "coefficient";
    cout << "\n contained as <space> separated  x-, y- columns in a file and "
            "convolution";
    cout << "\n of the cross sections ";
    }
  cout << "with a flattened Maxwellian, with a Gaussian, or a";
  cout << "\n normalized trapezoid electron energy distribution yielding";
  cout << "\n a convoluted cross section and a merged beams rate coefficient.";
  cout << "\n \n";

  if (datatype == 1)
    {
    cout << "\n Cross section data are read in from files containing at least";
    }
  if (datatype == 2)
    {
    cout << "\n Rate coefficient data are read in from files containing at "
            "least";
    }
  cout << "\n two columns. The first one is assumed to contain energies";
  if (datatype == 1)
    {
    cout << "\n and the second cross sections.\n";
    }
  if (datatype == 2)
    {
    cout << "\n and the second rate coefficients.\n";
    }

  cout << "\n The convolution is carried out numerically. Energies";
  cout << "\n do not have to be spaced equidistantly.\n";

  cout << "\n The output file contains four columns: ";
  cout << "\n Energy (eV), convoluted cross section (cm^2),";
  cout << "\n rate coeffient (cm^3/s), and convolution width (eV).\n";

  int choice = 0;
  cout << "\n Convolute with?";
  cout << "\n   1: flattened Maxwellian (or isotropic with FWHM ~ E^0.5)";
  cout << "\n   2: normalized Gaussian (FWHM energy independent)";
  cout << "\n   3: normalized trapezoid";
  while ((choice < 1) || (choice > 3))
    {
    cout << "\n Make a choice .............................................: ";
    choice = read_menu_choice();
    }

  string filename, filenameout, line;
  ifstream fenergy;
  ofstream fout;
  double e_unit, cs_unit, tolerance;
  int fin_exists = 0;

  int nlines = 0, n;
  vector<double> ecm, xsec;
  while (!fin_exists)
    {
    cout << "\n Unconvoluted cross sections are now read from a file.";
    cout << "\n Lines starting with '#' and empty lines are skipped.";
    cout << "\n Give name of input file..................................: ";
    cin >> filename;
    if (read_xy_file(filename, ecm, xsec, nullptr, nullptr, false, true))
      {
      nlines = (int)ecm.size();
      fin_exists = 1;
      }
    }

  cout << "\n Give energy unit in eV ..................................: ";
  cin >> e_unit;
  cout << "\n Give cross section unit in cm^2 .........................: ";
  cin >> cs_unit;

  cout << "\n\n If the x-axis spacing is too coarse the convolution is bound "
          "to fail.";
  cout << "\n In this case the convoluted cross section is substitued by the "
          "original.";
  cout << "\n cross section. The associated quality of the convolution is "
          "monitored by";
  cout << "\n checking whether the normalization integral of the distribution";
  cout << "\n function evaluates to 1. The user can allow for tiny deviations "
          "from 1 by";
  cout << "\n making an appropriate choice for the 'tolerance'. A reasonable "
          "value would";
  cout << "\n be 1e-4. The check can be switched off by setting 'tolerance <= "
          "0.0'.\n";

  cout << "\n Give tolerance (<=0 means no check) .....................: ";
  cin >> tolerance;

  // drop rows with negative raw energy (before the unit conversion), then
  // apply the unit conversions
  double elo = 1E99, ehi = -1E99;
  MaxwellianConvolution conv; // electron as projectile (all defaults)
  int nkept = 0;
  for (n = 0; n < nlines; n++)
    {
    if (ecm[n] < 0)
      continue;
    ecm[nkept] = ecm[n] * e_unit; // energies are now in eV
    xsec[nkept] = xsec[n];
    if (datatype == 2)
      xsec[nkept] /= conv.velocity(ecm[nkept]);
    xsec[nkept] *= cs_unit; // cross sections are now in cm^2
    if (ecm[nkept] < elo)
      elo = ecm[nkept];
    if (ecm[nkept] > ehi)
      ehi = ecm[nkept];
    nkept++;
    }
  nlines = nkept;
  ecm.resize(nlines);
  xsec.resize(nlines);
  cout << "\n Unconvoluted cross sections read at " << nlines << " energies";
  cout << "\n                             ranging from " << uppercase << defaultfloat << setprecision(6) << elo
       << " to " << uppercase << defaultfloat << setprecision(6) << ehi << " eV.\n";

  if (nlines < 2)
    {
    cout << "\n Error: at least two data lines are required.\n";
    return;
    }

  // calculate second derivative for spline interpolation below
  vector<double> dderiv(nlines, 0.0);
  spline(nlines, ecm, xsec, dderiv);

  FELE fele = NULL;
  double fwhm = 0.0, ktpar, ktperp;
  switch (choice)
    {
    case 1:
      cout << "\n Give parallel electron beam temperature in meV ..........: ";
      cin >> ktpar;
      ktpar *= 0.001;
      cout << "\n Give perpendicular electron beam temperature in meV .....: ";
      cin >> ktperp;
      ktperp *= 0.001;
      fele = &fecool;
      break;
    case 2:
      cout << "\n Give fwhm in eV .........................................: ";
      cin >> ktpar;
      fele = &felegauss;
      break;
    case 3:
      cout << "\n Give base width in eV ...................................: ";
      cin >> ktpar;
      cout << "\n  Give top width in eV ...................................: ";
      cin >> ktperp;
      fele = &trapezoid;
      break;
    }

  double eV, emin, emax, edelta;
  int steps;
  // in order to generate theoretical rate coefficients at exactly the
  // same energies as given in an experimental data file, the energies
  // from this file can be read in. It is assumed that energies are
  // listed in the first column of the experimental data file.
  cout << "\n Read energies from file? Give filename (0=no file) ......: ";
  line = "0";
  cin >> filename;
  int read_energy = (filename != "0");
  if (read_energy)
    {
    fenergy.open(filename);
    if (!fenergy.is_open())
      {
      read_energy = 0;
      cout << "\n file " << filename << " not found!";
      }
    else
      { // count the number of energies given in the data file
      steps = 0;
      while (getline(fenergy, line))
        steps++;
      steps--;
      fenergy.close();
      }
    }
  if (!read_energy)
    {
    cout << "\n Give energy range (emin,emax,delta) .....................: ";
    cin >> emin >> emax >> edelta;
    steps = int((emax - emin) / edelta);
    }
  cout << "\n Convolved cross sections will be calculated at " << steps << " energies.\n";
  cout << "\n Give name of output file ................................: ";
  cin >> filenameout;
  cout << "\n Progress: ";
  fout.open(filenameout);
  auto fnum = [](double v)
  {
    ostringstream s;
    s << v;
    return s.str();
  };
  outputheader::write(
    fout, "Convolved cross sections and merged-beams rate coefficients", filenameout,
    {{"min energy (eV)", fnum(elo)}, {"max energy (eV)", fnum(ehi)}, {"no. of energies", to_string(steps + 1)}});
  fout << "      Erel           sigma           alpha                  FWHM\n";
  fout << "      (eV)           (cm^2)          (cm^3/s)               (eV)\n";

  if (read_energy)
    {
    fenergy.open(filename);
    if (!fenergy.is_open())
      cerr << "Error opening file";
    }

  for (int i = 0; i <= steps; i++)
    { // loop over energies
    if ((i % 100) == 0)
      cout << "." << flush;
    if (read_energy)
      {
      getline(fenergy, line);
      istringstream ss(line);
      ss >> eV;
      }
    else
      {
      eV = emin + i * edelta;
      if (emin < 0)
        eV = exp(log(10.0) * eV);
      }

    double fpar, fperp;
    switch (choice)
      {
      case 1:
        fpar = 4 * sqrt(ktpar * eV * log(2.0));
        fperp = log(2.0) * ktperp;
        fwhm = sqrt(fpar * fpar + fperp * fperp);
        break;
      case 2:
        fwhm = ktpar;
        break;
      case 3:
        fwhm = 0.5 * (ktpar + ktperp);
        break;
      }

    double delta = ecm[1] - ecm[0];
    double df = delta * fele(eV, ecm[0], ktpar, ktperp);
    double sumdf = ecm[0] < elo ? 0.0 : df;
    double sumdfx = ecm[0] < elo ? 0.0 : df * xsec[0];

    for (n = 1; n < nlines - 1; n++)
      {
      if ((elo < ecm[n]) && (ecm[n] < ehi))
        {
        delta = 0.5 * (ecm[n + 1] - ecm[n - 1]);
        df = delta * fele(eV, ecm[n], ktpar, ktperp);
        sumdf += df;
        sumdfx += df * xsec[n];
        }
      }

    if (ecm[nlines - 1] <= ehi)
      {
      delta = ecm[nlines - 1] - ecm[nlines - 2];
      df = delta * fele(eV, ecm[n], ktpar, ktperp);
      sumdf += df;
      sumdfx += df * xsec[nlines - 1];
      }

    // Here we check wether the integration yields a normalized distribution
    // function. This is not the case if the cross-section grid is too coarse,
    // i.e. when the width of the distribution function is smaller than the
    // difference between adjacent energy points of the cross-section grid. In
    // this case we substitute the convoluted cross section by the cross section
    // itself.
    if ((tolerance > 0.0) && (fabs(sumdf - 1.0) > tolerance))
      {
      // cubic spline interpolation

      sumdfx = splint(eV, nlines, ecm, xsec, dderiv);
      }

    if (fabs(sumdfx) < 1E-99)
      sumdfx = 0.0;
    double rate_coeff = sumdfx * sqrt(2 * eV / hydroconst::mec2_eV) * hydroconst::clight_cm_s;
    fout << setw(15) << uppercase << defaultfloat << setprecision(8) << eV << "   " << setw(15) << uppercase
         << defaultfloat << setprecision(8) << sumdfx << "   " << setw(15) << uppercase << defaultfloat
         << setprecision(8) << rate_coeff << "   " << setw(15) << uppercase << defaultfloat << setprecision(8) << fwhm
         << "\n";
    } // end for(i...)
  fout.close();
  if (read_energy)
    fenergy.close();
  cout << "\n\n";
  }

/////////////////////////////////////////////////////////////////////
/**
 * @brief reads x-y data from a file, with an optional third error column
 *
 * Single pass over the file: a line whose first non-whitespace character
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
                  bool *has_errors, bool echo_data, bool echo_comments)
  {
  ifstream fin(filename);
  if (!fin.is_open())
    return false;
  string line;
  while (getline(fin, line))
    {
    size_t pos = line.find_first_not_of(" \t\r");
    if (pos == string::npos)
      continue; // blank line
    if (line[pos] == '#')
      {
      if (echo_comments)
        cout << "# " << line << "\n";
      continue;
      }
    istringstream ss(line);
    double nx = 0, ny = 0, nz = 0;
    ss >> nx >> ny;
    if (err != nullptr)
      {
      if (ss >> nz)
        *has_errors = true;
      err->push_back(nz);
      }
    x.push_back(nx);
    y.push_back(ny);
    if (echo_data)
      cout << setw(10) << uppercase << defaultfloat << setprecision(4) << nx << " " << setw(10) << uppercase
           << defaultfloat << setprecision(4) << ny << "\n";
    }
  fin.close();
  return true;
  }

/////////////////////////////////////////////////////////////////////
/**
 * @brief mass, prefactor, velocity and kernel expressions of the Maxwellian
 * plasma convolution (see the declaration in RRDRconvolve.h)
 */
double MaxwellianConvolution::prefactor() const
  {
  return 2.0 * mm * sqrt(mm / hydroconst::pi);
  }

double MaxwellianConvolution::velocity_factor() const
  {
  return xsec_mode ? sqrt(2.0 / m1_eV) * hydroconst::clight_cm_s : 1.0;
  }

double MaxwellianConvolution::velocity(double E_eV) const
  {
  return hydroconst::clight_cm_s * sqrt(2.0 * E_eV / m1_eV);
  }

double MaxwellianConvolution::kernel(double E_eV, double kt) const
  {
  return sqrt(E_eV) * exp(-E_eV * mm / kt);
  }

double MaxwellianConvolution::to_alpha(double sum, double kt) const
  {
  return sum / kt / sqrt(kt); // evaluated left to right
  }
