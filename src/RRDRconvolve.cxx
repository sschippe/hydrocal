/**
 * @file RRDRconvolve.cxx
 *
 * @brief Recombination rate coefficients from tabulated RR or DR cross sections
 *
// SPDX-License-Identifier: MIT
 *
 * The convolution is with
 * - either an isotropic Maxwellian yield a plasma rate coefficient as function
of electron temperature [convolute_alpha()]
 * - or a flattened or gaussian energy distribution yielding a convoluted cross
section and a rate  coefficient [convflat()].
 */

#include "RRDRxsec.h"
#include "fele.h"
#include "hydroconst.h"
#include "hydromath.h"
#include "buildinfo.h"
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
void RRDRconvolve_PlasmaRateCoeff(void) {
  string line, filename;
  ifstream fin, ftemp;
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
  cout << "\n are calculated internally on an energy grid and convolved";
  cout << "\n numerically like the cross sections read from a file.\n";

  cout << "\n Convolute what?";
  cout << "\n   1: rate coefficients from file";
  cout << "\n   2: cross sections from file (electron ion collisions)";
  cout << "\n   3: RR cross section Bethe&Salpeter with Stobbe corrections (SCL), analytic convolution";
  cout << "\n   4: RR cross section Bethe&Salpeter with Stobbe corrections (SCL), numerical convolution";
  cout << "\n   5: RR cross section from nonrelativistic dipole approximation (NRD), numerical";
  cout << "\n   6: RR cross section from relativistic dipole approximation (DID), numerical (slow)";
  cout << "\n   7: RR cross section from fully retarded relativistic calculation (DIR), numerical (very slow)";
  cout << "\n   8: cross sections from file (nuclear reactions) \n";
  while ((choice < 1) || (choice > 8)) {
    cout << "\n Make a choice .............................................: ";
    cin >> choice;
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
  switch (choice) {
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
  case 3: {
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
  case 7: {
    gen_xsec = true;
    xsec_mode = 1; // electron-ion recombination: projectile is the electron
    switch (choice) {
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

  std::vector<double> ecm, alpha;
  std::vector<double> sig; // optional statistical uncertainties
  int nlines = 0;
  bool has_input_errors = false; // true if a 3rd (uncertainty) column exists
  if (gen_xsec) {
    // calculate the RR cross sections on an energy grid
    nlines = int((emax - emin) / edelta) + 1;
    ecm.resize(nlines);
    alpha.resize(nlines);
    sig.assign(nlines, 0.0);
    cout << "\n " << nlines << " cross sections will be calculated.\n";
    for (n = 0; n < nlines; n++) {
      double eV = emin + n * edelta;
      if (emin < 0)
        eV = exp(log(10.0) * eV);
      ecm[n] = eV;
      // the sigmarr* functions return E*sigma (eV cm^2)
      alpha[n] = sigfn(eV, z, fraction, 0, nmin, nmax, lmin) / eV;
      cout << setw(10) << uppercase << defaultfloat << setprecision(4) << eV
           << " " << setw(10) << uppercase << defaultfloat << setprecision(4)
           << alpha[n] << "\n";
    }
    cout << "\n " << setw(5) << nlines << " cross sections calculated !\n";
  } else if (!analytic) {
    // read the file into memory, counting only data lines: lines whose first
    // non-whitespace character is '#' are comments and are skipped, as are
    // blank lines
    std::vector<string> rawlines;
    fin.open(filename);
    while (getline(fin, line))
      rawlines.push_back(line);
    fin.close();
    for (const string &l : rawlines) {
      size_t pos = l.find_first_not_of(" \t\r");
      if (pos == string::npos || l[pos] == '#')
        continue;
      nlines++;
    }
    ecm.resize(nlines);
    alpha.resize(nlines);
    sig.assign(nlines, 0.0);
    n = 0;
    for (const string &l : rawlines) {
      size_t pos = l.find_first_not_of(" \t\r");
      if (pos == string::npos || l[pos] == '#')
        continue;
      istringstream ss(l);
      ss >> ecm[n] >> alpha[n];
      if (ss >> sig[n])
        has_input_errors = true;
      cout << setw(10) << uppercase << defaultfloat << setprecision(4) << ecm[n]
           << " " << setw(10) << uppercase << defaultfloat << setprecision(4)
           << alpha[n] << "\n";
      n++;
    }
    cout << "\n " << setw(5) << nlines << " lines read !\n";
  }
  if (!analytic && nlines < 2) {
    cerr << "\n Error: at least two data lines are required (found "
         << nlines << ").\n";
    return;
  }

  if (!analytic) {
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
  if (read_temp) {
    ftemp.open(filename);
    if (!ftemp.is_open()) {
      read_temp = 0;
      cout << "\n file " << filename << " not found!";
    } else { // count the number of energies given in the data file
      steps = 0;
      while (getline(ftemp, line))
        steps++;
      steps--;
      ftemp.close();
    }
  }

  if (read_temp) {
    ftemp.open(filename);
  } else {
    cout << "\n Give log min, max, delta kT in eV (separated by spaces) ...: ";
    cin >> tmin >> tmax >> dt;
    steps = int((tmax - tmin) / dt);
  }

  // write the file header
  time_t rawtime;
  struct tm *timeinfo;
  time(&rawtime);
  timeinfo = localtime(&rawtime);
  fout << "#################################################################################################"
       << endl;
  if (analytic)
    fout << "### Plasma rate coefficient from SCL cross sections, analytic Maxwellian convolution"
         << endl;
  else if (gen_xsec)
    fout << "### Plasma rate coefficient from "
         << (choice == 4 ? "SCL" : choice == 5 ? "NRD"
             : choice == 6 ? "DID" : "DIR")
         << " cross sections convolved with a Maxwellian" << endl;
  else
    fout << "### Plasma rate coefficient from tabulated data convolved with a Maxwellian"
         << endl;
  fout << "###" << endl;
  fout << "###      hydrocal revision : " << HYDROCAL_REVISION << endl;
  fout << "###               filename : " << outfile << endl;
  fout << "###      start date & time : " << asctime(timeinfo);
  fout << "###" << endl;
  switch (choice) {
  case 1:
    fout << "###                  input : rate coefficients in cm^3/s (electron-ion recombination)\n";
    break;
  case 2:
    fout << "###                  input : cross sections in cm^2 (electron-ion recombination)\n";
    break;
  case 3:
    fout << "###                  input : RR cross sections in cm^2, semiclassical with Stobbe corrections (SCL), analytic\n";
    break;
  case 4:
    fout << "###                  input : RR cross sections in cm^2, semiclassical with Stobbe corrections (SCL)\n";
    break;
  case 5:
    fout << "###                  input : RR cross sections in cm^2, nonrelativistic dipole approx. (NRD)\n";
    break;
  case 6:
    fout << "###                  input : RR cross sections in cm^2, relativistic dipole approx. (DID)\n";
    break;
  case 7:
    fout << "###                  input : RR cross sections in cm^2, fully retarded relativistic (DIR)\n";
    break;
  default:
    fout << "###                  input : cross sections in cm^2 (nuclear reactions)\n";
  }
  if (gen_xsec || analytic) {
    fout << "###         nuclear charge : " << setprecision(6) << z << endl;
    fout << "###                   nmin : " << nmin << endl;
    if (gen_xsec)
      fout << "###                   lmin : " << lmin << endl;
    fout << "###                   nmax : " << nmax << endl;
    if (gen_xsec)
      fout << "### nele (nmin,lmin shell) : " << nele << endl;
    else
      fout << "###      nele (nmin shell) : " << nele << endl;
    if (gen_xsec) {
      // for a log grid the spacing refers to log10(E/eV)
      fout << "###           grid spacing : " << setprecision(4) << edelta << endl;
      fout << "###             grid scale : " << (emin < 0 ? "log10" : "linear")
           << endl;
    }
  } else {
    fout << "###             input file : " << infile << endl;
  }
  if (!analytic) {
    fout << "###        min energy (eV) : " << defaultfloat << setprecision(4) << elo << endl;
    fout << "###        max energy (eV) : " << defaultfloat << setprecision(4) << ehi << endl;
    fout << "###        no. of data pts : " << nlines << endl;
  }
  if (choice == 1 || choice == 2)
    fout << "###    input uncertainties : "
         << (has_input_errors ? "yes" : "no") << endl;
  fout << "###          mass ratio mm : " << setprecision(6) << mm << endl;
  fout << "###   projectile mass (eV) : " << setprecision(6) << m1 << endl;
  if (read_temp) {
    fout << "###       temperature file : " << tempfile << endl;
    fout << "###    no. of temperatures : " << steps + 1 << endl;
  } else {
    fout << "###        log10(kTmin/eV) : " << setprecision(4) << tmin << endl;
    fout << "###        log10(kTmax/eV) : " << setprecision(4) << tmax << endl;
    fout << "###    no. of temperatures : " << steps + 1 << endl;
  }
  fout << "#################################################################################################"
       << endl;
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

  for (int i = 0; i <= steps; i++) {
    if (read_temp) {
      getline(ftemp, line);
      istringstream ss(line);
      ss >> kt;
    } else {
      t = tmin + i * dt;
      kt = exp(log(10.0) * t);
    }
    double sum, ssum;
    if (analytic) {
      // closed-form Maxwellian average of the SCL cross section; no
      // numerical convolution, hence no propagated uncertainty
      sum = alphaRRplasmaSCL(kt, z, nmin, nmax, nele) * kt * sqrt(kt);
      ssum = 0.0;
    } else {
      double delta = 0.5 * (ecm[1] - ecm[0]);
      double f = sqrt(ecm[0]) * exp(-ecm[0] * mm / kt);
      if (xsec_mode)
        f *= sqrt(ecm[0]);
      sum = ecm[0] < elo ? 0.0 : delta * f * alpha[0];
      // standard error propagation: the sum is a linear combination of the
      // input values, so (with independent errors) the variance of the
      // contribution of each point is the square of the weighted uncertainty
      double sumsig2 = ecm[0] < elo ? 0.0
                                    : (delta * f * sig[0]) * (delta * f * sig[0]);
      for (n = 1; n < nlines - 1; n++) {
        if ((elo < ecm[n]) && (ecm[n] < ehi)) {
          delta = 0.5 * (ecm[n + 1] - ecm[n - 1]);
          f = sqrt(ecm[n]) * exp(-ecm[n] * mm / kt);
          if (xsec_mode)
            f *= sqrt(ecm[n]);
          sum += delta * f * alpha[n];
          sumsig2 += (delta * f * sig[n]) * (delta * f * sig[n]);
        }
      }
      if (ecm[nlines - 1] <= ehi) {
        delta = 0.5 * (ecm[nlines - 1] - ecm[nlines - 2]);
        f = sqrt(ecm[nlines - 1]) * exp(-ecm[nlines - 1] * mm / kt);
        if (xsec_mode)
          f *= sqrt(ecm[nlines - 1]);
        sum += delta * f * alpha[nlines - 1];
        sumsig2 += (delta * f * sig[nlines - 1]) * (delta * f * sig[nlines - 1]);
      }
      double gfac = 2.0 * mm * sqrt(mm / hydroconst::pi);
      if (xsec_mode)
        gfac *= sqrt(2.0 / m1) * hydroconst::clight_cm_s;
      sum *= gfac;
      ssum = gfac * sqrt(sumsig2); // uncertainty of alpha*kt^3/2
    }
    double salpha = ssum / kt / sqrt(kt); // uncertainty of alpha
    fout << setw(10) << uppercase << defaultfloat << setprecision(4)
         << kt / hydroconst::kB_eV_K << "   " << setw(10) << uppercase
         << defaultfloat << setprecision(4) << kt << "    " << setw(10)
         << uppercase << defaultfloat << setprecision(4) << sum / kt / sqrt(kt);
    if (choice == 1 || choice == 2)
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4)
           << salpha;
    fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4)
         << sum;
    if (analytic) {
      double beta = betaRRplasmaSCL(kt, z, nmin, nmax, nele);
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4)
           << beta << "   " << setw(10) << uppercase << defaultfloat
           << setprecision(4) << beta * kt * kt * sqrt(kt);
    } else if (choice == 1 || choice == 2) {
      fout << "   " << setw(10) << uppercase << defaultfloat << setprecision(4)
           << ssum;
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
void RRDRconvolve_MBrateCoeff(int datatype) {
  if (datatype == 1) {
    cout << "\n Convolution of cross sections contained as x-, y- columns";
    cout << "\n separated by a <space> in a file ";
  }
  if (datatype == 2) {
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

  if (datatype == 1) {
    cout << "\n Cross section data are read in from files containing at least";
  }
  if (datatype == 2) {
    cout << "\n Rate coefficient data are read in from files containing at "
            "least";
  }
  cout << "\n two columns. The first one is assumed to contain energies";
  if (datatype == 1) {
    cout << "\n and the second cross sections.\n";
  }
  if (datatype == 2) {
    cout << "\n and the second rate coefficients.\n";
  }

  cout << "\n The convolution is carried out numerically. Energies";
  cout << "\n do not have to be spaced equidistantly.\n";

  cout << "\n The output file contains four columns: ";
  cout << "\n Energy (eV), convoluted cross section (cm^2),";
  cout << "\n rate coeffient (cm^3/s), and convolution width (eV).\n";

  int choice;
  cout << "\n Convolute with?";
  cout << "\n   1: flattened Maxwellian (or isotropic with FWHM ~ E^0.5)";
  cout << "\n   2: normalized Gaussian (FWHM energy independent)";
  cout << "\n   3: normalized trapezoid";
  cout << "\n      Make a choice ......................................: ";
  cin >> choice;

  string filename, filenameout, line;
  ifstream fin, fenergy;
  ofstream fout;
  double e_unit, cs_unit, tolerance;
  int fin_exists = 0;

  while (!fin_exists) {
    cout << "\n Unconvoluted cross sections are now read from a file.";
    cout << "\n ATTENTION: The file must not contain empty lines!";
    cout << "\n Give name of input file..................................: ";
    cin >> filename;
    fin.open(filename);
    if (fin.is_open())
      fin_exists = 1;
  }

  int nlines = 0, n;
  while (getline(fin, line)) {
    if (line[0] == '#') {
      cout << "# " << line << "\n";
    } else {
      nlines++;
    }
  }
  fin.close();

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

  double elo = 1E99, ehi = -1E99;
  vector<double> ecm(nlines, 0.0);
  vector<double> xsec(nlines, 0.0);

  fin.open(filename);
  for (n = 0; n < nlines; n++) {
    getline(fin, line);
    if (line[0] == '#') {
      n--;
      continue;
    } // skip comment lines
    istringstream ss(line);
    ss >> ecm[n] >> xsec[n];
    if (ecm[n] < 0) {
      nlines--;
      n--;
      continue;
    }
    ecm[n] *= e_unit; // energies are now in eV
    if (datatype == 2) {
      xsec[n] /=
          (hydroconst::clight_cm_s * sqrt(2.0 * ecm[n] / hydroconst::mec2_eV));
    }
    xsec[n] *= cs_unit; // cross sections are now in cm^2
    if (ecm[n] < elo)
      elo = ecm[n];
    if (ecm[n] > ehi)
      ehi = ecm[n];
  }
  fin.close();
  cout << "\n Unconvoluted cross sections read at " << nlines + 1
       << " energies";
  cout << "\n                             ranging from " << uppercase
       << defaultfloat << setprecision(6) << elo << " to " << uppercase
       << defaultfloat << setprecision(6) << ehi << " eV.\n";

  // calculate second derivative for spline interpolation below
  vector<double> dderiv(nlines, 0.0);
  spline(nlines, ecm, xsec, dderiv);

  FELE fele = NULL;
  double fwhm = 0.0, ktpar, ktperp;
  switch (choice) {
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
  if (read_energy) {
    fenergy.open(filename);
    if (!fenergy.is_open()) {
      read_energy = 0;
      cout << "\n file " << filename << " not found!";
    } else { // count the number of energies given in the data file
      steps = 0;
      while (getline(fenergy, line))
        steps++;
      steps--;
      fenergy.close();
    }
  }
  if (!read_energy) {
    cout << "\n Give energy range (emin,emax,delta) .....................: ";
    cin >> emin >> emax >> edelta;
    steps = int((emax - emin) / edelta);
  }
  cout << "\n Convolved cross sections will be calculated at " << steps
       << " energies.\n";
  cout << "\n Give name of output file ................................: ";
  cin >> filenameout;
  cout << "\n Progress: ";
  fout.open(filenameout);
  fout << "      Erel           sigma           alpha                  FWHM\n";
  fout << "      (eV)           (cm^2)          (cm^3/s)               (eV)\n";

  if (read_energy) {
    fenergy.open(filename);
    if (!fenergy.is_open())
      cerr << "Error opening file";
  }

  for (int i = 0; i <= steps; i++) { // loop over energies
    if ((i % 100) == 0)
      cout << "." << flush;
    if (read_energy) {
      getline(fenergy, line);
      istringstream ss(line);
      ss >> eV;
    } else {
      eV = emin + i * edelta;
      if (emin < 0)
        eV = exp(log(10.0) * eV);
    }

    double fpar, fperp;
    switch (choice) {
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

    for (n = 1; n < nlines - 1; n++) {
      if ((elo < ecm[n]) && (ecm[n] < ehi)) {
        delta = 0.5 * (ecm[n + 1] - ecm[n - 1]);
        df = delta * fele(eV, ecm[n], ktpar, ktperp);
        sumdf += df;
        sumdfx += df * xsec[n];
      }
    }

    if (ecm[nlines - 1] <= ehi) {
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
    if ((tolerance > 0.0) && (fabs(sumdf - 1.0) > tolerance)) {
      // cubic spline interpolation

      sumdfx = splint(eV, nlines, ecm, xsec, dderiv);
    }

    if (fabs(sumdfx) < 1E-99)
      sumdfx = 0.0;
    double rate_coeff =
        sumdfx * sqrt(2 * eV / hydroconst::mec2_eV) * hydroconst::clight_cm_s;
    fout << setw(15) << uppercase << defaultfloat << setprecision(8) << eV
         << "   " << setw(15) << uppercase << defaultfloat << setprecision(8)
         << sumdfx << "   " << setw(15) << uppercase << defaultfloat
         << setprecision(8) << rate_coeff << "   " << setw(15) << uppercase
         << defaultfloat << setprecision(8) << fwhm << "\n";
  } // end for(i...)
  fout.close();
  if (read_energy)
    fenergy.close();
  cout << "\n\n";
}
