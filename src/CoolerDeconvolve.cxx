/**
 * @file CoolerDeconvolve.cxx
 *
 * @brief Toroid deconvolution of experimental merged-beams rate coefficients
 *
 * Implements algorithm of Lampert et al., Phys. Rev. A 53, 1413–1423 (1996);
 * https://doi.org/10.1103/PhysRevA.53.1413
 *
 * @author Stefan Schippers
 * @verbatim
// SPDX-License-Identifier: MIT
 @endverbatim
 *
 */
#include "Cooler.h"
#include "RRDRxsec.h"
#include "hydroconst.h"
#include "hydromath.h"
#include "kinema.h"
#include "readxsec.h"
#include "buildinfo.h"
#include <chrono> // clocks and time
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "stdin_guard.h"

using namespace std;

/////////////////////////////////////////////////////////////////////////////////////////////////
/**
 * @brief center-of-mass in the cooler from nominal center-of-mass energy
 *
 * @param Ecm on entry: nominal center-of-mass energy, on exit center-of-mass
 * energy accounting for deflection angle in cooler
 * @param z position in the cooler in cm (z=0 in the center of the cooler)
 * @param cooler the electron cooler in use
 * @param cooling_energy cooling energy in eV
 * @param ion_mass ion mass in u
 *
 * @return true if there is overlap with the ion beam
 * @return false if there is no overlap with the ion beam
 */
bool EcmCooler(double &Ecm, double z, COOLER cooler, double cooling_energy, double ion_mass)
  {
  double theta, y;
  cooler.BeamAngle(z, theta, y);
  if (y > cooler.BeamRadius())
    {
    return false; // idicates that there is no overlap
    }
  else
    {
    double Esc = EscFromEcm(Ecm, cooling_energy, ion_mass, 1.0);
    if (cooler.DriftTubeScanFlag())
      {
      // drift-tube scan: the electron energy varies along the cooler axis;
      // the local energy follows the same convention as COOLER::BeamDensity
      // (cathode voltage plus the position-dependent drift-tube voltage)
      cooler.SetLaboratoryEnergy(Esc);
      Esc = EscFromElab(cooler.CathodeVoltage() + cooler.CalcDriftTubeVoltage(z), cooler.ElectronCurrent(),
                        cooler.TubeBeamRatio());
      }
    Ecm = EcmFromEsc(Esc, cooling_energy, ion_mass, cos(theta));
    return true;
    }
  }

/////////////////////////////////////////////////////////////////////////////////////////////////
/**
 * @brief Toroid deconvolution of experimental merged-beams rate coefficients
 *
 * see A. Lampert et al., Phys. Rev. A 53, 1413 (1996)
 * (doi: 10.1103/PhysRevA.53.1413)
 */
void CoolerDeconvolve(void)
  {
  // ****************************** read data
  // *******************************************
  string filename;
  cout << endl
       << " **** Cooler deconvolution of experimental merged-beams rate "
          "coefficients ****"
       << endl;
  int storage_ring_id = COOLER::SelectStorageRing(); // see Cooler.h
  COOLER cooler(storage_ring_id, false);             // see Cooler.h
  double max_overlap_length = cooler.MaxOverlapLength();
  double nominal_overlap_length = cooler.NominalOverlapLength();
  double cooling_energy = cooler.CoolingEnergy();
  cout << endl;
  cout << endl << " The deconvolution requires an input file with experimental data.";
  cout << endl
       << " Each line must contain (separated by spaces) <Ecm (eV)> <alpha "
          "(cm3/s)> <error (cm3/s)>.";
  cout << endl
       << " The data are assumed to have been sorted in ascending order of the "
          "energies.";
  cout << endl << " Give the filename of input file ...........................: ";
  cin >> filename;
  fstream fin;
  vector<double> ecm, alpha_0, error_0;
  double dEcm_min = 1E9;
  int npts = 0;
  fin.open(filename, fstream::in);
  while (!fin.fail() && !fin.eof())
    {
    double val1, val2, val3;
    if (!(fin >> val1 >> val2 >> val3))
      break; // stop on failed extraction (e.g. trailing newline / EOF)
    ecm.push_back(val1);
    alpha_0.push_back(val2);
    error_0.push_back(val3);
    if (npts > 0)
      {
      if (ecm[npts] <= ecm[npts - 1])
        {
        cout << endl
             << "ERROR: Energies are not in ascending order: " << ecm[npts - 1] << "  " << ecm[npts] << endl
             << endl;
        exit(0);
        }
      double dEcm = ecm[npts] - ecm[npts - 1];
      if (dEcm < dEcm_min)
        dEcm_min = dEcm;
      }
    npts++;
    }
  fin.close();
  cout << endl << " " << npts << " data points read from file " << filename << "." << endl;
  cout << endl
       << " The nominal overlap length should be the same as the one used for "
          "generating these data.";
  cout << endl << " Currently it is set to a value of " << nominal_overlap_length << " cm.";
  cout << endl << " Do you need to change this value? (y/n) ...................: ";
  char answer;
  cin >> answer;
  if ((answer == 'y') || (answer == 'Y'))
    {
    cout << endl << " Give new value for nominal overlap length (cm) ...............: ";
    cin >> nominal_overlap_length;
    cooler.SetNominalOverlapLength(nominal_overlap_length);
    }
  double ion_mass;
  cout << endl << " Give ion mass in u ........................................: ";
  cin >> ion_mass;
  cout << endl;
  double dz;
  cout << endl << " The integration length along the cooler axis in maximally " << max_overlap_length << " cm.";
  cout << endl << " Give step size in electron cooler (cm) ....................: ";
  cin >> dz;
  cout << endl << " Run the iterative cross-check of the direct solution? (y/n): ";
  char answer_check;
  cin >> answer_check;
  bool do_check = ((answer_check == 'y') || (answer_check == 'Y'));
  // iteration parameters (only needed for the iterative cross-check or
  // the singular-matrix fallback; the defaults are used for the latter)
  double eps = 1e-6;
  int maxiter = 2000;
  if (do_check)
    {
    cout << endl << " Give relative accuracy goal ...............................: ";
    cin >> eps;
    cout << endl << " Give maximum number of iterations..........................: ";
    cin >> maxiter;
    }
  cout << endl << endl;

  // ****************************** setup iteration
  // **************************************
  // error_0[n] holds the standard deviation sigma_0 of the input data;
  // the propagated uncertainty is computed exactly afterwards (see the
  // uncertainty-propagation block below), not inside the iteration.
  vector<double> alpha_old, alpha_new;
  alpha_old.resize(npts);
  alpha_new.resize(npts);

  for (int n = 0; n < npts; n++)
    {
    alpha_new[n] = alpha_0[n];
    }
  int iteration_counter = 0;
  double max_rel_diff = 1;

  // The direct solve (below) is the primary solution; the Lampert Picard
  // iteration is performed only when requested as a cross-check, or
  // automatically as the fallback if the response matrix is singular
  // (the singularity is known after the matrix solve below).

  // ****************************** uncertainty propagation
  // **************************************
  // The deconvolution is a linear problem. With the cooler-response
  // operator M,
  //   (M alpha)[n] = (dz/overlap_n) * sum_zz alpha(ecm_cooler(n, zz)),
  // the fixed point of the iteration above solves
  //   M alpha* = lr2 * alpha_0,   lr2[n] = 0.5*nominal_overlap/overlap_n,
  // i.e. alpha* = S * alpha_0 with S = M^-1 * diag(lr2). For input data
  // with (independent) standard deviations sigma_0 the propagated
  // uncertainty is then exactly
  //   sigma[n] = sqrt( sum_k S[n,k]^2 * sigma_0[k]^2 ).
  // (The former per-iteration error accumulation was not a valid
  // uncertainty: it depended on the iteration count.)
  vector<double> overlap_len(npts, 0.0);
  vector<double> M(npts * npts, 0.0);
  for (int n = 0; n < npts; n++)
    {
    for (double zz = 0; zz <= 0.5 * max_overlap_length; zz += dz)
      {
      int nz = 0;
      double ecm_cooler = ecm[n];
      if (EcmCooler(ecm_cooler, zz, cooler, cooling_energy, ion_mass))
        {
        overlap_len[n] += dz;
        if (fabs(ecm_cooler - ecm[n]) < 0.1 * dEcm_min)
          {
          nz = n; // energy did not change significantly
          }
        else
          {
          // search for index of new energy
          for (nz = 0; nz < npts; nz++)
            if (ecm[nz] > ecm_cooler)
              break;
          if (nz == npts)
            nz = npts - 1; // if break has not occurred
          }
        // kernel weights: one unit per zz step; the row is normalized with
        // dz/overlap_len below, reproducing the iteration kernel
        // (dz/overlap) * sum_zz alpha
        if ((nz == 0) || (nz == (npts - 1)) || (fabs(ecm_cooler - ecm[n]) < 0.1 * dEcm_min))
          {
          M[n * npts + nz] += 1.0;
          }
        else
          {
          double r = (ecm_cooler - ecm[nz - 1]) / (ecm[nz] - ecm[nz - 1]);
          M[n * npts + nz - 1] += 1.0 - r;
          M[n * npts + nz] += r;
          }
        }
      }
    if (overlap_len[n] > 0.0)
      {
      double lr1 = dz / overlap_len[n];
      for (int k = 0; k < npts; k++)
        M[n * npts + k] *= lr1;
      }
    }

  // solve M X = I (Gauss-Jordan elimination with partial pivoting)
  vector<double> X(npts * npts, 0.0);
  for (int n = 0; n < npts; n++)
    X[n * npts + n] = 1.0;
  bool singular = false;
  for (int col = 0; col < npts && !singular; col++)
    {
    int piv = col;
    for (int r = col + 1; r < npts; r++)
      if (fabs(M[r * npts + col]) > fabs(M[piv * npts + col]))
        piv = r;
    if (fabs(M[piv * npts + col]) < 1e-30)
      {
      singular = true;
      break;
      }
    if (piv != col)
      for (int k = 0; k < npts; k++)
        {
        double t = M[piv * npts + k];
        M[piv * npts + k] = M[col * npts + k];
        M[col * npts + k] = t;
        t = X[piv * npts + k];
        X[piv * npts + k] = X[col * npts + k];
        X[col * npts + k] = t;
        }
    double d = M[col * npts + col];
    for (int k = col; k < npts; k++)
      {
      M[col * npts + k] /= d;
      X[col * npts + k] /= d;
      }
    for (int r = 0; r < npts; r++)
      {
      if (r == col)
        continue;
      double f = M[r * npts + col];
      if (f == 0.0)
        continue;
      for (int k = col; k < npts; k++)
        {
        M[r * npts + k] -= f * M[col * npts + k];
        X[r * npts + k] -= f * X[col * npts + k];
        }
      }
    }

  // ****************************** perform iteration (if needed)
  // **************************************
  if (singular || do_check)
    {
    if (singular && !do_check)
      cout << " (iterative fallback with default accuracy goal " << eps << " and max. no. of iterations " << maxiter
           << ")" << endl;
    cout << " current iteration:";
    while (max_rel_diff > eps)
      {
      iteration_counter++;
      max_rel_diff = 0.0;
      alpha_old = alpha_new;
      for (int n = 0; n < npts; n++)
        {
        double alpha_cooler = 0.0, overlap_length = 0.0;
        for (double zz = 0; zz <= 0.5 * max_overlap_length; zz += dz)
          {
          // integrate along cooler axis
          int nz = 0;
          double ecm_cooler = ecm[n];
          if (EcmCooler(ecm_cooler, zz, cooler, cooling_energy, ion_mass))
            {
            overlap_length += dz;
            if (fabs(ecm_cooler - ecm[n]) < 0.1 * dEcm_min)
              {
              // energy did not change significantly
              nz = n;
              alpha_cooler += alpha_old[nz];
              }
            else
              {
              // search for index of new energy
              for (nz = 0; nz < npts; nz++)
                if (ecm[nz] > ecm_cooler)
                  break;
              if (nz == npts)
                nz = npts - 1; // if break has not occurred
              if ((nz == 0) || (nz == (npts - 1)))
                {
                alpha_cooler += alpha_old[nz];
                }
              else
                {
                // interpolate alpha(ecm_z)
                double r = (ecm_cooler - ecm[nz - 1]) / (ecm[nz] - ecm[nz - 1]);
                alpha_cooler += alpha_old[nz - 1] * (1.0 - r) + r * alpha_old[nz];
                }
              } // end else if ( fabs(ecm_cooler ...)...)
            } // end if (ECMCooler(...))
          } // end for (zz...)
        double length_ratio1 = dz / overlap_length;
        alpha_cooler *= length_ratio1;
        double length_ratio2 = 0.5 * nominal_overlap_length / overlap_length;
        alpha_new[n] = alpha_old[n] - alpha_cooler + alpha_0[n] * length_ratio2;
        double rel_diff = fabs(alpha_old[n]) > 0.0 ? fabs(1.0 - fabs(alpha_new[n] / alpha_old[n])) : 0.0;
        if (rel_diff > max_rel_diff)
          max_rel_diff = rel_diff; // disregard end points
        } // end for (int n...)
      cout << "    " << iteration_counter << " (" << max_rel_diff << ")";
      cout.flush();
      if (iteration_counter >= maxiter)
        {
        cout << endl
             << endl
             << " ATTENTION: Max number of iterations (" << maxiter
             << ") exceeded; the iteration has not converged to the "
                "desired accuracy."
             << endl;
        break;
        }
      } // end while (max_rel_dif>eps)
    } // end if (singular || do_check)

  // direct-solve solution: alpha_sol = M^-1 (lr2 * alpha_0), i.e. the
  // exact fixed point of the Lampert iteration, obtained without
  // iterating. This is robust also when the iteration converges slowly
  // or stagnates (response matrix with a nearly vanishing eigenvalue);
  // the iteration (above) serves as a cross-check or, for a singular
  // matrix, as the fallback solution.
  vector<double> alpha_sol = alpha_new;
  double iter_discrepancy = 0.0;
  if (!singular)
    {
    for (int n = 0; n < npts; n++)
      {
      double sum = 0.0;
      for (int k = 0; k < npts; k++)
        sum += X[n * npts + k] * (0.5 * nominal_overlap_length / overlap_len[k]) * alpha_0[k];
      alpha_sol[n] = sum;
      if (do_check && fabs(sum) > 1e-300 && fabs(sum - alpha_new[n]) / fabs(sum) > iter_discrepancy)
        iter_discrepancy = fabs(sum - alpha_new[n]) / fabs(sum);
      }
    }

  if (getenv("HYDROCAL_DECONV_DEBUG"))
    {
    cout << "\n DEBUG overlap tracking (half-cooler):" << endl;
    cout << "   n      Ecm(eV)   overlap_half(cm)  full(cm)  L_nom/(2*half)  deconv/orig" << endl;
    for (int n = 0; n < npts; n++)
      {
      double full = 2.0 * overlap_len[n];
      double fac = (full > 0) ? nominal_overlap_length / full : -1.0;
      if (ecm[n] > 20.0 && ecm[n] < 26.5)
        cout << " " << setw(4) << n << "  " << setw(9) << ecm[n] << "   " << setw(10) << overlap_len[n] << "     "
             << setw(7) << full << "      " << setw(8) << fac << "        "
             << (alpha_0[n] != 0 ? alpha_sol[n] / alpha_0[n] : -1) << endl;
      }
    cout << " nominal_overlap_length = " << nominal_overlap_length << " cm, beam radius = " << cooler.BeamRadius()
         << " cm" << endl;
    }

  vector<double> err_deconv(npts, -1.0);
  if (!singular)
    {
    for (int n = 0; n < npts; n++)
      {
      double lr2 = 0.5 * nominal_overlap_length / overlap_len[n];
      double sum = 0.0;
      for (int k = 0; k < npts; k++)
        {
        double s = X[n * npts + k] * lr2;
        sum += s * s * error_0[k] * error_0[k];
        }
      err_deconv[n] = sqrt(sum);
      }
    }
  else
    {
    cout << "\n WARNING: the cooler-response matrix is singular; the "
            "deconvolution is not uniquely determined, the solution "
            "falls back to the iterative result, and no uncertainties "
            "are written."
         << endl;
    }

  // check that the convolution of the deconvolved rate coefficient yields
  // again the input rate coefficient
  vector<double> deviation(npts, -1.0);
  for (int n = 0; n < npts; n++)
    {
    double alpha_cooler = 0.0;
    for (double zz = 0; zz <= 0.5 * max_overlap_length; zz += dz)
      {
      // integrate along cooler axis
      int nz = 0;
      double ecm_cooler = ecm[n];
      if (EcmCooler(ecm_cooler, zz, cooler, cooling_energy, ion_mass))
        {
        if (fabs(ecm_cooler - ecm[n]) < 0.1 * dEcm_min)
          {
          // energy did not change significantly
          nz = n;
          alpha_cooler += alpha_sol[nz];
          }
        else
          {
          // search for index of new energy
          for (nz = 0; nz < npts; nz++)
            if (ecm[nz] > ecm_cooler)
              break;
          if (nz == npts)
            nz = npts - 1; // if break has not occurred
          if ((nz == 0) || (nz == (npts - 1)))
            {
            alpha_cooler += alpha_sol[nz];
            }
          else
            {
            // interpolate alpha(ecm_z)
            double r = (ecm_cooler - ecm[nz - 1]) / (ecm[nz] - ecm[nz - 1]);
            alpha_cooler += alpha_sol[nz - 1] * (1.0 - r) + r * alpha_sol[nz];
            }
          } // end else if ( fabs(ecm_cooler ...)...)
        } // end if (ECMCooler(...))
      } // end for (zz...)
    double length_ratio = 2.0 * dz / nominal_overlap_length; // factor 2 because we step only
                                                             // through one half of the cooler
    alpha_old[n] = alpha_cooler * length_ratio;
    // relative deviation between test and original (defined also for
    // negative original values); absolute deviation if the original is 0
    deviation[n] = (alpha_0[n] == 0.0) ? fabs(alpha_old[n]) : fabs(1.0 - alpha_old[n] / alpha_0[n]);
    } // end for (int n...)

  // ****************************** output of results
  // **************************************

  fstream fout;
  string outfilename = filename;
  size_t dotpos = outfilename.rfind('.');
  if (dotpos != string::npos)
    outfilename.erase(dotpos + 1,
                      outfilename.length() - dotpos); // truncate extension
  else
    outfilename.append("."); // no extension present: append separator
  outfilename.append("dcv");
  fout.open(outfilename, fstream::out);
  auto fnum = [](double v)
  {
    ostringstream s;
    s << v;
    return s.str();
  };
  vector<outputheader::line_t> meta;
  meta.push_back({"input filename", filename});
  meta.push_back({"number of data sets", to_string(npts)});
  cooler.Print(meta);
  meta.push_back({"cooling energy (eV)", fnum(cooling_energy)});
  meta.push_back({"ion mass (u)", fnum(ion_mass)});
  meta.push_back({"min Ecm step size (cm)", fnum(dEcm_min)});
  meta.push_back({"integr. step size (cm)", fnum(dz)});
  meta.push_back({"solution", singular ? "Picard iteration (cooler-response matrix "
                                         "singular; iterative fallback)"
                                       : "direct solve of M alpha = lr2 * alpha_0 (exact "
                                         "fixed point of the Lampert iteration)"});
  if (iteration_counter > 0)
    {
    meta.push_back({"accuracy goal", fnum(eps)});
    meta.push_back({"number of iterations", to_string(iteration_counter)});
    meta.push_back({"max no. of iterations", to_string(maxiter)});
    if (!singular)
      meta.push_back({"iter. cross-check dev.", fnum(iter_discrepancy)});
    }
  else
    {
    meta.push_back({"iter. cross-check", "not run (direct solve only)"});
    }
  meta.push_back({"uncertainty propagation", "exact covariance, sigma[n] = sqrt(sum_k S[n,k]^2 "
                                             "sigma_0[k]^2) with S = M^-1 diag(lr2)"});
  if (iteration_counter >= maxiter)
    {
    meta.push_back({"note", singular ? "max number of iterations exceeded, iteration "
                                       "has not converged to the desired accuracy"
                                     : "iterative cross-check did not converge within "
                                       "maxiter; solution taken from the direct solve"});
    }
  outputheader::write(fout,
                      "Cooler deconvolution of rate-coefficient data from an electron-ion "
                      "merged-beams experiment",
                      outfilename, meta);
  fout << "### CM energy (eV) [1]   alpha_deconv (cm3/s) [2]   error_deconv "
          "(cm3/s) [3]   alpha_orig (cm3/s) [4]   "
          "error_orig (cm3/s) [5]   alpha_test (cm3/s) [6]   "
          "|1-alpha_test/alpha_orig| [7]"
       << endl;
  fout << "###-----------------------------------------------------------------"
          "----------------------------------------"
          "--------------------------------------------------------------------"
       << endl;
  for (int n = 0; n < npts; n++)
    {
    fout << ecm[n] << ", " << alpha_sol[n] << ", " << err_deconv[n] << ", " << alpha_0[n] << ", " << error_0[n] << ", "
         << alpha_old[n] << ", " << deviation[n] << endl;
    }
  fout.close();
  cout << endl << endl << "Results written to file " << outfilename << endl << endl;
  }
