#!/bin/bash
# SPDX-License-Identifier: MIT
# Run a single test case. Args: <hcin-file> <result-file>
# Writes "ok" or "FAILED (reason)" to result-file.

hcin=$(readlink -f "$1")
result_file="$2"
name=$(basename "$hcin" .hcin)
refdir=$(dirname "$hcin")
# Use an absolute logdir so the output checks below still resolve correctly
# after we cd into $srcdir (previously logdir was relative and the checks
# looked in the wrong directory, making every test report "missing").
logdir="$(pwd)/test"
srcdir=$(dirname "$(readlink -f "$0")")

mkdir -p "$logdir/$name"

# copy support files from the examples directory
for f in Ne2deconv.inp O2DN1.bdr Xe53DRtheo4.dat Ar4levelpop.oic; do
  [ -f "$refdir/$f" ] && cp "$refdir/$f" "$logdir/$name/"
done

# find and copy hydrocal binary.
# CTest passes the binary to use via HYDROCAL_BIN (set by CMakeLists.txt);
# the fallback list supports running the script standalone.
bp=""
if [ -n "${HYDROCAL_BIN:-}" ] && [ -f "$HYDROCAL_BIN" ]; then
  bp="$HYDROCAL_BIN"
else
  for b in "$srcdir/hydrocal.exe" "$srcdir/hydrocal" "$srcdir/build/hydrocal"; do
    [ -f "$b" ] && bp="$b" && break
  done
fi
if [ -z "$bp" ]; then
  echo "FAILED (hydrocal binary not found)" > "$result_file"
  exit 1
fi
cp -f "$bp" "$logdir/$name/hydrocal"

# Ds3p32DiracRR validates the DIR dipole cross section against its
# reference; the fully retarded default mode is too slow for Z=110 and
# would change the expected values.  Force the dipole path for this case.
case "$name" in
  Ds3p32DiracRR) export HYDROCAL_DIRAC_RETARDED=0 ;;
  *) unset HYDROCAL_DIRAC_RETARDED HYDROCAL_DIRAC_RETARDED_NUMERIC ;;
esac

# run hydrocal from the test directory
cd "$logdir/$name"
./hydrocal < "$hcin" > hydrocal.log 2>&1
rc=$?
cd "$srcdir"

if [ $rc -ne 0 -a $rc -ne 1 ]; then
  echo "FAILED (exit code $rc)" > "$result_file"
  exit 1
fi

case "$name" in
  S3soft)
    for out in S3soft.fn S3soft.fnl; do
      if [ ! -f "$logdir/$name/$out" ]; then
        echo "FAILED (missing $out)" > "$result_file"; exit 1
      fi
      grep -v '^#' "$logdir/$name/$out" > /tmp/s3soft_new_$$
      grep -v '^#' "$refdir/$out" > /tmp/s3soft_ref_$$
      diff -q /tmp/s3soft_new_$$ /tmp/s3soft_ref_$$ >/dev/null 2>&1
      rc=$?
      rm -f /tmp/s3soft_new_$$ /tmp/s3soft_ref_$$
      if [ $rc -ne 0 ]; then
        echo "FAILED ($out differs)" > "$result_file"; exit 1
      fi
    done
    echo "ok" > "$result_file"
    ;;
  U92RR)
    if [ ! -f "$logdir/$name/U92RR.crr" ]; then
      echo "FAILED (missing U92RR.crr)" > "$result_file"; exit 1
    fi
    grep -v '^#' "$logdir/$name/U92RR.crr" > "$logdir/$name/U92RR.crr.clean"
    grep -v '^#' "$refdir/U92RR.crr" > "$logdir/$name/U92RR.crr.ref"
    diff -q "$logdir/$name/U92RR.crr.clean" "$logdir/$name/U92RR.crr.ref" >/dev/null 2>&1
    rc=$?
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  CG|ThreeJ|SixJ|NineJ|OsciBB|OsciBC)
    case "$name" in
      CG)      outpat="Clebsch Gordan.*=";    ctx=("-B0" "-A0");;
      ThreeJ)  outpat="3-J Symbol.*=";        ctx=("-B1" "-A1");;
      SixJ)    outpat="6-J Symbol.*=";        ctx=("-B1" "-A1");;
      NineJ)   outpat="9-J Symbol.*=";        ctx=("-B1" "-A1");;
      OsciBB)  outpat="fBB =";                ctx=("-B0" "-A0");;
      OsciBC)  outpat="nfBC =";               ctx=("-B0" "-A0");;
    esac
    grep "${ctx[@]}" "$outpat" "$logdir/$name/hydrocal.log" | sed 's/[[:space:]]*$//' > /tmp/${name}_new_$$
    sed 's/[[:space:]]*$//' "$refdir/$name.ref" > /tmp/${name}_ref_$$
    if [ ! -s /tmp/${name}_new_$$ ]; then
      echo "FAILED (no output for '$outpat')" > "$result_file"
      rm -f /tmp/${name}_new_$$ /tmp/${name}_ref_$$
      exit 1
    fi
    diff -q /tmp/${name}_new_$$ /tmp/${name}_ref_$$ >/dev/null 2>&1
    rc=$?
    rm -f /tmp/${name}_new_$$ /tmp/${name}_ref_$$
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (result differs)" > "$result_file"
    fi
    ;;
  Hlifetimes)
    if [ ! -f "$logdir/$name/Hlifetimes.tau" ]; then
      echo "FAILED (missing Hlifetimes.tau)" > "$result_file"; exit 1
    fi
    # Compare data lines only: the header carries the revision counter and
    # a start date & time stamp, which change between runs (as in U92RR).
    grep -v '^#' "$logdir/$name/Hlifetimes.tau" > "$logdir/$name/Hlifetimes.tau.clean"
    grep -v '^#' "$refdir/Hlifetimes.tau" > "$logdir/$name/Hlifetimes.tau.ref"
    diff -q "$logdir/$name/Hlifetimes.tau.clean" "$logdir/$name/Hlifetimes.tau.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/Hlifetimes.tau.clean" "$logdir/$name/Hlifetimes.tau.ref"
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  U91DiracRates)
    if [ ! -f "$logdir/$name/U91DiracRates.dtr" ]; then
      echo "FAILED (missing U91DiracRates.dtr)" > "$result_file"; exit 1
    fi
    grep -v '^#' "$logdir/$name/U91DiracRates.dtr" > "$logdir/$name/U91DiracRates.dtr.clean"
    grep -v '^#' "$refdir/U91DiracRates.dtr" > "$logdir/$name/U91DiracRates.dtr.ref"
    diff -q "$logdir/$name/U91DiracRates.dtr.clean" "$logdir/$name/U91DiracRates.dtr.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/U91DiracRates.dtr.clean" "$logdir/$name/U91DiracRates.dtr.ref"
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  Ds3p32DiracRR)
    if [ ! -f "$logdir/$name/Ds3p32DiracRR.sig" ]; then
      echo "FAILED (missing Ds3p32DiracRR.sig)" > "$result_file"; exit 1
    fi
    # Compare data lines only: the header carries the revision counter and
    # a start date & time stamp, which change between runs (as in U92RR).
    grep -v '^#' "$logdir/$name/Ds3p32DiracRR.sig" > "$logdir/$name/Ds3p32DiracRR.sig.clean"
    grep -v '^#' "$refdir/Ds3p32DiracRR.sig" > "$logdir/$name/Ds3p32DiracRR.sig.ref"
    diff -q "$logdir/$name/Ds3p32DiracRR.sig.clean" "$logdir/$name/Ds3p32DiracRR.sig.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/Ds3p32DiracRR.sig.clean" "$logdir/$name/Ds3p32DiracRR.sig.ref"
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  O2cooler)
    if [ ! -f "$logdir/$name/O2DN11.mcr" ]; then
      echo "FAILED (missing O2DN11.mcr)" > "$result_file"; exit 1
    fi
    lines=$(wc -l < "$logdir/$name/O2DN11.mcr")
    if [ $lines -lt 50 ]; then
      echo "FAILED (too short: $lines lines)" > "$result_file"
    else
      echo "ok ($lines lines)" > "$result_file"
    fi
    ;;
  Xe53lorentz)
    if [ ! -f "$logdir/$name/Xe53lorentz.cdr" ]; then
      echo "FAILED (missing Xe53lorentz.cdr)" > "$result_file"; exit 1
    fi
    grep -v '^#' "$logdir/$name/Xe53lorentz.cdr" > "$logdir/$name/Xe53lorentz.cdr.clean"
    grep -v '^#' "$refdir/Xe53lorentz.cdr" > "$logdir/$name/Xe53lorentz.cdr.ref"
    diff -q "$logdir/$name/Xe53lorentz.cdr.clean" "$logdir/$name/Xe53lorentz.cdr.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/Xe53lorentz.cdr.clean" "$logdir/$name/Xe53lorentz.cdr.ref"
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  Pb82RRphotons)
    for out in Pb82RRphotons.RRlines Pb82RRphotons.dat; do
      if [ ! -f "$logdir/$name/$out" ]; then
        echo "FAILED (missing $out)" > "$result_file"; exit 1
      fi
      grep -v '^#' "$logdir/$name/$out" > /tmp/pb82rr_new_$$
      grep -v '^#' "$refdir/$out" > /tmp/pb82rr_ref_$$
      diff -q /tmp/pb82rr_new_$$ /tmp/pb82rr_ref_$$ >/dev/null 2>&1
      rc=$?
      rm -f /tmp/pb82rr_new_$$ /tmp/pb82rr_ref_$$
      if [ $rc -ne 0 ]; then
        echo "FAILED ($out differs)" > "$result_file"; exit 1
      fi
    done
    echo "ok" > "$result_file"
    ;;
  Ne2deconv)
    if [ ! -f "$logdir/$name/Ne2deconv.dcv" ]; then
      echo "FAILED (missing Ne2deconv.dcv)" > "$result_file"; exit 1
    fi
    # The deconvolution is a fixed-point iteration; its result is
    # reproducible across compilers/machines to ~1e-3 relative, except:
    #  - data line 1 (Ecm=0): the zero-energy boundary point is ill-posed
    #    for the iteration (a slow mode with spectral radius ~1) and its
    #    value is machine-dependent, so it is not compared;
    #  - the error columns: they accumulate per iteration and therefore
    #    depend on the iteration count (the program itself notes that the
    #    errors are only indicative), so they are not compared.
    # Compared: column 1 (Ecm) and column 2 (alpha_deconv) of lines 2..N,
    # relative tolerance 1e-3 with an absolute floor of 1e-12 (values at
    # the ~1e-15 numerical noise level are compared on the absolute scale).
    grep -v '^#' "$logdir/$name/Ne2deconv.dcv" > "$logdir/$name/Ne2deconv.dcv.clean"
    grep -v '^#' "$refdir/Ne2deconv.dcv" > "$logdir/$name/Ne2deconv.dcv.ref"
    if awk -F'[, ]+' -v tol=1e-3 -v floor=1e-12 '
        FNR == 1 { file++ }
        file == 1 {
          if (FNR > 1) { m++; rn[m] = NF; r1[m] = $1; r2[m] = $2 }
          next
        }
        FNR > 1 {
          k++
          if (k > m) { print "more data lines than in reference" > "/dev/stderr"; bad = 1; exit }
          if (NF != rn[k]) { print "column count differs at line " k > "/dev/stderr"; bad = 1; exit }
          d = $1 - r1[k]; if (d < 0) d = -d
          if (d > tol * r1[k]) { print "Ecm differs at line " k ": " $1 " vs " r1[k] > "/dev/stderr"; bad = 1; exit }
          v = $2; r = r2[k]
          d = v - r; if (d < 0) d = -d
          s = r; if (s < 0) s = -s; if (s < floor) s = floor
          if (d / s > tol) { print "alpha differs at line " k ": " v " vs " r > "/dev/stderr"; bad = 1; exit }
        }
        END { if (!bad && k != m) { print "line count differs: " k + 0 " vs " m > "/dev/stderr"; bad = 1 } exit bad }
      ' "$logdir/$name/Ne2deconv.dcv.ref" "$logdir/$name/Ne2deconv.dcv.clean" 2>"$logdir/$name/Ne2deconv.diff"; then
      echo "ok" > "$result_file"
    else
      cat "$logdir/$name/Ne2deconv.diff"
      echo "FAILED (data differs beyond tolerance)" > "$result_file"
    fi
    rm -f "$logdir/$name/Ne2deconv.dcv.clean" "$logdir/$name/Ne2deconv.dcv.ref" "$logdir/$name/Ne2deconv.diff"
    ;;
  CNplus)
    if [ ! -f "$logdir/$name/CNplus.fcf" ]; then
      echo "FAILED (missing CNplus.fcf)" > "$result_file"; exit 1
    fi
    grep -v '^#' "$logdir/$name/CNplus.fcf" > "$logdir/$name/CNplus.fcf.clean"
    grep -v '^#' "$refdir/CNplus.fcf" > "$logdir/$name/CNplus.fcf.ref"
    diff -q "$logdir/$name/CNplus.fcf.clean" "$logdir/$name/CNplus.fcf.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/CNplus.fcf.clean" "$logdir/$name/CNplus.fcf.ref"
    if [ $rc -eq 0 ]; then echo "ok" > "$result_file"
    else echo "FAILED (data differs)" > "$result_file"
    fi
    ;;
  Ar4levelpop)
    out=Ar4levelpopT0.pop
    if [ ! -f "$logdir/$name/$out" ]; then
      echo "FAILED (missing $out)" > "$result_file"; exit 1
    fi
    grep -v '^#' "$logdir/$name/$out" > "$logdir/$name/$out.clean"
    grep -v '^#' "$refdir/$out" > "$logdir/$name/$out.ref"
    diff -q "$logdir/$name/$out.clean" "$logdir/$name/$out.ref" >/dev/null 2>&1
    rc=$?
    rm -f "$logdir/$name/$out.clean" "$logdir/$name/$out.ref"
    if [ $rc -ne 0 ]; then
      echo "FAILED ($out differs)" > "$result_file"; exit 1
    fi
    echo "ok" > "$result_file"
    ;;
  *)
    echo "FAILED (unknown test)" > "$result_file"
    ;;
esac

# The success branches above fall through to here, so translate the verdict
# written to the result file into the exit status.  Without this every test
# reported success to CTest regardless of whether the numbers matched.
if grep -q '^FAILED' "$result_file"; then
  exit 1
fi
exit 0
