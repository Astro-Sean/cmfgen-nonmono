#!/bin/bash
# Build all CMFGEN executables (optimized), including cmf_flux.exe used by OBS.
# KEEP_EXE keeps the previous executables live while objects/libraries rebuild;
# production links publish via .tmp + mv. Fails immediately on a make error.
set -euo pipefail

cd "$(dirname "$0")"

# Serialize builds in this tree: two concurrent runs race object
# files and archive updates (ar reads a .o the other run is still
# writing or has just cleaned), which fails with "file truncated".
# flock is broken in this environment, so use a mkdir lock - mkdir
# is atomic on GPFS.  A lock older than 2h is treated as stale (the
# holder was killed) and reclaimed; waiting gives up after 1h.
LOCK_DIR=".build.lock.d"
waited=0
while ! mkdir "$LOCK_DIR" 2>/dev/null; do
    if find "$LOCK_DIR" -maxdepth 0 -mmin +120 | grep -q .; then
        rmdir "$LOCK_DIR" 2>/dev/null || true
        continue
    fi
    waited=$((waited + 15))
    if [[ $waited -ge 3600 ]]; then
        echo "ERROR: build lock $LOCK_DIR held longer than 3600s" >&2
        exit 1
    fi
    echo "build.sh: waiting for build lock $LOCK_DIR" >&2
    sleep 15
done
trap 'rmdir "$LOCK_DIR" 2>/dev/null; rm -f exe/*.tmp' EXIT

# Start every build with a clean tree root: drop manual redirect
# leftovers (build_*.out/.err/.log), Fortran unit dumps (fort.*),
# TIMING, stray objects/modules and core dumps that collect here.
# Real outputs live under exe/, lib/, mod/ and the test work dirs.
rm -f build_*.out build_*.err build_*.log fort.* TIMING ./*.mod ./*.o core core.*

# Makefiles never create the output dirs; a fresh clone fails without them.
mkdir -p mod lib exe mod_dbg lib_dbg exe_dbg

# Link-time MKL must match the runtime the job scripts pin: the
# run_cmfgen_*.slurm templates set LD_LIBRARY_PATH to the oneapi 2024.0
# MKL libdir on the compute node.  The site module stack leaks mkl/2026.2
# paths into LIBRARY_PATH even under `module load mkl/2024.0`, so bare
# -lmkl_* resolves soname .so.3 that the job env cannot provide
# (batch.sh exits 127 after a few seconds).  Prepending the pinned
# libdir makes the link pick .so.2 regardless of the ambient module set.
# Keep this path in step with the slurm templates.
JOB_MKL_LIB=/mpcdf/soft/RHEL_9/packages/x86_64/intel_oneapi/2024.0/mkl/2024.0/lib/intel64
export LIBRARY_PATH="${JOB_MKL_LIB}${LIBRARY_PATH:+:$LIBRARY_PATH}"

make -C cmfgen KEEP_EXE=1 clean
make -C cmfgen DEBUG=nodebug all

for exe in exe/cmfgen_dev.exe exe/cmf_flux.exe exe/obs_frame.exe exe/plt_steq.exe; do
    [[ -x "${exe}" ]] || { echo "ERROR: missing build product: ${exe}" >&2; exit 1; }
done

# Assert the linked mkl soname exists in the job-pinned libdir; catches
# drift in either direction before a submission dies on the node.
mkl_soname=$(readelf -d exe/cmfgen_dev.exe | grep -o 'libmkl_intel_lp64\.so\.[0-9]*' | head -1)
if [[ -n "$mkl_soname" && ! -e "$JOB_MKL_LIB/$mkl_soname" ]]; then
    echo "ERROR: cmfgen_dev.exe needs $mkl_soname, absent from $JOB_MKL_LIB" >&2
    exit 1
fi

# Compile-time verification: the JFNK solver/interface suites compile
# the production solver unchanged and exit non-zero on any failed
# check, so a broken solver fails the build like a compile error.
tests/f90/build_and_run.sh

# Parser/unit regression suite: each python/test_*.py compiles the
# production sources it exercises, so a parser or guard regression
# fails the build here rather than in a model run.
python3 unit_tests/run_all_tests.py

echo "Build succeeded."
