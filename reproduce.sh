#!/bin/sh
set -eu
cd "$(dirname "$0")/submission"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
echo 'no checking program for this problem'
echo 'Internal diagnostics for PC-1038, revised Version 3.0'
python3 -I -B -c 'import numpy,scipy,sys,sympy;print(sys.version.split()[0],numpy.__version__,scipy.__version__,sympy.__version__)'
for s in temporal.py words.py cyclic.py cut.py projected.py flux.py wilson.py tracecheck.py controls.py stopping.py recovery.py; do
    echo "$s"
    python3 -I -B "$s"
done
