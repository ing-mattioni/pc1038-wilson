#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -c 'import numpy,scipy,sympy,sys;print(sys.version.split()[0],numpy.__version__,scipy.__version__,sympy.__version__)'
for s in scores.py words.py colour.py kernel.py transfer.py midpoint.py; do
  echo "$s"; python3 -I -B "$s"
done
