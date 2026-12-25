#!/bin/bash
# Python environment of the project in .venv: data preparation, the Faiss baselines (the C++ program links the library of the
# faiss-cpu package), the model scripts and the figures.  Nothing is installed outside this folder.
#   bash scripts/setup/setup_env.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
if [ ! -x .venv/bin/pip ]; then python3 -m venv .venv; fi
.venv/bin/python -m pip install --quiet --upgrade pip
.venv/bin/python -m pip install --quiet "faiss-cpu==1.15.0" "numpy<2.3" h5py pyarrow scipy matplotlib
.venv/bin/python -c "
import faiss, h5py, matplotlib, numpy, pyarrow, scipy
print('faiss', faiss.__version__, ' numpy', numpy.__version__, ' h5py', h5py.__version__, ' pyarrow', pyarrow.__version__,
      ' scipy', scipy.__version__, ' matplotlib', matplotlib.__version__)"
