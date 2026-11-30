#!/usr/bin/env bash
# One-time setup of PAWS/iSpec on a Linux HPC cluster (e.g. Tufts HPC). Run on a login node:
#   bash setup_cluster.sh
# Installs Miniforge + a "paws" env in $HOME and builds iSpec v20230804 in $HOME/iSpec.
# Mirrors the WSL setup that was validated on 2026-11-04 (wsl/build_ispec2.sh).
set -euo pipefail

# Compilers: on Tufts HPC load a gcc module first if `gcc --version` is missing/ancient, e.g.
#   module avail gcc ; module load gcc/<version>
command -v gcc >/dev/null || { echo "gcc not found: run 'module load gcc' first"; exit 1; }
command -v gfortran >/dev/null || echo "warning: gfortran not found (only needed if you rebuild MOOG/WIDTH9)"

# 1. Miniforge + env
if [ ! -x "$HOME/miniforge3/bin/conda" ]; then
  curl -L -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
fi
CONDA="$HOME/miniforge3/bin/conda"
if [ ! -d "$HOME/miniforge3/envs/paws" ]; then
  "$CONDA" create -y -n paws -c conda-forge python=3.10 numpy=1.26 scipy=1.15 astropy=5.3 pandas=2.3 \
      cython=3.0 matplotlib statsmodels dill h5py pyvo lockfile
fi
export PATH="$HOME/miniforge3/envs/paws/bin:$PATH"
python -c "import lockfile" 2>/dev/null || pip install -q "lockfile>=0.12.2"   # iSpec requirement

# 2. iSpec (official tarball includes the input/ data that the GitHub repo lacks; ~1 GB)
if [ ! -d "$HOME/iSpec" ]; then
  cd "$HOME"
  curl -L -o iSpec_v20230804.tar.gz https://www.cfa.harvard.edu/~sblancoc/iSpec/iSpec_v20230804.tar.gz
  tar xzf iSpec_v20230804.tar.gz
  mv iSpec_v20230804 iSpec
fi

# 3. Build SPECTRUM. -std=gnu17 is needed on GCC >= 15 (C23 default) and harmless on older GCC.
cd "$HOME/iSpec"
export CFLAGS="-std=gnu17"
make spectrum CFLAGS="-O3 -m64 -std=gnu17" > "$HOME/ispec_build.log" 2>&1 || { tail -30 "$HOME/ispec_build.log"; exit 1; }

# 4. Smoke test (also pre-compiles iSpec's pyximport helpers)
python - <<'EOF'
import os, sys; sys.path.insert(0, os.path.expanduser("~/iSpec"))
import ispec, numpy as np
s = ispec.create_spectrum_structure(np.linspace(500, 501, 2000), np.ones(2000))
ispec.convolve_spectrum(s, 50000)
import ispec.synthesizer
print("ispec import + synthesizer OK")
EOF
file "$HOME/iSpec/synthesizer/atmos/bin.amd64/width9.exe"
echo "Setup done."
