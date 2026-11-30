#!/usr/bin/env bash
# Rebuild SPECTRUM with -std=gnu17 (GCC 15 defaults to C23, which rejects K&R-style prototypes).
export PATH="$HOME/miniforge3/envs/paws/bin:$PATH"
export CFLAGS="-std=gnu17"
cd "$HOME/iSpec"
make spectrum CFLAGS="-O3 -m64 -std=gnu17" > /tmp/make2.log 2>&1
echo "exit=$?"
grep -E " error" /tmp/make2.log | head
ls -la ispec/synthesizer.so synthesizer/spectrum/spectrum
# Pre-compile iSpec's pyximport helpers and smoke-test the import
cd "$HOME"
python - <<'EOF'
import sys; sys.path.insert(0, "/home/" + __import__("os").environ["USER"] + "/iSpec")
import ispec, numpy as np
s = ispec.create_spectrum_structure(np.linspace(500, 501, 2000), np.ones(2000))
ispec.convolve_spectrum(s, 50000)
import ispec.synthesizer
print("ispec import + synthesizer OK")
EOF
