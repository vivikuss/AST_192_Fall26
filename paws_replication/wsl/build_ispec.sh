#!/usr/bin/env bash
# Build iSpec (SPECTRUM synthesizer + Cython helpers) inside WSL Ubuntu.
set -u
export PATH="$HOME/miniforge3/envs/paws/bin:$PATH"
if [ ! -d "$HOME/iSpec" ]; then
  cp -r /mnt/c/Users/blaze/ispec_win/iSpec_v20230804 "$HOME/iSpec"
fi
cd "$HOME/iSpec"
rm -f synthesizer/*.pyd synthesizer/synthesizer.c ispec/synthesizer.so
rm -rf synthesizer/build
make clean > /tmp/make.log 2>&1
make spectrum >> /tmp/make.log 2>&1
echo "make spectrum exit=$?"
grep -iE ' error|Error [0-9]' /tmp/make.log | head
ls -la ispec/synthesizer.so synthesizer/spectrum/spectrum
echo "--- WIDTH9"
file synthesizer/atmos/bin.amd64/width9.exe
ldd synthesizer/atmos/bin.amd64/width9.exe
