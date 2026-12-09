#!/bin/bash
# TURB: stage 0 spins up for tspin, stage 1 continues from its final state (recal -> restart.dat) and
# writes nsample outputs every tsample: build/data/Q00000.vtr (end of the spin-up) ... Q<nsample>.vtr.
# Initial state: init.dat (python3 make_init.py RST) if present, else a gas at rest.
set -e
cd "$(dirname "$0")"
trap 'sed -i "s/stage   = 1/stage   = 0/" mod_globals.f90' EXIT
mkdir -p build/data
rm -f build/restart.dat
[ -f init.dat ] && ln -sf ../init.dat ../init.dat.txt build/
for s in 0 1; do
  sed -i "s/stage   = [01]/stage   = $s/" mod_globals.f90
  cmake -B build && cmake --build build -j
  (cd build && mpirun -n 2 ./a.out)
  cp build/recal/Q00001.dat build/restart.dat
done
