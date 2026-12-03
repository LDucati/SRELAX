#!/bin/bash

FORTRAN=gfortran

FLAGS="-I/usr/include  -Wall -fopenmp  -O3 -march=native -ffpe-trap=invalid,overflow,zero"

rm -f srelax.x 

# Install FFTW3 (e.g., on Debian, "apt install libfftw3-dev")

$FORTRAN  $FLAGS srelax.f90 -o srelax.x -lfftw3 
