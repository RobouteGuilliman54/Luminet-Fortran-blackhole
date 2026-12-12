How to compile in a bash terminal (any fortran compiler should work):

nvfortran constants.f90 elliptic.f90 blackhole.f90 main.f90 -o main && ./main

Then you can run the simulation by running the executable Run_simulation.sh
