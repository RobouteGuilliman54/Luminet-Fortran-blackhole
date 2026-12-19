
How to compile in a bash terminal (any fortran compiler should work and it should be compiled in /src/):

nvfortran constants.f90 elliptic.f90 blackhole.f90 main.f90 -o main

Then you can run the simulation by running the executable Run_simulation located in /run/
