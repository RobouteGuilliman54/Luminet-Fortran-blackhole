How to compile in a bash terminal (any fortran compiler should work):

nvfortran constants.f90 elliptic.f90 blackhole.f90 main.f90 -o main && ./main

python3 make_image.py Data.out
