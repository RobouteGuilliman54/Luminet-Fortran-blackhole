module constants
use iso_fortran_env, only: real32,real64,int32,int64
implicit none

integer,parameter :: rk32=real32,rk64=real64,ik32=int32,ik64=int64
real(rk64),parameter :: pi=4.0_rk64*atan(1.0_rk64)
real(rk64), parameter :: b_crit = 3.0_rk64*sqrt(3.0_rk64)

end module constants
