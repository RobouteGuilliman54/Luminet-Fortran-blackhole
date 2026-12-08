module elliptic
use constants
implicit none

contains

! Carlson's symmetric integral R_F(x,y,z) by the duplication theorem.
pure function carlson_rf(x,y,z) result(rf)
real(rk64),intent(in) :: x,y,z
real(rk64) :: rf
real(rk64) :: xt,yt,zt
real(rk64) :: sx,sy,sz
real(rk64) :: lam,ave,dx,dy,dz,e2,e3
integer :: it

xt=x
yt=y
zt=z

ave=(xt+yt+zt)/3.0_rk64

dx=0.0_rk64
dy=0.0_rk64
dz=0.0_rk64

do it=1,1000
sx=sqrt(xt)
sy=sqrt(yt)
sz=sqrt(zt)
lam=sx*(sy+sz)+sy*sz
xt=0.25_rk64*(xt+lam)
yt=0.25_rk64*(yt+lam)
zt=0.25_rk64*(zt+lam)
ave=(xt+yt+zt)/3.0_rk64
dx=(ave-xt)/ave
dy=(ave-yt)/ave
dz=(ave-zt)/ave
if (max(abs(dx),abs(dy),abs(dz)) < 2.5e-3_rk64) exit
end do
e2=dx*dy-dz*dz
e3=dx*dy*dz
rf=(1.0_rk64+(e2/24.0_rk64-0.1_rk64-3.0_rk64*e3/44.0_rk64)*e2+e3/14.0_rk64)/sqrt(ave)
end function carlson_rf

! Incomplete elliptic integral of the first kind F(phi | k), 0 <= phi <= pi/2.
pure function ellip_f(phi,mc) result(f)
real(rk64),intent(in) :: phi,mc
real(rk64) :: f,s,c

s=sin(phi)
c=cos(phi)
f=s*carlson_rf(c*c,c*c+mc*s*s,1.0_rk64)

end function ellip_f

! Complete elliptic integral K(k).
pure function ellip_k(mc) result(k)
real(rk64),intent(in) :: mc
real(rk64) :: k

k=carlson_rf(0.0_rk64,mc,1.0_rk64)

end function ellip_k

! F(phi and k) for 0 <= phi <= pi, given t = tan(phi/2) >= 0.
pure function ellip_f_tan(t,mc) result(f)
real(rk64),intent(in) :: t,mc
real(rk64) :: f

if (t<=1.0_rk64) then
f=ellip_f(2.0_rk64*atan(t),mc)
else
f=2.0_rk64*ellip_k(mc)-ellip_f(2.0_rk64*atan(1.0_rk64/t),mc)
end if

end function ellip_f_tan

! Jacobi elliptic functions sn(u|k), cn(u|k), dn(u|k) by the descending Landen (arithmetic-geometric mean) transformation, after Numerical Recipes "sn,cn,dn" and mc = 1 - k^2 must lie between 0 and 1.
pure subroutine jacobi(u,mc,sn,cn,dn)
real(rk64),intent(in) :: u,mc
real(rk64),intent(out) :: sn,cn,dn
integer,parameter :: maxit=100
real(rk64) :: a,b,c,emc,uu,em(maxit),en(maxit)
integer :: i,ii,l

if (mc<=0.0_rk64) then
cn=1.0_rk64/cosh(u)
dn=cn
sn=tanh(u)
return
end if

emc=mc
a=1.0_rk64
dn=1.0_rk64
c=1.0_rk64
l=1

do i=1,maxit
l=i
em(i)=a
emc=sqrt(emc)
en(i)=emc
c=0.5_rk64*(a+emc)

if (abs(a-emc)<=1.0e-9_rk64*a) exit
emc=a*emc
a=c
end do

uu=c*u
sn=sin(uu)
cn=cos(uu)

if (sn/=0.0_rk64) then
a=cn/sn
c=a*c
do ii=l,1,-1
b=em(ii)
a=c*a
c=dn*c
dn=(en(ii)+a)/(b+a)
a=c/b
end do

a=1.0_rk64/sqrt(c*c+1.0_rk64)

if (sn<0.0_rk64) then
sn=-a
else
sn=a
end if
cn=c*sn
end if
end subroutine jacobi

end module elliptic

