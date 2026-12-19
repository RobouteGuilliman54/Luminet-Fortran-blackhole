module blackhole
use constants
use elliptic
implicit none

! Everything about the orbit of the light ray that lands at impact parameter b.
!   bound = .true.  (b > b_crit): the ray has a periastron;
!                    1/r = u1 + du * sn^2(w, k),   w = w0 + wscale*psi
!   bound = .false. (b < b_crit): the ray falls into the hole;
!                    1/r = u1 + aa * (1 - cn(w,k)) / (1 + cn(w,k))
!   psi_end : swept angle at which the backward ray ends (it is back at
!             infinity if bound, or has reached the horizon if not).

type :: orbit
logical :: bound
real(rk64) :: mc,w0,wscale,wmax,psi_f,u1,du,aa
end type orbit

! Parameters of the picture.
type :: config
real(rk64) :: stheta,ctheta,rin,rout,coef,fmax
integer :: nmax
end type config

contains

! Orbit constants for impact parameter b. Eqs. (3)-(6), (11)-(13)
pure subroutine setup_orbit(b,orb)
real(rk64),intent(in) :: b
type(orbit),intent(out) :: orb
real(rk64) :: arg,p,q,den,zinf,f0,kk
real(rk64) :: qq,xx,cx,u1,c,d2,bb,aa,mc,w0,wh

if (b>b_crit*(1.0_rk64+1.0e-12_rk64)) then
arg=max(-1.0_rk64,min(1.0_rk64,-b_crit/b))
p=2.0_rk64*b/sqrt(3.0_rk64)*cos(acos(arg)/3.0_rk64)
q=sqrt((p-2.0_rk64)*(p+6.0_rk64))
den=q-p+6.0_rk64
mc=max(8.0_rk64*(p-3.0_rk64)/(q*den),1.0e-14_rk64)
zinf=asin(sqrt((q-p+2.0_rk64)/den))
f0=ellip_f(zinf,mc)
kk=ellip_k(mc)
orb%bound=.true.
orb%mc=mc
orb%w0=f0
orb%wscale=0.5_rk64*sqrt(q/p)
orb%wmax=kk
orb%psi_f=2.0_rk64*(kk-f0)/orb%wscale
orb%u1=-(q-p+2.0_rk64)/(4.0_rk64*p)
orb%du=den/(4.0_rk64*p)
orb%aa=0.0_rk64

else
qq=0.5_rk64/(b*b)-1.0_rk64/108_rk64
xx=0.5_rk64*qq+sqrt(max(0.0_rk64,0.25_rk64*qq*qq-1.0_rk64/46656.0_rk64))
cx=xx**(1.0_rk64/3.0_rk64)
u1=1.0_rk64/6.0_rk64-(cx+1.0_rk64/(36.0_rk64*cx))
c=0.5_rk64*(0.5_rk64-u1)
d2=max(0.0_rk64,-c*(2.0_rk64*u1+c))
bb=c-u1
aa=sqrt(bb*bb+d2)
mc=max(d2/(2.0_rk64*aa*(aa+bb)),1.0e-14_rk64)
w0=ellip_f_tan(sqrt(-u1/aa),mc)
wh=ellip_f_tan(sqrt((0.5_rk64-u1)/aa),mc)
orb%bound=.false.
orb%mc=mc
orb%w0=w0
orb%wscale=sqrt(2.0_rk64*aa)
orb%wmax=wh
orb%psi_f=(wh-w0)/orb%wscale
orb%u1=u1
orb%du=0.0_rk64
orb%aa=aa
end if

end subroutine setup_orbit

! Radius r at which the backward ray has swept the angle psi (measured from
! the observer's direction).  ok = .false. if the ray has been captured by the
! blackhole or has already escaped to infinity before reaching that angle.

pure subroutine crossing(orb,psi,r,ok)
type(orbit),intent(in) :: orb
real(rk64),intent(in) :: psi
real(rk64),intent(out) :: r
logical,intent(out) :: ok
real(rk64) :: w,sn,cn,dn,u
r=0.0_rk64
ok=.false.
if (psi>=orb%psi_f) return
w=orb%w0+orb%wscale*psi

if (orb%bound) then
if (w>orb%wmax) w=2.0_rk64*orb%wmax-w
call jacobi(w,orb%mc,sn,cn,dn)
u=orb%u1+orb%du*sn**2
else
call jacobi(w,orb%mc,sn,cn,dn)
u=orb%u1+orb%aa*(1.0_rk64-cn)/(1.0_rk64+cn)
end if
if(u<=0.0_rk64) return
r=1.0_rk64/u
ok=.true.

end subroutine crossing

! Page & Thorne flux of the thin disk, Eq. (15), in units of 3 M Mdot/(8 pi).
! coef is sqrt(3)/2 (Page & Thorne reproduces the peak quoted in the paper).

pure function flux_pt(r,coef) result(f)
real(rk64),intent(in) :: r,coef
real(rk64) :: f,sr,arg

f=0.0_rk64
if (r<=6.0_rk64) return
sr=sqrt(r)
arg=((sr+sqrt(3.0_rk64))*(sqrt(6.0_rk64)-sqrt(3.0_rk64)))/((sr-sqrt(3.0_rk64))*(sqrt(6.0_rk64)+sqrt(3.0_rk64)))
f=(sr-sqrt(6.0_rk64)+coef*log(arg))/((r-3.0_rk64)*r**2.5_rk64)
end function flux_pt

! Radius and value of the maximum of the disk flux.
pure subroutine flux_peak(coef,rpk,fpk)
real(rk64),intent(in) :: coef
real(rk64),intent(out) :: rpk,fpk
real(rk64) :: lo,hi,m1,m2
integer :: i

lo=6.5_rk64
hi=20.0_rk64
do i=1,100
m1=lo+(hi-lo)/3.0_rk64
m2=hi-(hi-lo)/3.0_rk64
if (flux_pt(m1,coef)<flux_pt(m2,coef)) then
lo=m1
else
hi=m2
end if 
end do

rpk=0.5_rk64*(lo+hi)
fpk=flux_pt(rpk,coef)

end subroutine flux_peak

! Follow the ray that lands at plate position (x, y) [x right, y up].
!   flux : observed flux / F_Smax of the first crossing that lies on the disk
!   rvis : radius of that crossing,  ord : its order (0 = direct image,
!          1 = secondary image, ..., -1 = the pixel is dark)
!   r0, r1 : radius of the first and second crossing of the disk plane
!         (0 if the ray never gets there), whether or not the disk is there.

pure subroutine trace_pixel(x,y,cfg,flux,rvis,ord,r0,r1)
real(rk64),intent(in) :: x,y
type(config),intent(in) :: cfg
real(rk64),intent(out) :: flux,rvis,r0,r1
integer,intent(out) :: ord
type(orbit) :: orb
real(rk64) :: b,cosa,psi1,psi,r,opz
integer :: n
logical :: ok

flux=0.0_rk64
rvis=0.0_rk64
r0=0.0_rk64
r1=0.0_rk64
ord=-1

b=sqrt(x**2+y**2)

if (b<1.0e-9_rk64) return
cosa=y/b
psi1=atan2(cfg%ctheta,-cfg%stheta*cosa)
call setup_orbit(b,orb)

do n=0,cfg%nmax
psi=psi1+real(n,rk64)*pi
call crossing(orb,psi,r,ok)
if (.not. ok) exit
if (n==0) r0=r
if (n==1) r1=r
if (ord<0) then
if (r>=cfg%rin .and. r<=cfg%rout) then
opz=(1.0_rk64+x*cfg%stheta/(r*sqrt(r)))/sqrt(1.0_rk64-3.0_rk64/r)
flux=flux_pt(r,cfg%coef)/(opz**4)/cfg%fmax
rvis=r
ord=n
end if
end if
if (ord>=0 .and. n>=1) exit
end do
end subroutine trace_pixel

end module blackhole
