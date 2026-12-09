program main
use constants
use blackhole
implicit none

real(rk64) :: theta_obs,xhalf,yhalf,r_in,r_out
integer :: nx,ny,max_order
logical :: eq15
type(config) :: cfg
integer :: ix,iy,od,iu,ios,n0,n1,n2,nd
real(rk64) :: dx,dy,x,y,th,fl,rv,ra,rb,rpk,fpk,oa
real(rk64) :: xmin,xmax,ymin,ymax
integer(ik64) :: t0,t1,rate
namelist /params/ theta_obs,nx,ny,xhalf,yhalf,r_in,r_out,max_order,eq15
character(len=256) :: nmlfile
real(rk32),allocatable :: flux(:,:),rvis(:,:),rr0(:,:),rr1(:,:)
real(ik32),allocatable :: order(:,:)

! The set-up of Luminet's Fig. 11 (Default is observer at 10 deg above the disk).
print *,"Type the angle of the observer in the z-axis(Default=80)"
read *,oa
theta_obs=oa
nx=2000
ny=1000
xhalf=30.0_rk64
yhalf=15.0_rk64
r_in=6.0_rk64
r_out=100.0_rk64
max_order=1
eq15=.false.

call get_command_argument(1,nmlfile)
if (len_trim(nmlfile)>0) then
open(newunit=iu,file=trim(nmlfile),status="old",action="read",iostat=ios)
if (ios/=0) stop "Cannot open the file"
read (iu,nml=params,iostat=ios)
if (ios/=0) stop "Cannot read the file"
close(iu)
end if

theta_obs=min(max(theta_obs,0.0_rk64),89.9_rk64)
r_in=max(r_in,6.0_rk64)
max_order=max(1,min(max_order,rk64))
nx=max(nx,1)
ny=max(ny,1)

th=theta_obs*pi/180.0_rk64
cfg%stheta=sin(th)
cfg%ctheta=cos(th)
cfg%rin=r_in
cfg%rout=r_out
cfg%nmax=max_order
cfg%coef=sqrt(3.0_rk64)/2.0_rk64
if (eq15) cfg%coef=sqrt(3.0_rk64)/3.0_rk64
call flux_peak(cfg%coef,rpk,fpk)
cfg%fmax=fpk

print *,"Observer at theta = ",theta_obs,"degrees from the disk axis"
print *,"Disk flux peak is at r = ",rpk,"M, Maximum flux is F = ",fpk

allocate (flux(nx,ny),rvis(nx,ny),rr0(nx,ny),rr1(nx,ny),order(nx,ny))
xmin=-xhalf
xmax=xhalf
ymin=-yhalf
ymax=yhalf
dx=(xmax-xmin)/real(nx,rk64)
dy=(ymax-ymin)/real(ny,rk64)

call system_clock(t0,rate)

do iy=1,ny
y=ymin+(real(iy,rk64)-0.5_rk64)*dy
do ix=1,nx
x=xmin+(real(ix,rk64)-0.5_rk64)*dx
call trace_pixel(x,y,cfg,fl,rv,od,ra,rb)
flux(ix,iy)=real(fl,rk32)
rvis(ix,iy)=real(rv,rk32)
order(ix,iy)=int(od,rk32)
rr0(ix,iy)=real(ra,rk32)
rr1(ix,iy)=real(rb,rk32)
end do
end do

call system_clock(t1)

n0=count(order==0)
n1=count(order==1)
n2=count(order>=2)
nd=count(order<0)

print *,"Ray tracing took",real(t1-t0,rk64)/real(rate,rk64),"s"
print *,"Direct pixels, secondary, higher, dark: ", n0, n1, n2, nd

open (newunit=iu,file="Data.out",access="stream",form="unformatted",status="replace",action="write",iostat=ios)
if (ios/=0) stop "Cannot open the output file"
write (iu) 1979_ik32, int(nx,ik32), int(ny,ik32), int(max_order,ik32)
write (iu) xmin, xmax, ymin, ymax, theta_obs, r_in, r_out, fpk
write (iu) flux
write (iu) rvis
write (iu) order
write (iu) rr0
write (iu) rr1
close (iu)

end program main
