subroutine modetilp(imax, d, r, dndlrkny, dndlrk, &
     & cat, fac, fabc, faq, kcomp)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     This subroutine produces look-up tables of modal parameters for lognormal
!     size distributions with best fit to the generally non-lognormal modified
!     size distributions from the code in conteq.f.
!
!     Note that the dry lognormal fitted size parameters do not depend
!     on the mass fraction fombc for kcomp=1, nor fbcbg for kcomp=4.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI
use aerotab_logging

implicit none

integer(SHR_KIND_IN), intent(in) :: imax, kcomp
real(SHR_KIND_R8),    intent(in) :: d
real(SHR_KIND_R8),    intent(in) :: r(0:100), dndlrkny(0:100), dndlrk(0:100)
real(SHR_KIND_R8),    intent(in) :: cat, fac, fabc, faq

character(len=200)   :: logmsg
integer(SHR_KIND_IN) :: i, ir, ilog, j, jmin, jmax, jstep
integer(SHR_KIND_IN) :: irmin, irmax, ilogmin, ilogmax, ilog1, ilog2
integer(SHR_KIND_IN) :: j1nm, j19um, j20um, istep, isteps, jsteps
real(SHR_KIND_R8)    :: r_local(0:100), dndlrkny_local(0:100)
real(SHR_KIND_R8)    :: rlin(20000), nlin(20000), nlintilp(20000)
real(SHR_KIND_R8)    :: nk, rk, rks, logsk, logsks, s, ss, &
     &                   a, b, eps, nmin, nsum, nsummod, nsumtilp, &
     &                   vsum, vsummod, vsumtilp, fact, logsksold
real(SHR_KIND_R8)    :: dres, invdres, sres, invsres
real(SHR_KIND_R8)    :: const, deltan, deltav, deltavnew
real(SHR_KIND_R8)    :: nsumorig

!     Due to the coarse resolution for large radii it is necessary to
!     evaluate interpolated dndlrk and dndlrktilp for linear r-grid
!     (to avoid that small sizes get weighted more than larger sizes)
!     Note: j=1 and 20000 corresponds to 0.001 and 20 um radius for
!     dres=1.0e3. For testing with higher resolution solutions, using
!     dres=sres=1.0e4 arrays sizes for rlin, nlin and nlintilp must
!     be increased accordingly). A key formula for understanding the
!     code below is:
!     r(i)=10**(d(i-1)-3), where i=1,1+int(4.3/d), see constsize.f.
dres    = 1.0e3_SHR_KIND_R8
invdres = 1.0_SHR_KIND_R8 / dres
j20um   = int(20.0_SHR_KIND_R8 * dres)
j19um   = int(19.0_SHR_KIND_R8 * dres)
j1nm    = int(0.001_SHR_KIND_R8 * dres)
do j = j1nm, j19um
  rlin(j) = invdres * j
  i = 1 + int((3.0_SHR_KIND_R8 + log10(real(j,SHR_KIND_R8)) + log10(invdres)) / d)
  a = (log(dndlrkny(i+1)) - log(dndlrkny(i))) / (r(i+1) - r(i))
  b = (r(i+1)*log(dndlrkny(i)) - r(i)*log(dndlrkny(i+1))) / (r(i+1) - r(i))
  nlin(j) = exp(a*rlin(j) + b)
end do
do j = j19um+1, j20um
  rlin(j) = invdres * j
  i = 1 + int((3.0_SHR_KIND_R8 + log10(real(j,SHR_KIND_R8)) + log10(invdres)) / d)
  a = (dndlrkny(i+1) - dndlrkny(i)) / (r(i+1) - r(i))
  b = dndlrkny(i) - a*r(i)
  nlin(j) = a*rlin(j) + b
end do

!     Narrow down the search area for adapted modal radii (rks).
eps  = 1.0e-10_SHR_KIND_R8
nmin = 1.0e-10_SHR_KIND_R8
j = 0
do while (nmin*rlin(j)**2 < eps .and. j < j20um)
  j    = j + 1
  jmin = j
  nmin = nlin(j)
end do
eps  = 1.0e-4_SHR_KIND_R8
nmin = 1.0e-10_SHR_KIND_R8
j    = j20um
do while (nmin*rlin(j)**2 < eps .and. j > j1nm)
  j    = j - 1
  jmax = j
  nmin = nlin(j)
end do

!     Calculate rks, logsk and deviation ss for first estimate (coarse r and logs resolution)
sres    = 1.0e3_SHR_KIND_R8
invsres = 1.0_SHR_KIND_R8 / sres
istep   = 4
ss      = 1.0e6_SHR_KIND_R8
ilog1   = int(0.04_SHR_KIND_R8 * sres)
ilog2   = int(0.4_SHR_KIND_R8  * sres)
do ilog = ilog1, ilog2, istep
  logsk = invsres * ilog
  do ir = jmin, jmax
    rk    = rlin(ir)
    jstep = int(0.05_SHR_KIND_R8 * dres * rk) + 1
    s     = 0.0_SHR_KIND_R8
    do j = jmin, jmax, jstep
      nk        = (1.0_SHR_KIND_R8/logsk) * exp(-0.5_SHR_KIND_R8*(log10(rlin(j)/rk)/logsk)**2)
      nlintilp(j) = nk / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
      s = s + rlin(j)**2 * abs(nlintilp(j) - nlin(j))
    end do
    if (s < ss) then
      ss    = s
      rks   = rk
      logsks = logsk
      isteps = istep
      jsteps = jstep
    end if
  end do
end do

if (rks <= 1.0e-2_SHR_KIND_R8 .or. rks >= 19.0_SHR_KIND_R8) then
  write(*,*) 'Error: rks.le.1e-2.or.rks.ge.19e-0'
  call log_write(LOG_INFO, 'modetilp', 'Error: rks.le.1e-2.or.rks.ge.19e-0')
  stop
end if
if (logsks <= ilog1*invsres .or. logsks >= ilog2*invsres) then
  write(*,*) 'Error: logsks outside interval -> modify the code!'
  write(logmsg, *) 'logmin,logsks,logmax =', ilog1*invsres, logsks, ilog2*invsres
  call log_write(LOG_INFO, 'modetilp', logmsg)
  stop
end if

!     Range of rk and logsk for finer resolution solution
irmin   = max(jmin, int(dres*rks)   - 5*jsteps)
irmax   = min(jmax, int(dres*rks)   + 5*jsteps)
ilogmin = max(ilog1, int(sres*logsks) - 10*isteps)
ilogmax = min(ilog2, int(sres*logsks) + 10*isteps)
if (kcomp == 4 .or. kcomp == 8) then
  irmin   = 1
  ilogmin = ilog1
  ilogmax = ilog2
end if

!     Calculate rks, logsk and deviation for final estimate
ss = 1.0e6_SHR_KIND_R8
do ilog = ilogmin, ilogmax
  logsk = invsres * ilog
  do ir = irmin, irmax
    rk    = rlin(ir)
    jstep = int(0.01_SHR_KIND_R8 * dres * rk) + 1
    s     = 0.0_SHR_KIND_R8
    do j = jmin, jmax, jstep
      nk        = (1.0_SHR_KIND_R8/logsk) * exp(-0.5_SHR_KIND_R8*(log10(rlin(j)/rk)/logsk)**2)
      nlintilp(j) = nk / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
      s = s + rlin(j)**2 * abs(nlintilp(j) - nlin(j))
    end do
    if (s < ss) then
      ss     = s
      rks    = rk
      logsks = logsk
      isteps = istep
      jsteps = jstep
    end if
  end do
end do

if (rks <= irmin*invdres .or. rks >= irmax*invdres) then
  write(*,*) 'Error: rks outside interval -> modify the code!'
  write(logmsg, *) 'rmin, rks, rmax =', irmin*invdres, rks, irmax*invdres
  call log_write(LOG_INFO, 'modetilp', logmsg)
  stop
end if
if (logsks <= ilogmin*invsres .or. logsks >= ilogmax*invsres) then
  write(*,*) 'Error: logsks outside interval -> modify the code!'
  write(logmsg, *) 'logmin,logsks,logmax =', ilogmin*invsres, logsks, ilogmax*invsres
  call log_write(LOG_INFO, 'modetilp', logmsg)
  stop
end if

! when logsks and rks are found, calculate fitted log-normal distribution
do i = j1nm, j20um
  nk          = (1.0_SHR_KIND_R8/logsks) * exp(-0.5_SHR_KIND_R8*(log10(rlin(i)/rks)/logsks)**2)
  nlintilp(i) = nk / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
end do

nsum = 0.0_SHR_KIND_R8
vsum = 0.0_SHR_KIND_R8
do i = 1, imax
  nk   = dndlrkny(i)
  vsum = vsum + nk * r(i)**3
  nsum = nsum + nk
end do
nsummod = 0.1_SHR_KIND_R8 * nsum
vsummod = 0.1_SHR_KIND_R8 * vsum

nsum = 0.0_SHR_KIND_R8
vsum = 0.0_SHR_KIND_R8
do i = 1, imax
  nk   = (1.0_SHR_KIND_R8/logsks) * exp(-0.5_SHR_KIND_R8*(log10(r(i)/rks)/logsks)**2) &
       & / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
  vsum = vsum + nk * r(i)**3
  nsum = nsum + nk
end do
nsumtilp = d * nsum
vsumtilp = d * vsum
logsksold = logsks

!     Find new logsks that preserves volume
deltav    = vsumtilp/vsummod - 1.0_SHR_KIND_R8
if (deltav < 0.0_SHR_KIND_R8) then
  fact = 1.001_SHR_KIND_R8
else
  fact = 0.999_SHR_KIND_R8
end if
deltavnew = deltav
do while (deltavnew/deltav > 0.0_SHR_KIND_R8)
  logsks = logsks * fact
  nsum   = 0.0_SHR_KIND_R8
  vsum   = 0.0_SHR_KIND_R8
  do i = 1, imax
    nk   = (1.0_SHR_KIND_R8/logsks) * exp(-0.5_SHR_KIND_R8*(log10(r(i)/rks)/logsks)**2) &
         & / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
    vsum = vsum + nk * r(i)**3
    nsum = nsum + nk
  end do
  nsumtilp  = d * nsum
  vsumtilp  = d * vsum
  deltavnew = vsumtilp/vsummod - 1.0_SHR_KIND_R8
end do

nsum = 0.0_SHR_KIND_R8
do i = 1, imax
  nk   = dndlrk(i)
  nsum = nsum + nk
end do
nsumorig = d * nsum

if (kcomp >= 1 .and. kcomp <= 3) then
  write(9003,150) kcomp, cat, fac, rks, logsks
else if (kcomp == 4) then
  write(9003,200) kcomp, cat, fac, faq, rks, logsks
else if (kcomp >= 5 .and. kcomp <= 10) then
  write(9003,300) kcomp, cat, fac, fabc, faq, rks, logsks
  write(logmsg,300) kcomp, cat, fac, fabc, faq, rks, logsks
  call log_write(LOG_INFO, 'modetilp', logmsg)
else
  write(*,*) 'Only calculations for modes 1-10 are necessary'
  call log_write(LOG_INFO, 'modetilp', 'Only calculations for modes 1-10 are necessary')
  stop
end if

100 format(I3,3(x,e12.5))
150 format(I3,4(x,e12.5))
200 format(I3,5(x,e12.5))
300 format(I3,6(x,e12.5))

end subroutine modetilp
