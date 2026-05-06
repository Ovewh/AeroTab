
subroutine rhsub (imax, rh, d, r, rp, dndlrkny, vsi, vbci, voci, &
     & fombg, fbcbg, vombg, vbcbg, vssol, vbcsol, vocsol, vasol, vw, &
     & fki, itot, rhos, rhosv, rhobc, rhooc, rhob, rhow, Ctot, kcomp, &
     & ismolarh, cat, fac, fabc, faq, iopt, xbc, xdst, xoc, xs, xa, &
     & xss, rhda, rhca, rhdss, rhcss, extradiag)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     Hygroscopic growth is here taken into account for the given
!     relative humidity (if iopt=1). New number and mass concentrations
!     and volume fractions are calculated.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI
use aerotab_logging

implicit none

integer(SHR_KIND_IN), intent(in)    :: imax, itot, kcomp, ismolarh, iopt
real(SHR_KIND_R8),    intent(in)    :: rhos, rhosv, rhobc, rhooc, rhob, rhow
real(SHR_KIND_R8),    intent(in)    :: rh, d, cat, fac, fabc, faq
real(SHR_KIND_R8),    intent(in)    :: xbc, xdst, xoc, xs, xa, xss
real(SHR_KIND_R8),    intent(in)    :: rhda, rhca, rhdss, rhcss
real(SHR_KIND_R8),    intent(in)    :: fombg, fbcbg, vombg, vbcbg
real(SHR_KIND_R8),    intent(in)    :: r(0:100), rp(0:100)
real(SHR_KIND_R8),    intent(in)    :: vsi(0:100), vbci(0:100), voci(0:100)
real(SHR_KIND_R8),    intent(inout) :: dndlrkny(0:100), Ctot
real(SHR_KIND_R8),    intent(out)   :: vssol(0:100), vbcsol(0:100), vocsol(0:100)
real(SHR_KIND_R8),    intent(out)   :: vasol(0:100), vw(0:100)
real(SHR_KIND_R8),    intent(out)   :: fki(-1:100)
logical,              intent(in)    :: extradiag

integer(SHR_KIND_IN) :: i, j, jmax
character(len=200)   :: logmsg
real(SHR_KIND_R8)    :: fmax, rny
real(SHR_KIND_R8)    :: dninc(0:100), dip(0:100), dncny(0:100)
real(SHR_KIND_R8)    :: vssolub(100), vbcsolub(100), vocsolub(100), vasolub(100)
real(SHR_KIND_R8)    :: f(-1:100), fm(-1:100)

!     Initializing local arrays
f(-1:100)     = 0.0_SHR_KIND_R8
fm(-1:100)    = 0.0_SHR_KIND_R8
fki(-1:100)   = 0.0_SHR_KIND_R8
dncny(0:100)  = 0.0_SHR_KIND_R8
dninc(0:100)  = 0.0_SHR_KIND_R8
dip(0:100)    = 0.0_SHR_KIND_R8
vssol(0:100)  = 0.0_SHR_KIND_R8
vbcsol(0:100) = 0.0_SHR_KIND_R8
vocsol(0:100) = 0.0_SHR_KIND_R8
vasol(0:100)  = 0.0_SHR_KIND_R8
vw(0:100)     = 0.0_SHR_KIND_R8
vssolub(1:100)  = 0.0_SHR_KIND_R8
vbcsolub(1:100) = 0.0_SHR_KIND_R8
vocsolub(1:100) = 0.0_SHR_KIND_R8
vasolub(1:100)  = 0.0_SHR_KIND_R8

!     Initialize wet volume fractions for sulfate, vssol, soot, vbcsol,
!     and background aerosol, vasol.
vssol(1:imax)  = vsi(1:imax)
vbcsol(1:imax) = vbci(1:imax)
vocsol(1:imax) = voci(1:imax)
vasol(1:imax)  = max(1.0_SHR_KIND_R8 - vsi(1:imax) - vbci(1:imax) - voci(1:imax), 0.0_SHR_KIND_R8)

!     subroutine koehler solves the koehler equation to find wet particle
!     radii for a given relative humidity, rh.
call koehler (d, imax, r, vsi, vbci, voci, vombg, vbcbg, &
     & rh, f, fm, itot, faq, kcomp, iopt, xbc, xdst, xoc, xs, xa, xss, &
     & rhda, rhca, rhdss, rhcss)

do i = -1, imax
  if (i <= 0) then
    f(i)  = 1.0_SHR_KIND_R8
    fm(i) = 1.0_SHR_KIND_R8
  end if
  fki(i) = f(i)
end do
fmax = maxval(fm(1:imax))

!     the total iteration number jmax must be sufficiently large to
!     satisfy the stability criterium for the continuity equation.
jmax = int(log10(fmax)/d) + 1
write(logmsg, *) 'fmax, jmax =', fmax, jmax
call log_write(LOG_INFO, 'rhsub', logmsg)

!     determine the increment of log(r/um) at r=rp, i.e. in the center of
!     the size bin, dip (chosen to be the same for every time step).
dip(0) = 0.0_SHR_KIND_R8
do i = 1, imax
  if (i == imax) then
    dip(i) = log10(fm(i)) / jmax
  else
    dip(i) = log10(0.5_SHR_KIND_R8*(fm(i)+fm(i+1))) / jmax
  end if
end do

!     solve the continuity equations using jmax time steps/iterations
   do j = 1, jmax

  dninc(1:imax) = -(dndlrkny(1:imax)*dip(1:imax) &
       &            - dndlrkny(0:imax-1)*dip(0:imax-1)) / d
  dndlrkny(1:imax) = dndlrkny(1:imax) + dninc(1:imax)

  do i = 1, imax
    rny = r(i) * fm(i)**(-1.0_SHR_KIND_R8/real(jmax, SHR_KIND_R8))
    if (i == 1) then
      vssolub(i)  = vssol(i)
      vbcsolub(i) = vbcsol(i)
      vocsolub(i) = vocsol(i)
      vasolub(i)  = vasol(i)
    else
      vssolub(i)  = (vssol(i-1) *log10(r(i)/rny) + vssol(i) *log10(rny/r(i-1))) / d
      vbcsolub(i) = (vbcsol(i-1)*log10(r(i)/rny) + vbcsol(i)*log10(rny/r(i-1))) / d
      vocsolub(i) = (vocsol(i-1)*log10(r(i)/rny) + vocsol(i)*log10(rny/r(i-1))) / d
      vasolub(i)  = (vasol(i-1) *log10(r(i)/rny) + vasol(i) *log10(rny/r(i-1))) / d
    end if
  end do

  vssol(1:imax)  = vssolub(1:imax)  * fm(1:imax)**(-3.0_SHR_KIND_R8/real(jmax, SHR_KIND_R8))
  vbcsol(1:imax) = vbcsolub(1:imax) * fm(1:imax)**(-3.0_SHR_KIND_R8/real(jmax, SHR_KIND_R8))
  vocsol(1:imax) = vocsolub(1:imax) * fm(1:imax)**(-3.0_SHR_KIND_R8/real(jmax, SHR_KIND_R8))
  vasol(1:imax)  = vasolub(1:imax)  * fm(1:imax)**(-3.0_SHR_KIND_R8/real(jmax, SHR_KIND_R8))
  vw(1:imax)     = 1.0_SHR_KIND_R8 &
       &           - min(vssol(1:imax)+vbcsol(1:imax)+vocsol(1:imax)+vasol(1:imax), 1.0_SHR_KIND_R8)

  if (ismolarh > 0) then
    dncny(1:imax)    = dndlrkny(1:imax)
    call smolar(ismolarh, imax, d, dncny, dip)
    dndlrkny(1:imax) = max(1.0e-50_SHR_KIND_R8, dncny(1:imax))
  end if

   end do                     ! j-loop

if (extradiag) then
  do i = 1, imax
    write(132,100) r(i), vssol(i)
    write(133,100) r(i), vbcsol(i)
    write(134,100) r(i), vocsol(i)
    write(135,100) r(i), vasol(i)
    write(136,100) r(i), vw(i)
  end do
end if

!     condensed water contribution to total aerosol concentration Ctot (ug/m^3)
Ctot = Ctot + 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &        * d * rhow * sum(r(1:imax)**3 * vw(1:imax) * dndlrkny(1:imax))
write(logmsg, *) 'Wetted Ctot =', Ctot
call log_write(LOG_INFO, 'rhsub', logmsg)

100 format(2(x,e10.4))

end subroutine rhsub
