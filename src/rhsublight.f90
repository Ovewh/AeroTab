
subroutine rhsublight (imax, rh, d, r, dndlrkny, vsi, vbci, &
     & voci, vombg, vbcbg, vssol, vbcsol, vocsol, vasol, vw, &
     & fki, itot, rhow, Ctot, kcomp, faq, iopt, xbc, xdst, xoc, &
     & xs, xa, xss, rhda, rhca, rhdss, rhcss, rkny, rknywet, logsk, &
     & Nnatk, extradiag)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     Hygroscopic growth is here taken into account for the given
!     relative humidity (if iopt=1). New number and mass concentrations
!     and volume fractions are calculated in a simplified way like in
!     conteqlight.f for dry aerosol growth: we here assume homogenous
!     internal mixing (no r dependency) and that the size distributions
!     remain log-normal (new R, but unchanged SIGMA).

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI
use aerotab_logging

implicit none

integer(SHR_KIND_IN), intent(in)    :: imax, itot, kcomp, iopt
real(SHR_KIND_R8),    intent(in)    :: rhow, rh, d, faq
real(SHR_KIND_R8),    intent(in)    :: rkny, logsk, Nnatk
real(SHR_KIND_R8),    intent(in)    :: xbc, xdst, xoc, xs, xa, xss
real(SHR_KIND_R8),    intent(in)    :: rhda, rhca, rhdss, rhcss
real(SHR_KIND_R8),    intent(in)    :: vombg, vbcbg
real(SHR_KIND_R8),    intent(in)    :: r(0:100)
real(SHR_KIND_R8),    intent(in)    :: vsi(0:100), vbci(0:100), voci(0:100)
real(SHR_KIND_R8),    intent(inout) :: Ctot
real(SHR_KIND_R8),    intent(out)   :: rknywet
real(SHR_KIND_R8),    intent(out)   :: dndlrkny(0:100)
real(SHR_KIND_R8),    intent(out)   :: vssol(0:100), vbcsol(0:100), vocsol(0:100)
real(SHR_KIND_R8),    intent(out)   :: vasol(0:100), vw(0:100)
real(SHR_KIND_R8),    intent(out)   :: fki(-1:100)
logical,              intent(in)    :: extradiag

integer(SHR_KIND_IN) :: i, irk, ivk
character(len=200)   :: logmsg
real(SHR_KIND_R8)    :: fmax, fmlight, lnsk, ntot, vkny
real(SHR_KIND_R8)    :: f(-1:100), fm(-1:100)

!     Initializing local arrays
f(-1:100)   = 0.0_SHR_KIND_R8
fm(-1:100)  = 0.0_SHR_KIND_R8
fki(-1:100) = 0.0_SHR_KIND_R8
vssol(0:100)  = 0.0_SHR_KIND_R8
vbcsol(0:100) = 0.0_SHR_KIND_R8
vocsol(0:100) = 0.0_SHR_KIND_R8
vasol(0:100)  = 0.0_SHR_KIND_R8
vw(0:100)     = 0.0_SHR_KIND_R8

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

!     Find i-value with r(i) closest to rkny
irk = nint(1.0_SHR_KIND_R8 + (3.0_SHR_KIND_R8 + log10(rkny)) / d)
write(logmsg, *) 'irk = ', irk
call log_write(LOG_DEBUG, 'rhsublight', logmsg)
write(logmsg, *) 'fm(irk) = ', fm(irk)
call log_write(LOG_DEBUG, 'rhsublight', logmsg)
!     Find i-value with r(i) closest to vkny (median r for volume distribution)
!     From Seinfeld & Pandis "ACP" 1998 (Eq. 7.52):
lnsk = log(10.0_SHR_KIND_R8**logsk)
vkny = 0.5_SHR_KIND_R8 * exp(log(2.0_SHR_KIND_R8*rkny) + 3.0_SHR_KIND_R8*lnsk**2)
ivk  = min(nint(1.0_SHR_KIND_R8 + (3.0_SHR_KIND_R8 + log10(vkny)) / d), imax)
write(logmsg, *) 'ivk = ', ivk
call log_write(LOG_DEBUG, 'rhsublight', logmsg)

!     New modal radius including hygroscopic growth
fmlight = fm(ivk)
rknywet = rkny * fmlight
write(logmsg, *) 'fmlight = ', fmlight
call log_write(LOG_DEBUG, 'rhsublight', logmsg)
write(logmsg, *) 'fmax = ', fmax
call log_write(LOG_DEBUG, 'rhsublight', logmsg)
write(logmsg, *) 'rkny, rknywet =', rkny, rknywet
call log_write(LOG_DEBUG, 'rhsublight', logmsg)

!     New log-normal number size distribution
dndlrkny(0:imax) = (Nnatk/logsk) &
     &             * exp(-0.5_SHR_KIND_R8*(log10(r(0:imax)/rknywet)/logsk)**2) &
     &             / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
ntot = sum(dndlrkny(0:imax)) * d
write(logmsg, *) 'ntot =', ntot
call log_write(LOG_INFO, 'rhsublight', logmsg)

!     New volume fractions after hygroscopic growth (vssol+vbcsol+vocsol+vasol+vw=1)
vssol(1:imax)  = vsi(1:imax)  * fmlight**(-3.0_SHR_KIND_R8)
vbcsol(1:imax) = vbci(1:imax) * fmlight**(-3.0_SHR_KIND_R8)
vocsol(1:imax) = voci(1:imax) * fmlight**(-3.0_SHR_KIND_R8)
vasol(1:imax)  = max(1.0_SHR_KIND_R8 - vsi(1:imax) - vbci(1:imax) - voci(1:imax), 0.0_SHR_KIND_R8) &
     &           * fmlight**(-3.0_SHR_KIND_R8)
vw(1:imax)     = 1.0_SHR_KIND_R8 &
     &           - min(vssol(1:imax)+vbcsol(1:imax)+vocsol(1:imax)+vasol(1:imax), 1.0_SHR_KIND_R8)

!     Additional output (for testing purposes only)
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
call log_write(LOG_INFO, 'rhsublight', logmsg)

100 format(2(x,e10.4))

end subroutine rhsublight
