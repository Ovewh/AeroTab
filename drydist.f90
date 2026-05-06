subroutine drydist(kcomp, Nnat, imini, imax, d, r, rk, &
     & logsk, logs0, rhob, bcint, dndlrk, ntot, Ctot)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Dry background mode size distribution, dndlrk (cm^-3), and dry background
!     aerosol contribution to the mass concentration Ctot (ug/m^3).
!     Note: this calculation of Ctot does not take into account that the
!     background aerosol can be an internal mixture of two constituents.
!     This is compensated for (by scaling) in AeroTab.f90.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI

implicit none

integer(SHR_KIND_IN), intent(in)  :: kcomp, imini, imax
real(SHR_KIND_R8), intent(in)     :: d, rk, logsk, Nnat, rhob, bcint, logs0
real(SHR_KIND_R8), intent(out)    :: ntot, Ctot
real(SHR_KIND_R8), intent(in)     :: r(0:100)
real(SHR_KIND_R8), intent(out)    :: dndlrk(0:100)

dndlrk(0:imax) = (Nnat/logsk) &
     &           * exp(-0.5_SHR_KIND_R8*(log10(r(0:imax)/rk)/logsk)**2) &
     &           / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
ntot = sum(dndlrk(0:imax)) * d

if (kcomp /= 0) then
  Ctot = 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &   * d * rhob * sum(r(imini:imax)**3 * dndlrk(imini:imax))
else
  Ctot = Nnat / (3.0e3_SHR_KIND_R8*logs0 / (sqrt(8.0_SHR_KIND_R8*SHR_CONST_PI)*bcint))
end if

end subroutine drydist
