subroutine smolar(ismolar, imax, d, dncny, dip)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Smolarkiewicz (1983) anti-diffusive correction for the upwind advection scheme.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN

implicit none

integer(SHR_KIND_IN), intent(in)    :: ismolar, imax
integer(SHR_KIND_IN)                :: it
real(SHR_KIND_R8), intent(in)       :: d
real(SHR_KIND_R8), intent(in)       :: dip(0:100)
real(SHR_KIND_R8), intent(inout)    :: dncny(0:100)
real(SHR_KIND_R8)                   :: dad(0:100), dncinc(100)
real(SHR_KIND_R8), parameter        :: eps = 1.0e-50_SHR_KIND_R8

dad(0:imax) = dip(0:imax)

do it = 1, ismolar
  dad(0:imax) = (abs(dad(0:imax)) - dad(0:imax)*dad(0:imax)/d) &
     &          * (dncny(1:imax+1) - dncny(0:imax)) &
     &          / (dncny(0:imax) + dncny(1:imax+1) + eps)
  dad(imax) = 0.0_SHR_KIND_R8
  dncinc(1:imax) = -(dncny(1:imax)*(dad(1:imax) + abs(dad(1:imax))) &
     &               + dncny(2:imax+1)*(dad(1:imax) - abs(dad(1:imax))) &
     &               - dncny(0:imax-1)*(dad(0:imax-1) + abs(dad(0:imax-1))) &
     &               - dncny(1:imax)*(dad(0:imax-1) - abs(dad(0:imax-1)))) &
     &             / (2.0_SHR_KIND_R8*d)
  dncny(1:imax) = dncny(1:imax) + dncinc(1:imax)
end do

end subroutine smolar
