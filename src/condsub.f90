subroutine condsub(r, imax, diff, mfv, th, alpha, Dm)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Radius-dependent diffusion coefficients for sulfate or SOA (OM).

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN

implicit none

integer(SHR_KIND_IN), intent(in)  :: imax
real(SHR_KIND_R8), intent(in)     :: diff, mfv, th, alpha
real(SHR_KIND_R8), intent(in)     :: r(0:100)
real(SHR_KIND_R8), intent(out)    :: Dm(0:100)

Dm(0:imax) = diff / (r(0:imax)/(r(0:imax)+mfv) &
     &        + 4.0_SHR_KIND_R8*diff/(alpha*th*r(0:imax)))  ! unit um^2/s

end subroutine condsub
