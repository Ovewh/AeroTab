subroutine condsub (r, imax, diff, mfv, th, alpha, Dm)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     Calculation of radius dependent diffusion coefficients for sulfate or SOA (OM)

implicit none

INTEGER, intent(in)  :: imax
INTEGER              :: i
REAL, intent(in)     :: diff, mfv, th, alpha
REAL, intent(in)     :: r(0:100)
REAL, intent(out)    :: Dm(0:100)

do i=0,imax
  Dm(i)=diff/(r(i)/(r(i)+mfv)+4.0*diff/(alpha*th*r(i)))   ! unit um^2/s
!       write(*,*) r(i), r(i)*Dm(i)
enddo

return
end
