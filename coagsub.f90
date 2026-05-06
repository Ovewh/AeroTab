subroutine coagsub(r, imax, rcoag, rhob, rhoc2, Kg12)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Brownian coagulation coefficient on Fuchs form, Kg12, for monodisperse
!     nucleation mode particles (with radius rcoag) of sulfate, BC or OC (OM).

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI

implicit none

integer(SHR_KIND_IN), intent(in)  :: imax
integer(SHR_KIND_IN)              :: i
real(SHR_KIND_R8), intent(in)     :: rhob, rhoc2, rcoag
real(SHR_KIND_R8), intent(in)     :: r(0:100)
real(SHR_KIND_R8), intent(out)    :: Kg12(0:101)
real(SHR_KIND_R8)                 :: diff1(0:101), diff2(0:101), g12(0:101), &
     &                               g1(0:101), g2(0:101), c12(0:101), &
     &                               c1(0:101), c2(0:101), &
     &                               mfv1(0:101), mfv2(0:101)

do i = 0, imax
  c1(i)   = 4.786e4_SHR_KIND_R8 / (rhob*r(i)**3)**0.5_SHR_KIND_R8           ! unit um/s
  c2(i)   = 4.786e4_SHR_KIND_R8 / (rhoc2*rcoag**3)**0.5_SHR_KIND_R8         ! unit um/s
  c12(i)  = (c1(i)**2 + c2(i)**2)**0.5_SHR_KIND_R8                           ! unit um/s
  diff1(i)= (11.64_SHR_KIND_R8/r(i)) &
     &      * (5.0_SHR_KIND_R8 + 0.253_SHR_KIND_R8/r(i) &
     &         + 0.024_SHR_KIND_R8/r(i)**2 + 0.00457_SHR_KIND_R8/r(i)**3) &
     &      / (5.0_SHR_KIND_R8 - 0.0633_SHR_KIND_R8/r(i) &
     &         + 0.0446_SHR_KIND_R8/r(i)**2)                                  ! unit um^2/s
  diff2(i)= (11.64_SHR_KIND_R8/rcoag) &
     &      * (5.0_SHR_KIND_R8 + 0.253_SHR_KIND_R8/rcoag &
     &         + 0.024_SHR_KIND_R8/rcoag**2 + 0.00457_SHR_KIND_R8/rcoag**3) &
     &      / (5.0_SHR_KIND_R8 - 0.0633_SHR_KIND_R8/rcoag &
     &         + 0.0446_SHR_KIND_R8/rcoag**2)                                 ! unit um^2/s
  mfv1(i) = 8.0_SHR_KIND_R8*diff1(i) / (SHR_CONST_PI*c1(i))                 ! unit um
  mfv2(i) = 8.0_SHR_KIND_R8*diff2(i) / (SHR_CONST_PI*c2(i))                 ! unit um
  g1(i)   = ((2.0_SHR_KIND_R8*r(i)+mfv1(i))**3 &
     &        - (4.0_SHR_KIND_R8*r(i)**2+mfv1(i)**2)**1.5_SHR_KIND_R8) &
     &       / (6.0_SHR_KIND_R8*r(i)*mfv1(i)) - 2.0_SHR_KIND_R8*r(i)        ! unit um
  g2(i)   = ((2.0_SHR_KIND_R8*rcoag+mfv2(i))**3 &
     &        - (4.0_SHR_KIND_R8*rcoag**2+mfv2(i)**2)**1.5_SHR_KIND_R8) &
     &       / (6.0_SHR_KIND_R8*rcoag*mfv2(i)) - 2.0_SHR_KIND_R8*rcoag
  g12(i)  = (g1(i)**2 + g2(i)**2)**0.5_SHR_KIND_R8                           ! unit um
  Kg12(i) = 4.0_SHR_KIND_R8*SHR_CONST_PI*(r(i)+rcoag)*(diff1(i)+diff2(i)) &
     &      / ((r(i)+rcoag)/(r(i)+rcoag+g12(i)) &
     &         + (4.0_SHR_KIND_R8/c12(i))*(diff1(i)+diff2(i))/(rcoag+r(i)))  ! unit um^3/s
end do

end subroutine coagsub
