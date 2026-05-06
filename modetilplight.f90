subroutine modetilplight(cat, fac, fabc, faq, kcomp, rkny, logsk)

! **********************************************************************************
!     Created by Alf Kirkevåg, January 2020.
! **********************************************************************************
!
!     Produces look-up tables of modal parameters for the dry lognormal size
!     distributions from the simplified conteqlight/rhsublight treatment.
!     Since sigma is conserved with these simplified assumptions, only the dry
!     modal radius differs from the initial value.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN

implicit none

integer(SHR_KIND_IN), intent(in)  :: kcomp
real(SHR_KIND_R8), intent(in)     :: logsk, rkny, cat, fac, fabc, faq

if (kcomp >= 1 .and. kcomp <= 3) then
  write(9003,150) kcomp, cat, fac, rkny, logsk
elseif (kcomp == 4) then
  write(9003,200) kcomp, cat, fac, faq, rkny, logsk
elseif (kcomp >= 5 .and. kcomp <= 10) then
  write(9003,300) kcomp, cat, fac, fabc, faq, rkny, logsk
  write(*,300) kcomp, cat, fac, fabc, faq, rkny, logsk
else
  write(*,*) 'Only calculations for modes 1-10 are necessary'
  stop
end if

150 format(I3, 4(x,e12.5))
200 format(I3, 5(x,e12.5))
300 format(I3, 6(x,e12.5))

end subroutine modetilplight
