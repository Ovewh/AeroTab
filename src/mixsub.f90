subroutine mixsub(frr0, itot, faq, Mw, rhow, &
     & i, vsk, vbck, vock, vombg, vbcbg, x, rh, kcomp, &
     & xbc, xdst, xoc, xs, xa, xss, rhda, rhca, rhdss, rhcss)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Mixsub calculates hygroscopic properties (x) for an internal mixture of aerosol
!     components with different hygroscopicity (x*). Internal mixture of two
!     constituents in the background aerosol for kcomp=4 and kcomp=1 (including SOA
!     from nucleation) is taken into account.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN
use aerotab_logging

implicit none

integer(SHR_KIND_IN), intent(in)  :: itot, i, kcomp
real(SHR_KIND_R8), intent(in)     :: frr0, faq, Mw, rhow
real(SHR_KIND_R8), intent(in)     :: vsk(0:10000), vbck(0:10000), vock(0:10000)
real(SHR_KIND_R8), intent(in)     :: vombg, vbcbg, rh
real(SHR_KIND_R8), intent(in)     :: xbc, xdst, xoc, xs, xa, xss
real(SHR_KIND_R8), intent(in)     :: rhda, rhca, rhdss, rhcss
real(SHR_KIND_R8), intent(out)    :: x
real(SHR_KIND_R8)                 :: xbg

select case (kcomp)
  case (1)
    xbg = xs*(1.0_SHR_KIND_R8-vombg) + xoc*vombg
  case (2)
    xbg = xbc
  case (3)
    xbg = xoc
  case (4)
    xbg = xoc*(1.0_SHR_KIND_R8-vbcbg) + xbc*vbcbg
  case (5)
    xbg = xs
  case (6, 7)
    xbg = xdst
  case (8, 9, 10)
    xbg = xss
  case default
    write(*,*) 'kcomp = 1-10 only'
    call log_write(LOG_INFO, 'mixsub', 'kcomp = 1-10 only - stopping')
    stop
end select

if (itot == 0) then
  x = xbg
else
  x = (1.0_SHR_KIND_R8 - vsk(i) - vbck(i) - vock(i))*xbg &
     &  + vsk(i)*(faq*xa + (1.0_SHR_KIND_R8-faq)*xs) &
     &  + vbck(i)*xbc + vock(i)*xoc
end if

end subroutine mixsub
