subroutine mixsub (frr0, itot, faq, Mw, rhow, &
     & i, vsk, vbck, vock, vombg, vbcbg, x, rh, kcomp, &
     & xbc, xdst, xoc, xs, xa, xss, rhda, rhca, rhdss, rhcss)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     Mixsub calculates hygroscopic properties (given by x) for an internal mixture 
!     of aerosol components with different hygroscopicity (x*).
!     Internal mixture of two constituents in the background aerosol for kcomp = 4
!     and new kcomp = 1 (including SOA from nucleation) is now taken into account.

implicit none

INTEGER, intent(in)    :: itot, i, kcomp
REAL, intent(in)       :: frr0, faq, Mw
REAL, intent(in)       :: rhow
REAL, intent(in)       :: vsk(0:10000), vbck(0:10000), vock(0:10000)
REAL, intent(in)       :: vombg, vbcbg
REAL, intent(in)       :: rh
REAL, intent(in)       :: xbc, xdst, xoc, xs, xa, xss
REAL, intent(in)       :: rhda, rhca, rhdss, rhcss
REAL, intent(out)      :: x
REAL                   :: rhosl, ai, Ms, frh, xws, xm, xwaso, xbg

!     Set the hygroscopicity of the background aerosol 
if(kcomp.eq.1) then
!       Sulfuric acid internally mixed with OM (as SOA) (using volume mixing approximation):
  xbg=xs*(1-vombg)+xoc*vombg
!test         xbg=xs   ! this is the correct value for H2SO4
!test         xbg=xa   ! this gives hygroscopicity for ammonium sulfate instead of H2SO4 (just for testing & plotting purposes)
elseif(kcomp.eq.2) then 
!        Hydrophobic BC:
   xbg=xbc
elseif(kcomp.eq.3) then
!        Organic Carbon:                      
   xbg=xoc
elseif(kcomp.eq.4) then
!        Organic Carbon:                      
   xbg=xoc*(1-vbcbg)+xbc*vbcbg
elseif(kcomp.eq.5) then 
!        Sulfuric acid:
   xbg=xs   ! this is the correct value for H2SO4
!test         xbg=xa   ! this gives hygroscopicity for ammonium sulfate instead of H2SO4 (just for testing & plotting purposes)
elseif(kcomp.eq.6.or.kcomp.eq.7) then 
!        Mineral dust:
   xbg=xdst
elseif(kcomp.eq.8.or.kcomp.eq.9.or.kcomp.eq.10) then 
!        Sea-salt:
   xbg=xss
endif 

!     Hygroscopicity x for internally mixed aerosol is calculated by using the 
!     volume mixing assumprion, based on background aerosol, sulfate, soot and oc.
!     note: internally mixed sulphate is here assumed to be ammoniumsulfate,
!     except for mode 1-4, where all SO4 is H2SO4 instead.
if(kcomp.ge.1.and.kcomp.le.10) then
 if(itot.eq.0) then
   x=xbg
 else    ! internal mixture   (Note:  Coating assumptions could have been applied here!)
   x=(1.0-vsk(i)-vbck(i)-vock(i))*xbg &
     &    +vsk(i)*(faq*xa+(1.0-faq)*xs)+vbck(i)*xbc+vock(i)*xoc 
 endif 
!     only sulfate or soot:
else 
  write(*,*) 'kcomp = 1-10 only'
  stop
endif

return
end  

