
subroutine refind (lambda, i, ib, iband, cref, crin, kcomp, &
   vbcsol, vocsol, vssol, vasol, vw, vombg, vbcbg, &
   fki, r, rbcn, fracdim)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!      Wavelength dependent complex rafractive indices (crin) for 
!      internal mixing is computed according to the volume mixing 
!      approximation for relatively nonabsorbing components (sulfate
!      oc, sea-salt, dust and water), and Maxwell Garnetts mixing rule 
!      between the soot/BC and other components.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN
implicit none

integer(SHR_KIND_IN), intent(in)  :: i, ib, iband, kcomp
integer(SHR_KIND_IN)              :: j
real(SHR_KIND_R8), intent(in)     :: lambda, rbcn
real(SHR_KIND_R8), intent(in)     :: vbcsol(0:100), vocsol(0:100), vssol(0:100)
real(SHR_KIND_R8), intent(in)     :: vasol(0:100), vw(0:100)
real(SHR_KIND_R8), intent(in)     :: fki(-1:100), r(0:101), fracdim(0:100)
real(SHR_KIND_R8)                 :: vbcmix(0:100)
complex, intent(in)               :: cref(5,31)
complex, intent(out)              :: crin
complex                           :: crin0, crin2, crina
real(SHR_KIND_R8), intent(in)     :: vombg, vbcbg
complex                           :: crefbg
!
!     Take into account that the bacground aerosol (1) can be an internal mixture of two constituents:    
if(kcomp.eq.1) then
  crefbg=cref(1,iband)*(1-vombg)+cref(5,iband)*vombg    ! H2SO4 and OM (as SOA) internally mixed
!soa      elseif(kcomp.eq.4) then
!soa        crefbg=cref(1,iband)                      ! NB! hadde glemt å ta hensyn til BC-delen her!!!
!        crefbg=cref(1,iband)*(1-vbcbg)+cref(3,iband)*vbcbg   ! må dele opp annerledes når BC er i bakgr., se under
else
  crefbg=cref(1,iband)
endif
!soa
if(kcomp.ge.1.and.kcomp.le.10) then     ! BC in background should also be treated with MG!
!       Internal mixture of sulfate, soot/bc, oc and water with the background 
!       component (SO4, OC, BC, mineral or seasalt), where (tabrefind.f):
!       1=background, 2=sulfate, 3=BC, 4=water, 5=OC
 if(kcomp.eq.2) then  ! Aitken mode BC background
  crin0=(vssol(i)*cref(2,iband)+vocsol(i)*cref(5,iband) &    ! All internally mixed constituents except BC:
     &       +vw(i)*cref(4,iband)) &                              ! using the
     &       /(vssol(i)+vocsol(i)+vw(i))                         ! volume mixing rule.
  crina=crefbg                                             ! (only) BC in the background
  crin2=crin0*crin0*(crina*crina+2*crin0*crin0 &              ! All internally mixed constituents:
     &       +2*vasol(i)*(crina*crina-crin0*crin0)) &            ! using the
     &       /(crina*crina+2*crin0*crin0-vasol(i) &              ! Maxwell Garnett
     &       *(crina*crina-crin0*crin0))                         ! mixing rule.
!soa
 elseif(kcomp.eq.4) then  ! Aitken mode OM&BC background
  crin0=(vssol(i)*cref(2,iband)+vocsol(i)*cref(5,iband) &    ! All internally mixed constituents except BC:
     &       +vasol(i)*(1.0-vbcbg)*cref(5,iband) &               ! (non-BC background contribution)
     &       +vw(i)*cref(4,iband)) &                              ! using the
     &       /(vssol(i)+vocsol(i)+vasol(i)*(1.0-vbcbg)+vw(i))    ! volume mixing rule.
  crina=cref(3,iband)                                      ! BC (only in the background)
  crin2=crin0*crin0*(crina*crina+2*crin0*crin0 &              ! All internally mixed constituents:
     &       +2*vasol(i)*vbcbg*(crina*crina-crin0*crin0)) &      ! using the
     &       /(crina*crina+2*crin0*crin0-vasol(i)*vbcbg &        ! Maxwell Garnett
     &       *(crina*crina-crin0*crin0))                         ! mixing rule.
 else  ! non-BC background constituents
  crin0=(vssol(i)*cref(2,iband)+vocsol(i)*cref(5,iband) &    ! All internally mixed constituents except BC:
     &       +vasol(i)*crefbg+vw(i)*cref(4,iband)) &             ! using the
     &       /(vssol(i)+vocsol(i)+vasol(i)+vw(i))                ! volume mixing rule.
  crina=cref(3,iband)                                      ! Added BC (not BC in the background).
  crin2=crin0*crin0*(crina*crina+2*crin0*crin0 &              ! All internally mixed constituents:
     &       +2*vbcsol(i)*(crina*crina-crin0*crin0)) &           ! using the
     &       /(crina*crina+2*crin0*crin0-vbcsol(i) &             ! Maxwell Garnett
     &       *(crina*crina-crin0*crin0))                         ! mixing rule.
 endif
  crin=csqrt(crin2)
!test   testing volume mixing for kcomp=4:
!       if(kcomp.eq.4) then
!        crin = (vssol(i)*cref(2,iband)+vocsol(i)*cref(5,iband)
!     $       + vasol(i)*(1.0-vbcbg)*cref(5,iband)
!     $       + vasol(i)*vbcbg*cref(3,iband)
!     $       + vw(i)*cref(4,iband))                            
!     $       /(vssol(i)+vocsol(i)+vasol(i)+vw(i))
!       or alternatively (giving the same answer):
!        crin=vasol(i)*vbcbg*crina+(1.0-vasol(i)*vbcbg)*crin0
!       endif
!test
!        if(lambda.eq.0.5) then
!         write(36,*) r(i), real(crin0)
!         write(37,*) r(i), aimag(crin0)
!         write(38,*) r(i), real(crin)
!         write(39,*) r(i), aimag(crin)
!        endif
elseif(kcomp.eq.0) then
!       Internal mixture of soot and air within the fractal a-mode soot/BC 
  if(r(i).le.rbcn) then
    vbcmix(i)=1.0
  else
    vbcmix(i)=(rbcn/r(i))**(3.0-fracdim(i))
  endif
  crina=cref(3,iband)
  crin0=(1,0)
  crin2=crin0*crin0*(crina*crina+2*crin0*crin0 &
     &       +2*vbcmix(i)*(crina*crina-crin0*crin0)) &
     &       /(crina*crina+2*crin0*crin0-vbcmix(i) &
     &       *(crina*crina-crin0*crin0))
  crin=csqrt(crin2)
!vol        crin=vbcmix(i)*crina+(1.0-vbcmix(i))*crin0  ! volume mixing 
endif



end subroutine refind
