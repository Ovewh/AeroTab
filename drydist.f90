subroutine drydist(kcomp, Nnat, imini, imax, d, r, rk, &
     & logsk, logs0, rhob, bcint, pi, dndlrk, ntot, Ctot)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     Dry background mode size distribution, dndlrk (cm^-3), and dry background
!     aerosol contribution to the mass concentration Ctot (ug/m^3). 
!     Note: this calculation of Ctot does not take into account that the 
!     backrgound aerosol can be an internal mixture of two constituents.
!     This is compensated for (by scaling) in AeroTab.f. 

implicit none

INTEGER, intent(in)    :: kcomp, imini, imax
INTEGER                :: i
REAL, intent(in)       :: d, rk, logsk, Nnat, rhob, bcint, pi, logs0
REAL, intent(out)      :: ntot, Ctot
REAL, intent(in)       :: r(0:100)
REAL, intent(out)      :: dndlrk(0:100)
REAL                   :: nk, dCtot

ntot=0.0
do i=0,imax
  nk=(1.0/logsk)*exp(-0.5*(log10(r(i)/rk)/logsk)**2.0)
  dndlrk(i)=Nnat*nk/sqrt(2.0*pi)
  ntot=ntot+dndlrk(i)*d
enddo

Ctot=0.0
if(kcomp.ne.0) then
  do i=imini,imax  
!tst         if(r(i).ge.1.25) then  ! amount larger than 2.5um in diameter 
    dCtot=1.0e-3*(4.0*pi/3.0)*r(i)**3.0*(rhob*dndlrk(i))*d  
    Ctot=Ctot+dCtot
!          write(*,*) 'r, Ctot =', r(i), Ctot
!tst         endif
  enddo
else
  dCtot=Nnat/(3e3*logs0/(sqrt(8.0*pi)*bcint))
  Ctot=Ctot+dCtot
endif

return
end 
