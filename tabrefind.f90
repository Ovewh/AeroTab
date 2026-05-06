subroutine tabrefind (kcomp, ib, xlam, cref) 

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!      Here wavelength dependent complex rafractive indices (cref) 
!      are found from tabulated values for each aerosol component. 

use aerotab_config
use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_KIND_CL
implicit none

character(len=SHR_KIND_CL)        :: fname
integer(SHR_KIND_IN), intent(in)  :: kcomp, ib
integer(SHR_KIND_IN)              :: j, iband
real(SHR_KIND_R8), intent(in)     :: xlam(31)
real(SHR_KIND_R8)                 :: lam, lamg, nr, nrg, ni, nig
complex, intent(out)              :: cref(5,31)

!DiBagio-test+
integer(SHR_KIND_IN)  :: ilam, ist
real(SHR_KIND_R8)     :: lambda(601)
real(SHR_KIND_R8)     :: nrl(19,601), nil(19,601), nrla(601), nila(601)
!test-

!     initializing cref-array:
  do iband = 1, 31
do j=1,5
  cref(j,iband) = 0.0
enddo
  enddo 

  do iband = 1, ib

do j=1,5

!     Refractive indices for background aerosol components (internal mixing
!     is taken into account separately in refind.f for bacground modes which
!     consist of two constituents): 
 if(j.eq.1) then
   if(kcomp.eq.1.or.kcomp.eq.5) then
     fname = TRIM(input_dir)//'suso_gads.inp'
     open(10, file=fname, status='old') 
   elseif(kcomp.eq.2) then
     open(10, file=TRIM(input_dir)//'sot_bond.inp', status='old') 
   elseif(kcomp.eq.3.or.kcomp.eq.4) then
     fname = TRIM(input_dir)//'waso_gads.inp'
     open(10, file=fname, status='old') 
   elseif(kcomp.eq.6.or.kcomp.eq.7) then
      fname = TRIM(input_dir)//'mineral_nymix.inp'
      open(10, file=fname, status='old')
   elseif(kcomp.eq.8.or.kcomp.eq.9.or.kcomp.eq.10) then
     fname = TRIM(input_dir)//'ss_gads.inp'
     open(10, file=fname, status='old')
   else
     cycle
   endif
!      Refractive indices for added components to be internally mixed 
!      with the background aerosol:
 elseif(j.eq.2) then
   fname = TRIM(input_dir)//'suso_gads.inp'
   open(10, file=fname, status='old')
 elseif(j.eq.3) then
     open(10, file=TRIM(input_dir)//'sot_bond.inp', status='old') 
 elseif(j.eq.4) then
   fname = TRIM(input_dir)//'water_gads.inp'
   open(10, file=fname, status='old')
 elseif(j.eq.5) then ! assumed OC refractive index
   fname = TRIM(input_dir)//'waso_gads.inp'
   open(10, file=fname, status='old')
 endif

 lamg=0
 nrg=0
 nig=0

 read(10,*)
 read(10,*)
 read(10,*)
 read(10,*)
 read(10,*)
 do  ! read until wavelength bracket is found
   read(10,*) lam, nr, ni
   if(lam.gt.xlam(iband)) then
     cref(j,iband)= &
       &  (1e0,0e0)*(xlam(iband)*(nr-nrg)+(nrg*lam-nr*lamg))/(lam-lamg) &
       & -(0e0,1e0)*(xlam(iband)*(ni-nig)+(nig*lam-ni*lamg))/(lam-lamg)
     exit
   else
     lamg=lam
     nrg=nr
     nig=ni
   endif
 enddo
 close(10)

enddo  ! j=1,5

  enddo ! iband


end subroutine tabrefind










