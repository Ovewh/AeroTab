subroutine tabrefind (kcomp, ib, xlam, cref) 

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!      Here wavelength dependent complex rafractive indices (cref) 
!      are found from tabulated values for each aerosol component. 

use aerotab_config
use aerotab_refind_utils, only: table_lookup, ni_scale_factor
use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_KIND_CL
implicit none

character(len=SHR_KIND_CL)        :: fname
integer(SHR_KIND_IN), intent(in)  :: kcomp, ib
integer(SHR_KIND_IN)              :: j, iband
real(SHR_KIND_R8), intent(in)     :: xlam(31)
real(SHR_KIND_R8)                 :: lam, lamg, nr, nrg, ni, nig
real(SHR_KIND_R8)                 :: ni_scale, scale_bc, scale_oc, scale_du
real(SHR_KIND_R8), parameter      :: lambda_ref = 0.55_SHR_KIND_R8  ! AeroCom MMPPE reference wavelength (um)
complex, intent(out)              :: cref(5,31)

!DiBagio-test+
integer(SHR_KIND_IN)  :: ilam, ist
real(SHR_KIND_R8)     :: lambda(601)
real(SHR_KIND_R8)     :: nrl(19,601), nil(19,601), nrla(601), nila(601)
!test-

! AeroCom MMPPE optics perturbation: calibrate a uniform spectral scale
! factor once per kcomp so the table's value at lambda_ref matches
! cfg_rad_bc_ni/cfg_rad_oc_ni/cfg_rad_du_ni (sentinel <0 => scale = 1.0).
! table_lookup stores the imaginary part as -ni (same sign convention as
! cref below), so negate it back to a positive ni before using it as the
! reference value for the scale-factor ratio.
scale_bc = ni_scale_factor( &
   -aimag(table_lookup(TRIM(input_dir)//'sot_bond.inp', lambda_ref)), cfg_rad_bc_ni)
scale_oc = ni_scale_factor( &
   -aimag(table_lookup(TRIM(input_dir)//'waso_gads.inp', lambda_ref)), cfg_rad_oc_ni)
scale_du = ni_scale_factor( &
   -aimag(table_lookup(TRIM(input_dir)//'mineral_nymix.inp', lambda_ref)), cfg_rad_du_ni)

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
 ni_scale = 1.0_SHR_KIND_R8  ! sulfate/water/sea-salt slots are not MMPPE-perturbed
 if(j.eq.1) then
   if(kcomp.eq.1.or.kcomp.eq.5) then
     fname = TRIM(input_dir)//'suso_gads.inp'
     open(10, file=fname, status='old')
   elseif(kcomp.eq.2) then
     open(10, file=TRIM(input_dir)//'sot_bond.inp', status='old')
     ni_scale = scale_bc
   elseif(kcomp.eq.3.or.kcomp.eq.4) then
     fname = TRIM(input_dir)//'waso_gads.inp'
     open(10, file=fname, status='old')
     ni_scale = scale_oc
   elseif(kcomp.eq.6.or.kcomp.eq.7) then
      fname = TRIM(input_dir)//'mineral_nymix.inp'
      open(10, file=fname, status='old')
      ni_scale = scale_du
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
     ni_scale = scale_bc
 elseif(j.eq.4) then
   fname = TRIM(input_dir)//'water_gads.inp'
   open(10, file=fname, status='old')
 elseif(j.eq.5) then ! assumed OC refractive index
   fname = TRIM(input_dir)//'waso_gads.inp'
   open(10, file=fname, status='old')
   ni_scale = scale_oc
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
       & -(0e0,1e0)*ni_scale*(xlam(iband)*(ni-nig)+(nig*lam-ni*lamg))/(lam-lamg)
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










