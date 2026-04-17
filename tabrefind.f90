      subroutine tabrefind (kcomp, ib, xlam, cref) 

c **********************************************************************************
c     Created by Alf Kirkevåg.
c **********************************************************************************

c      Here wavelength dependent complex rafractive indices (cref) 
c      are found from tabulated values for each aerosol component. 

      use aerotab_config
      implicit none

      CHARACTER*256 :: fname
      INTEGER  j, kcomp, ib, iband
      REAL     xlam(31), lam, lamg, nr, nrg, ni, nig
      COMPLEX  crin, cref(5,31)

!DiBagio-test+
      INTEGER  ilam, ist
      REAL     lambda(601)
      REAL     nrl(19,601), nil(19,601), nrla(601), nila(601)
!test-
      
c     initializing cref-array:
        do iband = 1, 31
      do j=1,5
        cref(j,iband) = 0.0
      enddo
        enddo 

        do iband = 1, ib

      do 300 j=1,5

c     Refractive indices for background aerosol components (internal mixing
c     is taken into account separately in refind.f for bacground modes which
c     consist of two constituents): 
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
           goto 300
         endif
c      Refractive indices for added components to be internally mixed 
c      with the background aerosol:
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
 100   read(10,*) lam, nr, ni
       if(lam.gt.xlam(iband)) then
         cref(j,iband)=
     $  (1e0,0e0)*(xlam(iband)*(nr-nrg)+(nrg*lam-nr*lamg))/(lam-lamg)
     $ -(0e0,1e0)*(xlam(iband)*(ni-nig)+(nig*lam-ni*lamg))/(lam-lamg)
         goto 200
       else           
         lamg=lam
         nrg=nr
         nig=ni
            goto 100
       endif
 200   close(10)
 
 300  continue

        enddo ! iband


      goto 400  
!test+ Di Bagio et al. (2017)
      do ist=1,19
       if(ist.eq.1) then
      fname = TRIM(input_dir)//'CRI_results_Tunisia.txt'
       elseif(ist.eq.2) then
      fname = TRIM(input_dir)//'CRI_results_Taklimakan.txt'
       elseif(ist.eq.3) then
      fname = TRIM(input_dir)//'CRI_results_SaudiArabia.txt'
       elseif(ist.eq.4) then
      fname = TRIM(input_dir)//'CRI_results_Patagonia.txt'
       elseif(ist.eq.5) then
      fname = TRIM(input_dir)//'CRI_results_Niger.txt'
       elseif(ist.eq.6) then
      fname = TRIM(input_dir)//'CRI_results_Namib-2.txt'
       elseif(ist.eq.7) then
      fname = TRIM(input_dir)//'CRI_results_Namib-1.txt'
       elseif(ist.eq.8) then
      fname = TRIM(input_dir)//'CRI_results_Morocco.txt'
       elseif(ist.eq.9) then
      fname = TRIM(input_dir)//'CRI_results_Mauritania.txt'
       elseif(ist.eq.10) then
      fname = TRIM(input_dir)//'CRI_results_Mali.txt'
       elseif(ist.eq.11) then
      fname = TRIM(input_dir)//'CRI_results_Libya.txt'
       elseif(ist.eq.12) then
      fname = TRIM(input_dir)//'CRI_results_Kuwait.txt'
       elseif(ist.eq.13) then
      fname = TRIM(input_dir)//'CRI_results_Gobi.txt'
       elseif(ist.eq.14) then
      fname = TRIM(input_dir)//'CRI_results_Ethiopia.txt'
       elseif(ist.eq.15) then
      fname = TRIM(input_dir)//'CRI_results_Bodele.txt'
       elseif(ist.eq.16) then
      fname = TRIM(input_dir)//'CRI_results_Australia.txt'
       elseif(ist.eq.17) then
      fname = TRIM(input_dir)//'CRI_results_Atacama.txt'
       elseif(ist.eq.18) then
      fname = TRIM(input_dir)//'CRI_results_Arizona.txt'
       elseif(ist.eq.19) then
      fname = TRIM(input_dir)//'CRI_results_Algeria.txt'
       endif
      open(10, file=fname, status='old')
      read(10,*)
       do j=1,601
         read(10,*)  lambda(j), nrl(ist,j), nil(ist,j)
         write(66,*) lambda(j), nrl(ist,j)
         write(67,*) lambda(j), nil(ist,j)
       enddo
      close(10)
      enddo
      
      do j=1,601
         nrla(j)=0.0
         nila(j)=0.0
      enddo
      do ist=1,19
         do j=1,601
           nrla(j)=nrla(j)+nrl(ist,j) 
           nila(j)=nila(j)+nil(ist,j) 
         enddo            
      enddo ! ist
      do j=1,601
        nrla(j)=nrla(j)/19.0 
        nila(j)=nila(j)/19.0 
        write(68,*) lambda(j), nrla(j)
        write(69,*) lambda(j), nila(j)
        write(70,*) lambda(j), nrla(j), nila(j)
      enddo            
ctest- 400  write(*,*) 'Di Bagio-loop off'

 400  end










