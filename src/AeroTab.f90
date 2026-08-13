
program AeroTab   ! Program for making Aerosol look-up tables for CAM5-Oslo

! **********************************************************************************
!     Created by Alf Kirkevåg. The code is originally based on the method developed 
!     and described by Kirkevåg, A., Iversen, T., and Dahlback, A. (1999): On radiative 
!     effects of black carbon and sulphate aerosols. Atmos. Environ. 33, 2621-2635, and
!     Kirkevåg, A., and Iversen, T. (2002): Global direct radiative forcing by process-
!     parameterized aerosol optical properties. J. Geophys. Res. 107, 10.1029/2001JD000886     
! **********************************************************************************
!
!     This program defines initial size distributions (at the point of emission) 
!     and microphysical properties, such as hygroscopicity and wevelength dependent 
!     refractive indices, then calculates the modified aerosol size distributions 
!     after aerosol processing (aging and hygroscopic growth), and finally calculates
!     the gross aerosol optical properties or dry size parameters for lognormal fits
!     to the generally non-lognormal modified size distributions, all as functions
!     added concentrations of internally mixed BC, OC and sulfate from different
!     microphysical processes, and anbient relative humidity (for the optics). The
!     output is a range of look-up tables (*.out) for use in CAM6-Nor (with only some
!     CAM-Oslo/CAM4-Oslo and most CAM5.3-Oslo functionality retained). 
!
!     References for CAM-Oslo (based on CAM3):
!     Kirkevåg, A., Iversen, T., Seland, Ø., Debernard, J.B., Storelvmo, T., and 
!      Kristjánsson, J.E. (2008) Aerosol-cloud-climate interactions in the climate 
!      model CAM-Oslo. Tellus, 60A, 492-512.
!     Seland, Ø., T. Iversen, A. Kirkevåg, and T. Storelvmo (2008) Aerosol-climate 
!      interactions in the CAM-Oslo atmospheric GCM and investigations of associated 
!      shortcomings. Tellus, 60A, 459-491.
!     Reference for CAM4-Oslo (based on CAM4):
!     Kirkevåg, A., T. Iversen, Ø. Seland, C. Hoose, J. E. Kristjánsson, H. Struthers, 
!      A. Ekman, S. Ghan, J. Griesfeller, D. Nilsson, and M. Schulz: Aerosol-climate 
!      interactions in the Norwegian Earth System Model - NorESM1-M, Geosci. Model Dev., 
!      6, 207-244, doi:10.5194/gmd-6-207-2013, 2013. 
!     References for CAM5.3-Oslo (based on CAM5.3):
!     Kirkevåg, A., A. Grini, D. Olivié, Ø. Seland, K. Alterskjær, M. Hummel,
!      I. H. H. Karset, A. Lewinschal, X. Liu, R. Makkonen, I. Bethke, J. Griesfeller,
!      M. Schulz, T. Iversen: A production-tagged aerosol module for Earth system models,
!      OsloAero5.3 – extensions and updates for CAM5.3-Oslo, Geosci. Model Dev., 11,
!      3945-3982, https://doi.org/10.5194/gmd-11-3945-2018, 2018.      
!     References for CAM6-Nor (based on CAM6):
!     Seland et al. (submitted to GMD) and Olivie et al (in prep.), and
!     Kirkevåg (2020): AeroTab user guide (a techinical report).     
! ===================================================================================
!
!     Notes on the most recent code development from CAM5.3-Oslo to CAM6-Nor, see
!     Olivie et al (in prep.) or Kirkevåg (2020) for full references:
!     In the Mie calculations for mineral dust (DU) optical properties in CAM5.3-Oslo,
!     the assumed complex refractive index was that of Hess et al. (1998) (OPAC) for
!     all wavelengths, λ. For wavelengths between 3 and 15μm we now use the multi-site
!     mean from Di Biagio et al. (2017). In lack of other (spectrally complete) updated
!     observation data, we keep the OPAC values at λ > 15μm as in CAM5.3-Oslo. To be able
!     to cover the whole SW wavelength range we make use of a composite of updated
!     observation data for the real (nr) and imaginary part (ni) of the refractive index:
!     Haapanala et al (2012) for λ ≤ 0.29μm and in the range 1.05μm ≤ λ ≤ 2.64μm; Shettle
!     and Fenn (1979) for nr and Colarco et al.(2002) (Dakar values) for ni in the range
!     0.331μm ≤ λ ≤ 0.36μm; Duboviket al. (2002) (Bahrain, Solar Village, Cape Verde)
!     for λ= 0.44μm and in therange 0.67μm ≤ λ ≤ 1.02μm; Shettle and Fenn (1979) for nr
!     and Kim et al.(2011) for ni for λ = 0.55. Between bands and wavelengths mentioned
!     but not covered by the above, refractive indices are found by use of linear
!     interpolation.
!
!     A new feature as of February 2020 is the optional simplified treatment of how size
!     distributions change as they age and grow by hygroscopic swelling. This AeroTab
!     light  version (light=.true.) is the same as the standard version except for the 3
!     subroutines conteqlight.f, rhsublight.f and modetilp-light.f, which replace the
!     standard code files conteq.f, rhsub.f and modetilp.f. The simplifying assumptions
!     are that all internal mixing is here homogeneous with respect to size (within a mixture/
!     mode, kcomp), regardless of production mechanism, and that the modified number size
!     distributions including growth remain log-normal. As in the aerosol microphysics schemes
!     in CESM (e.g. MAM3), we let the median modal radius change while keeping the standard
!     deviation constant. This is described in more detail in the "AeroTab user guide" found
!     at the NorESM github documentions repository.      
! ===================================================================================

use shr_kind_mod, only: SHR_KIND_IN, SHR_KIND_R8, SHR_KIND_CL, SHR_CONST_PI, SHR_CONST_E, SHR_CONST_EPS
use aerotab_config
use aerotab_logging
use omp_lib

implicit none

INTEGER(SHR_KIND_IN)  kcom, iband, ifile
INTEGER(SHR_KIND_IN)  i, imax, imini, imaxi, is, icl, ib, ibcam, ictot, kcomp, &
     & kc, ksol, itot, ifbc, ifac, ifaq, irelh, iopt, ismolar, &
     & ismolarh, irh, itilp, ifombg, ifbcbg, icomp
INTEGER(SHR_KIND_IN) irelh1, irelh2, ictot1, ictot2, ifac1, &
     & ifac2, ifbc1, ifbc2, ifaq1, ifaq2, ictote, ictote1, ictote2, &
     & ifombg1, ifombg2, ifbcbg1, ifbcbg2
REAL(SHR_KIND_R8) r(0:100), rp(0:100), fki(-1:100), fracdim(0:100), &
     & dndlrk0(0:100), dndlrk(0:100), dndlrkny(0:100), &
     & vbci(0:100), voci(0:100), vsi(0:100), vai(0:100), vssol(0:100), &
     & vbcsol(0:100), vocsol(0:100), vasol(0:100), vw(0:100) 
REAL(SHR_KIND_R8) rk, rkny, rknywet, r0, rbcn, rcoag, d, ntot, Nnatk, Nnat, &
     & fcondk, fcoagk, faqk, logsk, logs0, &
     & rhos, rhosv, rhoc2, rhobc, rhooc, rhob, rhow, th, mfv, diff, &
     & Cac, Cabc, Caoc, Cas1, Cas2, Cas3, Caso4, Ctot, Cdry, dCtot, cat, &
     & fac, fabc, faq, rh, numb, bcint, cintbg, &
     & cintsu, cintsc, cintsa, cintbc, cintoc, cintbg05, cintsu05, &
     & cintsc05, cintsa05, cintbc05, cintoc05, cintbg125, cintsu125, &
     & cintsc125, cintsa125, cintbc125, cintoc125, aaero, aaeros, &
     & aaerol, vaero, vaeros, vaerol, bclt05, bcgt125, lambda, alpha, &
     & fombg, vombg, fbcbg, vbcbg, eps
REAL(SHR_KIND_R8) frombg(6), frbcbg(6)
REAL(SHR_KIND_R8) catote(16), catot(6), frac(6), frabc(6), fraq(6), relh(10)
REAL(SHR_KIND_R8) omega(31), gass(31), bext(31), babs(31), kext(31)
REAL(SHR_KIND_R8) xlam(31), xlami(32), xlamb(31), xlame(31), &
     & fband(31), fb(16)
REAL(SHR_KIND_R8) Ctot0, Dm(0:100), Dmp(0:100), K12(0:101), Kp12(0:101), &
     & K12oc(0:101), Kp12oc(0:101), K12so4(0:101), Kp12so4(0:101), &
     & Ctotnull                               
REAL(SHR_KIND_R8) rcoag_so4n, rcoag_bcn, rcoag_ocn
REAL(SHR_KIND_R8) xbc, xdst, xoc, xs, xa, xss, rhda, rhca, rhdss, rhcss
REAL(SHR_KIND_R8) diffsoa, thsoa, mfvsoa, Dmsoa(0:100), Dmpsoa(0:100)
REAL(SHR_KIND_R8) pi, e, testnumb 
LOGICAL light, lightconteq, lightrhsub, extradiag
character(len=200) :: logmsg
COMPLEX cref(5,31)

!     Per-irelh scratch output units/files. Since irelh is the only
!     parallelized loop (see OMP PARALLEL DO below), each irelh thread
!     writes its rows to its own scratch file instead of contending on a
!     shared unit; a serial pass after the parallel loop then appends the
!     scratch files, in irelh order, onto the real kcomp*/lwkcomp*/aerocomk*
!     output units. This keeps row order deterministic regardless of which
!     thread happens to finish first.
INTEGER(SHR_KIND_IN) unit_kcomp, unit_aerocom, real_kcomp_unit, scratch_unit, scratch_ios
CHARACTER(LEN=SHR_KIND_CL) scratch_kcomp_fname, scratch_aerocom_fname
CHARACTER(LEN=1024) scratch_line

!     Assumed radius for coagulating (fine mode) particles in um  
!o      PARAMETER (rcoag_so4n = 0.0118)  ! rk for kcomp=1
!o      PARAMETER (rcoag_bcn  = 0.0118)  ! rk for kcomp=2
!o      PARAMETER (rcoag_ocn  = 0.04)    ! rk for kcomp=3

!     Do not modify the following input:
!     number of iterations in the Smolarkiewicz advection scheme, ismolar, and
!     a different ismolarh for hygroscopic growth than for dry distributions:

!     No aportioning between modes (i.e., all material is added onto the same mode): 
!     (this is relevant to modify only when this code is part of a larger multimodal
!     scheme, i.e. for distribution of internally mixed mass onto more than one mode
!     at the time. The offline code for a multimodal scheme does has not been updated,
!     and is not part of this package).      

!     Initialize configuration from namelist
call aerotab_config_init('aerotab.nml')
log_level = cfg_log_level
call log_open()
call aerotab_config_print(log_unit)

!     Set parameters from configuration
rcoag_so4n = cfg_rcoag_so4n
rcoag_bcn = cfg_rcoag_bcn
rcoag_ocn = cfg_rcoag_ocn
ismolar = cfg_ismolar
ismolarh = cfg_ismolarh
Nnatk = cfg_Nnatk
fcondk = cfg_fcondk
fcoagk = cfg_fcoagk
faqk = cfg_faqk
pi = SHR_CONST_PI
e = SHR_CONST_E
eps = SHR_CONST_EPS

!     Modify the following input to create different sets of look-up tables:      
!     **************************************************************************
!     Let iopt=1 for optics tables, or iopt=0 for size distribution calculations 
!     (used in CCN activation in CAM4/5-Oslo and CAM6-Nor with prognostic CDNC):
iopt = output_opts%iopt
!     Lognormal mode fitting (itilp=1, iopt=0) --> logntilp*.out, or not:
itilp = output_opts%itilp  
!     Outout for iopt=1 --> lwkcomp*.out or kcomp*.out, aerodryk*.out, 
!     aerocomk*.out, and nkcomp*.out (for size distributions for all RH).
!     SW: ib=29 (ave.=>12) (CAMRT), or
!     SW: ib=31 (ave.=>14) (RRTMG) (Added November 2013), or
!     LW: ib=19 (ave.=>16) (RRTMG) (Added November 2013):
ib = output_opts%ib
!     Use AeroTab light version (light=.true.) or the standard CMIP6 version?
light = output_opts%light
!     Take out extra diagnistics for inspection of number and volume size
!     distributions and optical parameters?
!      extradiag=.true.
extradiag = output_opts%extradiag
!     **************************************************************************

write(*,'(A,A)') 'AeroTab: log -> ', TRIM(log_filename)
write(*,'(A,I0,A,I0)') 'irelh: ', cfg_irelh1, ' to ', cfg_irelh2
write(*,'(A,I0)') 'ib = ', ib
write(*,'(A,11I3)') 'kcomps:', kcomp_list(1:nkcomp)
write(*,'(A,I0,A)') 'OpenMP: running with up to ', omp_get_max_threads(), ' thread(s)'

!     Initialization and calculations of look-up tables starts here...       

if(ib.eq.29) then
    write(*,*) &
     & 'Note: for aerocomk*.out, aerodryk*.out or SW RRTMG, use ib=31'    
endif

!     Define spectral bands and spectral solar fluxes (at TOA) to be used 
!     in Chandrasekhar averaging of the optical parameters (in sizemie):
call specbands(ib, xlami, xlam, xlamb, xlame, fband, fb, ibcam)

!     Define constants and parameters for calculations of size distributions:
call constsize(d, imax, imaxi, r, rp, r0, rbcn, logs0, &
     & rhobc, rhooc, rhos, rhosv, rhoc2, rhow, &
     & bcint, fracdim, diff, th, mfv, diffsoa, thsoa, mfvsoa)

!     The main loop over aerosol mode number for background modes, kcomp=1,10, 
!     plus kcomp=0, for the fractal BC(ac) mode (use itot=0). For this mode no 
!     lognormal mode fitting is needed: it is assumed to be hydrophobic and 
!     therefore not giving any CCN or CDNC contribution.  

do icomp = 1, nkcomp
  kcomp = kcomp_list(icomp)
  write(*,'(A,I0,A,I0,A,I0,A)') '--- kcomp=', kcomp, ' (', icomp, '/', nkcomp, ') ---'

 if(kcomp.eq.0) then
    itot = 0     ! not subject to added mass by condensation etc.
 else
    itot = 1     ! subject to added mass by condensation etc.
 endif

!     Set parameters for prescribed initial dry lognormal size distributions,
!     and define the arrays for the input parameters to the look-up tables:
call modepar(kcomp, ksol, imini, Nnat, rk, logsk, rhosv, rhob, &
     & frombg,frbcbg,catot, catote, relh, frac, frabc, fraq, alpha)

!     Calculate dry background mode size distribution, dndlrk0, and 
!     dry aerosol contribution to mass concentration, Ctot0 (ug/m^3):
call drydist(kcomp, Nnat, imini, imax, d, r, rk, &
     & logsk, logs0, rhob, bcint, dndlrk0, ntot, Ctot0)

Ctotnull=Ctot0

!     Diffusion and coagulation coeffecients for the respective background
!     mode are then calculated. We here assume that the n/Aitken-modes which 
!     coagulate on a background mode are all monodisperse.
!
!     Diffusion coefficients Dm for H2SO4:
call condsub (r, imax, diff, mfv, th, alpha, Dm)     
call condsub (rp, imax, diff, mfv, th, alpha, Dmp)     
!     Diffusion coefficients Dm for SOA:
call condsub (r, imax, diffsoa, mfvsoa, thsoa, alpha, Dmsoa)     
call condsub (rp, imax, diffsoa, mfvsoa, thsoa, alpha, Dmpsoa)     
!     Coagulation coefficients K12 for H2SO4:
call coagsub (r, imax, rcoag_so4n, rhob, rhosv, K12so4)   
call coagsub (rp, imax, rcoag_so4n, rhob, rhosv, Kp12so4)   
!     Coagulation coefficients K12 for BC:
call coagsub (r, imax, rcoag_bcn, rhob, rhobc, K12)   
call coagsub (rp, imax, rcoag_bcn, rhob, rhobc, Kp12)   
!     Coagulation coefficients K12 for OC:
call coagsub (r, imax, rcoag_ocn, rhob, rhooc, K12oc)   
call coagsub (rp, imax, rcoag_ocn, rhob, rhooc, Kp12oc)   

!     Wavelength dependent complex rafractive indices (cref) 
!     are found from tabulated values for each aerosol component:
call tabrefind (kcomp, ib, xlam, cref)

!     Aerosol hygroscopicities for max RH in the look-up tables (LUT),
!     for use as info in the header of each LUT:
rh=relh(10)
call hygro (rh, xbc, xdst, xoc, xs, xa, xss, &
     &                      rhda, rhca, rhdss, rhcss)

!     Open output files for use in CAM-Oslo:
call openfiles(kcomp,iopt,ib,extradiag)

!     openfiles opens unit 9000 for kcomp*.out (ib=31 or 29) or unit 9009
!     for lwkcomp*.out (ib=19) -- exactly one of the two, per the ib.ne.19 /
!     ib.eq.19 gating in openfiles.f90. Scratch files for the kcomp/lwkcomp
!     LUT are concatenated onto whichever of these is actually open.
if(ib.eq.19) then
  real_kcomp_unit = 9009
else
  real_kcomp_unit = 9000
endif

!     Add header info for all look-up tables for each kcomp:
call tableinfo (kcomp, xbc, xdst, xoc, xs, xa, xss, relh, &
     & frombg, frbcbg, catote, catot, frac, frabc, fraq, ib, ibcam, &
     & itilp)


!          Loop bounds for look-up table index loops (configurable via aerotab.nml &loop_bounds)
          irelh1  = cfg_irelh1
          irelh2  = cfg_irelh2

          ifombg1 = cfg_ifombg1
          ifombg2 = cfg_ifombg2

          ifbcbg1 = cfg_ifbcbg1
          ifbcbg2 = cfg_ifbcbg2

          ictot1  = cfg_ictot1
          ictot2  = cfg_ictot2

          ictote1 = cfg_ictote1
          ictote2 = cfg_ictote2

          ifac1   = cfg_ifac1
          ifac2   = cfg_ifac2

          ifbc1   = cfg_ifbc1
          ifbc2   = cfg_ifbc2

          ifaq1   = cfg_ifaq1
          ifaq2   = cfg_ifaq2

!               Do not edit the following (default) input values! (it's safer to edit the do loops)
          if(iopt.eq.0) then  ! no RH loop, w e only need the new dry aerosol sizes
           irelh1 = 1
           irelh2 = 1
          endif
          if(kcomp.ne.1.or.itilp.eq.1) then  ! no OM (as SOA) internally mixed in the background
           ifombg1 = 1
           ifombg2 = 1
          endif
          if(kcomp.ne.4) then  ! no BC internally mixed in the background
           ifbcbg1 = 1
           ifbcbg2 = 1
          endif
          if(kcomp.eq.0) then  ! no internal mixing here
           ifac1  = 1
           ifac2  = 1
           ifbc1  = 1
           ifbc2  = 1
           ifaq1  = 1
           ifaq2  = 1
           ictote1= 1
           ictote2= 1
           ictot1 = 1   
           ictot2 = 1
          elseif(kcomp.ge.1.and.kcomp.le.3) then  ! no BC coagulation or cloud processing here 
           ifbc1  = 1
           ifbc2  = 1
           ifaq1  = 1
           ifaq2  = 1
           ictot1 = 1   
           ictot2 = 1
          elseif(kcomp.eq.4) then  ! background is OC and BC, and all added carbonaceous 
           ifbc1  = 1              ! comes as SOA (fac=SOA/(SOA+Sulfate) added).
           ifbc2  = 1              ! BC and OC is homogeneously mixed (wrt. r) in the 
           ictot1 = 1              ! background. Added SO4 and SOA are distributed     
           ictot2 = 1              ! according to D'(r) or r>rc (for sulfate), however. 
          else
           ictote1= 1   
           ictote2= 1 
          endif  ! kcomp
          if(itilp.eq.1) then      ! there is no fombg or fbcbg (size) dependency for itilp=1
           ifombg1 = 1
           ifombg2 = 1
           ifbcbg1 = 1
           ifbcbg2 = 1
          endif

!             Loop over RH and all process-specific indices. For manual changes below,
!             note that not all combinations are allowed (or taken into account, see above)                 


!$OMP PARALLEL DO DEFAULT(SHARED) FIRSTPRIVATE(Ctot0) &
!$OMP   PRIVATE(ifombg, ifbcbg, ictot, ictote, ifac, ifbc, ifaq) &
!$OMP   PRIVATE(rh, xbc, xdst, xoc, xs, xa, xss, rhda, rhca, rhdss, rhcss) &
!$OMP   PRIVATE(fombg, vombg, fbcbg, vbcbg) &
!$OMP   PRIVATE(Cac, Cas1, Cas2, Cas3, Cabc, Caoc, Caso4) &
!$OMP   PRIVATE(fac, fabc, faq, dCtot, Ctot, Cdry, cat, numb) &
!$OMP   PRIVATE(cintbg, cintsc, cintsa, cintbc, cintoc) &
!$OMP   PRIVATE(cintbg05, cintsc05, cintsa05, cintbc05, cintoc05) &
!$OMP   PRIVATE(cintbg125, cintsc125, cintsa125, cintbc125, cintoc125) &
!$OMP   PRIVATE(cintsu, cintsu05, cintsu125) &
!$OMP   PRIVATE(aaero, aaeros, vaero, vaeros, aaerol, vaerol) &
!$OMP   PRIVATE(bclt05, bcgt125, rkny, rknywet, logmsg) &
!$OMP   PRIVATE(dndlrkny, dndlrk) &
!$OMP   PRIVATE(vsi, vbci, voci, vai) &
!$OMP   PRIVATE(vssol, vbcsol, vocsol, vasol, vw, fki) &
!$OMP   PRIVATE(omega, gass, bext, babs, kext) &
!$OMP   PRIVATE(unit_kcomp, unit_aerocom, scratch_kcomp_fname, scratch_aerocom_fname) &
!$OMP   SCHEDULE(DYNAMIC)
         do irelh = irelh1, irelh2
!              do irelh = 1,1
!$OMP CRITICAL (aerotab_stdout)
         write(*,'(A,I0,A,I0)') '  irelh=', irelh, '/', irelh2
!$OMP END CRITICAL (aerotab_stdout)

!              relative humidity:
         rh=relh(irelh)

!              Open this irelh's private scratch LUT files (see comment
!              on the unit_kcomp/unit_aerocom declarations above):
         if(iopt.eq.1) then
           unit_kcomp   = 20000 + irelh
           unit_aerocom = 20100 + irelh
           write(scratch_kcomp_fname,  '(A,I0,A,I0)') '.aerotab_scratch_kcomp',   kcomp, '_', irelh
           write(scratch_aerocom_fname,'(A,I0,A,I0)') '.aerotab_scratch_aerocom', kcomp, '_', irelh
           open(unit_kcomp,   file=TRIM(scratch_kcomp_fname),   status='replace')
           open(unit_aerocom, file=TRIM(scratch_aerocom_fname), status='replace')
         endif

!X              extra test loop for hygroscopic growth plots (with e.g. irelh=1,1 in the loop above)
!                do 540 irh=1,99,2
!                rh=0.01*real(irh)
!                or 
!                do 540 irh=1,199
!                rh=0.005*real(irh)
!X

!               calculate/define aerosol hygroscopicities (RH dependent) 
!               and points of deliquescence & crystallisation: 
          call hygro (rh, xbc, xdst, xoc, xs, xa, xss, &
     &                      rhda, rhca, rhdss, rhcss)

        do ifombg = ifombg1, ifombg2
!              do ifombg = 1,1
         if(ifombg.gt.1.and.kcomp.ne.1) then
           write(*,*) "Error: ifombg > 1 only for kcomp=1"
           call log_write(LOG_INFO, 'AeroTab', 'Error: ifombg > 1 only for kcomp=1')
           stop
         endif

        do ifbcbg = ifbcbg1, ifbcbg2
!              do ifbcbg = 1,1
         if(ifbcbg.gt.1.and.kcomp.ne.4) then
           write(*,*) "Error: ifbcbg > 1 only for kcomp=4"
           call log_write(LOG_INFO, 'AeroTab', 'Error: ifbcbg > 1 only for kcomp=4')
           stop
         endif


      do ictot  = ictot1, ictot2
!            do ictot = 1,1
      do ictote = ictote1, ictote2
!           do ictote = 1,1
       if(ictote.gt.1.and.(kcomp.eq.0.or.kcomp.gt.4)) then
         write(*,*) "Error: ictote > 1 only for kcomp=1-4"
         call log_write(LOG_INFO, 'AeroTab', 'Error: ictote > 1 only for kcomp=1-4')
         stop
       endif
       if(ictot.gt.1.and.(kcomp.le.4)) then
         write(*,*) "Error: ictot > 1 only for kcomp>4"
         call log_write(LOG_INFO, 'AeroTab', 'Error: ictot > 1 only for kcomp>4')
         stop
       endif

    do ifac = ifac1, ifac2
!          do ifac = 1,1
     if(ictot.gt.1.and.(kcomp.le.4)) then
       write(*,*) "Error: ifac > 1 only for kcomp>4"
       call log_write(LOG_INFO, 'AeroTab', 'Error: ifac > 1 only for kcomp>4')
       stop
     endif


  do ifbc = ifbc1, ifbc2
!        do ifbc = 1,1
   if(ictot.gt.1.and.(kcomp.le.4)) then
     write(*,*) "Error: ifbc > 1 only for kcomp>4"
     call log_write(LOG_INFO, 'AeroTab', 'Error: ifbc > 1 only for kcomp>4')
     stop
   endif

do ifaq = ifaq1, ifaq2
!      do ifaq = 1,1
  if(ictot.gt.1.and.(kcomp.le.3)) then
    write(*,*) "Error: ifaq > 1 only for kcomp>3"
    call log_write(LOG_INFO, 'AeroTab', 'Error: ifaq > 1 only for kcomp>3')
    stop
  endif

!     Run-log output
if(kcomp.eq.1) then
 write(logmsg,*) 'kcomp,irelh,ifombg,ictote,ifac=', &
     & kcomp,irelh,ifombg,ictote,ifac
elseif(kcomp.ge.1.and.kcomp.le.3) then
 write(logmsg,*) 'kcomp,irelh,ictote,ifac=',kcomp,irelh,ictote,ifac
elseif(kcomp.eq.4) then
 write(logmsg,*) 'kcomp,irelh,ifbcbg,ictote,ifac,ifaq=', &
     & kcomp,irelh,ifbcbg,ictote,ifac,ifaq
else
 write(logmsg,*) 'kcomp,irelh,ictot,ifac,ifbc,ifaq=', &
     & kcomp,irelh,ictot,ifac,ifbc,ifaq
endif
call log_write(LOG_INFO, 'AeroTab', logmsg)

!X     extra test loop for hygroscopic growth (with e.g., irelh=1,1 in the loop above)
!      do 540 irh=1,99
!      rh=0.01*real(irh)
!      do 540 irh=1,199
!      rh=0.005*real(irh)
!X

!     Basic input parameters to the table calculations:

!     Concentrations (ug/m^3, per background particle/cm^3) of internally mixed 
!     SO4, BC and OC. Cas1, Cas2, Cas3 and Caso4 is internally mixed SO4 from 
!     condensation (H2SO4), coagulation (H2SO4), cloud processing ((NH4)2SO4) 
!     and all of the above, respectively. Cabc and Caoc is all internally mixed 
!     BC and OC (from coagulation), respectively.
  Cas1=1.e-40 
  Cas2=1.e-40 
  Cas3=1.e-40
  Cabc=1.e-40
  Caoc=1.e-40
  if(kcomp.ge.1.and.kcomp.le.4) then
    Cac=frac(ifac)*catote(ictote)         !  added Carbonaceous from condensation (SOA)
  else
    Cac=frac(ifac)*catot(ictot)           !  added Carbonaceous from condensation (SOA) and coagulation 
  endif
  Cabc=frabc(ifbc)*Cac                    !  added BC from coagulation 
  if(Cabc.lt.1.e-40) Cabc=1.e-40  
  Caoc=(1.0-frabc(ifbc))*Cac              !  added OC from condensation and coagulation
  if(Caoc.lt.1.e-40) Caoc=1.e-40
  if(kcomp.ge.1.and.kcomp.le.4) then
    Caso4=(1.0-frac(ifac))*catote(ictote) !  added Sulfate from condensation (H2SO4)
  else
    Caso4=(1.0-frac(ifac))*catot(ictot)   !  added Sulfate from condensation and coagulation (H2SO4) and wet phase ((NH4)2SO4)
  endif
  if(Caso4.lt.1.e-40) Caso4=1.e-40        
  if(kcomp.ge.1.and.kcomp.le.4) then
    Cas1=(1.0-fraq(ifaq))*Caso4           !  added Sulfate from condensation (H2SO4)
    Cas2=1.e-40                           !  lump coagulation with condensation for these modes
  else
    Cas1=1.e-40                           !  lump condensation with coagulation for these modes
    Cas2=(1.0-fraq(ifaq))*Caso4           !  added Sulfate from coagulation (H2SO4)
  endif
  Cas3=fraq(ifaq)*Caso4                   !  added Sulfate from wet phase production ((NH4)2SO4)
  if(Cas1.lt.1.e-40) Cas1=1.e-40
  if(Cas2.lt.1.e-40) Cas2=1.e-40
  if(Cas3.lt.1.e-40) Cas3=1.e-40

Caso4=Cas1+Cas2+Cas3                      !  Total added sulfate mass (H2SO4 and (NH4)2SO4)
faq=fraq(ifaq)                            !  Wet-phase mass fraction (as (NH4)2SO4) of added sulfate 
fac=frac(ifac)                            !  Carbonaceous mass fraction of total added mass
fabc=frabc(ifbc)                          !  BC mass fraction of added carbonaceous mass
fombg=frombg(ifombg)                      !  OM mass fraction in the background (SOA and H2SO4) for kcomp=1
vombg=1.0/(1.0+(1.0-fombg)/(fombg*rhosv/rhooc+eps)) !  OM volume fraction in background for kcomp=1
fbcbg=frbcbg(ifbcbg)                      !  BC mass fraction in the background (OC and BC) for kcomp=4  
vbcbg=1.0/(1.0+(1.0-fbcbg)/(fbcbg*rhooc/rhobc+eps)) ! BC volume fraction in the background for kcomp=4 

if(kcomp.ge.1.and.kcomp.le.10) then
!       contribution to total mass conentration (Ctot) from the background mode:
 if(kcomp.eq.1) then
  Ctot0=Ctotnull*(1.0+vombg*(rhooc/rhob-1.0)) ! -> Ctotnull*0.815 for ren OM (vombg=fombg=1).
 elseif(kcomp.eq.4) then
  Ctot0=Ctotnull*(1.0+vbcbg*(rhobc/rhob-1.0)) ! -> Ctotnull*1.2 for ren BC (vbcbg=fbcbg=1).
 endif
!      Output to the run-log
  call log_write(LOG_INFO, 'AeroTab', 'background contribution:')
  !$OMP CRITICAL (aerotab_log)
  if (log_level >= LOG_INFO) write(log_unit, *) Ctot0
  !$OMP END CRITICAL (aerotab_log)
!       contribution to Ctot from internally mixed (non-background) H2SO4 and (NH4)2SO4
!       (note: only H2SO4 for kcomp=1 since ifaq=1 there)
  dCtot=Caso4
  Ctot=Ctot0+dCtot
  call log_write(LOG_INFO, 'AeroTab', 'sulfate contribution and acc. total (a, tot):')
  !$OMP CRITICAL (aerotab_log)
  if (log_level >= LOG_INFO) write(log_unit, *) dCtot, Ctot
  !$OMP END CRITICAL (aerotab_log)
!       contribution to Ctot from internally mixed (non-background) BC
  dCtot=Cabc
  Ctot=Ctot+dCtot
  call log_write(LOG_INFO, 'AeroTab', 'BC contribution and accumulated total (a, tot):')
  !$OMP CRITICAL (aerotab_log)
  if (log_level >= LOG_INFO) write(log_unit, *) dCtot, Ctot
  !$OMP END CRITICAL (aerotab_log)
!       contribution to Ctot from internally mixed (non-background) OC
  dCtot=Caoc
  Ctot=Ctot+dCtot
  call log_write(LOG_INFO, 'AeroTab', 'OC contribution and accumulated total (a, tot):')
  !$OMP CRITICAL (aerotab_log)
  if (log_level >= LOG_INFO) write(log_unit, *) dCtot, Ctot
  !$OMP END CRITICAL (aerotab_log)
else
  Ctot=Ctot0
endif
Cdry=Ctot
write(logmsg, *) 'dry Ctot =', Cdry
call log_write(LOG_INFO, 'AeroTab', logmsg)
!

if(kcomp.ge.1.and.kcomp.le.4) then
  cat=catote(ictote)
else
  cat=catot(ictot)
endif

!     Calculate modified dry size distributions for process specific 
!     SO4 and BC (and OC) internally mixed with the background aerosol:
 if(light) then
call conteqlight (r, rbcn, d, imax, rhos, rhobc, rhooc, &
     & rhob, rhosv, Nnatk, fcondk, fcoagk, faqk, &
     & Cas1, Cas2, Cas3, Cabc, Caoc, Ctot0, dndlrk0, dndlrkny, ntot, &
     & vbci, voci, vsi, vai, cintbg, cintsc, cintsa, cintbc, &
     & cintoc, cintbg05, cintsc05, cintsa05, cintbc05, cintoc05, &
     & cintbg125, cintsc125, cintsa125, cintbc125, cintoc125, &
     & aaero, aaeros, vaero, vaeros, fracdim, kcomp, vombg, vbcbg, &
     & rk, rkny, logsk, extradiag) 
 else
call conteq (r, rp, rbcn, d, itot, imax, ictot, ictote, ifaq, &
     & imini, rhos, rhobc, rhooc, rhob, rhosv, rhoc2, &
     & Nnatk, fcondk, fcoagk, faqk, Cas1, Cas2, Cas3, Cabc, Caoc, Ctot0, &
     & dndlrk0, dndlrkny, ntot, Dmsoa, Dmpsoa, Dm, Dmp, K12, Kp12, &
     & K12oc, Kp12oc, K12so4, Kp12so4, ismolar, vbci, voci, vsi, vai, &
     & cintbg, cintsc, cintsa, cintbc, cintoc, cintbg05, cintsc05, &
     & cintsa05, cintbc05, cintoc05, cintbg125, cintsc125, cintsa125, &
     & cintbc125, cintoc125, aaero, aaeros, vaero, vaeros, fracdim, &
     & kcomp, vombg, vbcbg, fac, extradiag)
 endif

!     Hygroscopic growth is taken into account in subroutine rhsub,
!     for the given relative humidity (if itilp=0, i.e. iopt=1):
if(ksol.eq.1.and.itilp.eq.0) then
 if(light) then
    call rhsublight(imax, rh, d, r, dndlrkny, vsi, vbci, voci, &
     &   vombg, vbcbg, vssol, vbcsol, vocsol, vasol, vw, fki, itot, &
     &   rhow, Ctot, kcomp, faq, iopt, xbc, xdst, xoc, xs, xa, xss, &
     &   rhda, rhca, rhdss, rhcss, rkny, rknywet, logsk, Nnatk, &
     &   extradiag)
 else
    call rhsub (imax, rh, d, r, rp, dndlrkny, vsi, vbci, voci, &
     &   fombg, fbcbg, vombg, vbcbg, vssol, vbcsol, vocsol, vasol, &
     &   vw, fki, itot, rhos, rhosv, rhobc, rhooc, rhob, rhow, Ctot, &
     &   kcomp, ismolarh, cat, fac, fabc, faq, iopt, xbc, xdst, xoc, &
     &   xs, xa, xss, rhda, rhca, rhdss, rhcss, extradiag)
  endif  
 endif

!     Tabulate aerosol size distributions after ageing and hygroscopic
!     growth, and check how well the total aerosol number is conserved,
!     i.e. how close numb is to 1:
numb=0.0
if(itot.eq.0) then
  do i=1,imax
    dndlrk(i)=dndlrkny(i)
    numb=numb+dndlrk(i)*d
    !$OMP CRITICAL (aerotab_lut)
    if(extradiag) &
     &      write(9001,500) r(i), dndlrkny(i), &
     &      cat, fac, fabc, faq, rh, kcomp
    !$OMP END CRITICAL (aerotab_lut)
  enddo
else
  do i=1,imax
    if(dndlrkny(i).lt.0.0) then
      !$OMP CRITICAL (aerotab_stdout)
      write(*,*) 'dndlrkny(i) < 0 !'
      !$OMP END CRITICAL (aerotab_stdout)
      call log_write(LOG_INFO, 'AeroTab', 'dndlrkny(i) < 0 !')
      stop
    endif
    numb=numb+dndlrkny(i)*d
    !$OMP CRITICAL (aerotab_lut)
    if(extradiag) then
!          Additional output (for testing purposes only)
     write(12,100) r(i), dndlrk0(i)
     write(13,100) r(i), dndlrkny(i)
     write(14,100) r(i), dndlrkny(i)*(4.0*pi/3.0)*r(i)**3
    endif
    if(extradiag) &
     &      write(9001,500) r(i), dndlrkny(i), &
     &      cat, fac, fabc, faq, rh, kcomp
    !$OMP END CRITICAL (aerotab_lut)
  enddo
  if(itilp.eq.1) then
!        Make look-up tables for (fitted) lognormal mode parameters 
   if(light) then
    call modetilplight(cat, fac, fabc, faq, kcomp, rkny, logsk)
   else
    call modetilp(imax, d, r, dndlrkny, dndlrk0, &
     &     cat, fac, fabc, faq, kcomp)
  endif
 endif
 write(logmsg, *) 'Wet ntot integrated =', numb
 call log_write(LOG_INFO, 'AeroTab', logmsg)
endif

!     Sizemie determines the spectral aerosol gross (size integrated) 
!     optical parameters (by calling the Mie code for each particle size), 
!     and writes the result to the look-up table files:
if(iopt.eq.1) then 
call sizemie(imini, imaxi, r, rbcn, d, vsi, vbci, voci, vai, &
     &  vombg, fombg, vbcbg, fbcbg, &
     &  dndlrk, dndlrkny, kcomp, itot, ib, vssol, vbcsol, vocsol, vasol, &
     &  vw, fki, rh, Ctot, Nnat, cat, fac, fabc, faq, fracdim, xlam, &
     &  xlami, xlamb, xlame, fband, fb, cref, omega, gass, bext, kext, &
     &  Cdry, extradiag, unit_kcomp, unit_aerocom)
endif

if(iopt.eq.1) then
!      Here comes the aerodryk*.out look-up tables:
if(ib.eq.31.and.irelh.eq.1) then
 aaerol=aaero-aaeros
 vaerol=vaero-vaeros
 !$OMP CRITICAL (aerotab_lut)
 if(itot.eq.1) then
   if(kcomp.eq.1) then
     write(9600,2100) kcomp, fombg, cat, fac, &
     &     cintbg, cintbg05, cintbg125, cintbc, cintbc05, cintbc125, &
     &     cintoc, cintoc05, cintoc125, cintsc, cintsc05, cintsc125, &
     &     cintsa, cintsa05, cintsa125, aaeros, aaerol, vaeros, vaerol
   elseif(kcomp.eq.2.or.kcomp.eq.3) then
     write(9600,2000) kcomp, cat, fac, &
     &     cintbg, cintbg05, cintbg125, cintbc, cintbc05, cintbc125, &
     &     cintoc, cintoc05, cintoc125, cintsc, cintsc05, cintsc125, &
     &     cintsa, cintsa05, cintsa125, aaeros, aaerol, vaeros, vaerol
   elseif(kcomp.eq.4) then
     write(9600,3000) kcomp, fbcbg, cat, fac, faq, &
     &     cintbg, cintbg05, cintbg125, cintbc, cintbc05, cintbc125, &
     &     cintoc, cintoc05, cintoc125, cintsc, cintsc05, cintsc125, &
     &     cintsa, cintsa05, cintsa125, aaeros, aaerol, vaeros, vaerol
   else  ! (kcomp=5-10))
     write(9600,3000) kcomp, cat, fac, fabc, faq, &
     &     cintbg, cintbg05, cintbg125, cintbc, cintbc05, cintbc125, &
     &     cintoc, cintoc05, cintoc125, cintsc, cintsc05, cintsc125, &
     &     cintsa, cintsa05, cintsa125, aaeros, aaerol, vaeros, vaerol
   endif
 else  ! itot (kcomp=0)
   write(9600,4000) kcomp, cintbg, cintbg05, cintbg125, &
     &     aaeros, aaerol, vaeros, vaerol
 endif ! itot
 !$OMP END CRITICAL (aerotab_lut)
endif ! ib & relh

!     A rough check:       
if(cintbg.ge.1.e100.or.cintoc.ge.1.e100.or.cintsa.ge.1.e100) then
  write(*,*) 'cintbg or cintoc or cintsa too large for format,'
  call log_write(LOG_INFO, 'AeroTab', 'cintbg or cintoc or cintsa too large for format')
  stop
endif

endif  ! iopt

enddo  ! ifaq
  enddo  ! ifbc
    enddo  ! ifac
      enddo  ! ictote
      enddo  ! ictot
        enddo  ! ifbcbg
        enddo  ! ifombg

!              Close this irelh's private scratch LUT files (flushes them
!              to disk before the serial concatenation pass below):
         if(iopt.eq.1) then
           close(unit_kcomp)
           close(unit_aerocom)
         endif

         enddo  ! irelh
!$OMP END PARALLEL DO

!     Serial pass: append each irelh's scratch LUT rows, in irelh order,
!     onto the real output units, then delete the scratch files. This is
!     what keeps kcomp*/lwkcomp*/aerocomk*.out row order deterministic
!     across runs despite irelh being computed in parallel above.
if(iopt.eq.1) then
  do irelh = irelh1, irelh2
    write(scratch_kcomp_fname,  '(A,I0,A,I0)') '.aerotab_scratch_kcomp',   kcomp, '_', irelh
    write(scratch_aerocom_fname,'(A,I0,A,I0)') '.aerotab_scratch_aerocom', kcomp, '_', irelh

    open(newunit=scratch_unit, file=TRIM(scratch_kcomp_fname), status='old', action='read')
    do
      read(scratch_unit, '(A)', iostat=scratch_ios) scratch_line
      if (scratch_ios /= 0) exit
      write(real_kcomp_unit, '(A)') TRIM(scratch_line)
    enddo
    close(scratch_unit, status='delete')

    if (ib.eq.31) then
      open(newunit=scratch_unit, file=TRIM(scratch_aerocom_fname), status='old', action='read')
      do
        read(scratch_unit, '(A)', iostat=scratch_ios) scratch_line
        if (scratch_ios /= 0) exit
        write(9500, '(A)') TRIM(scratch_line)
      enddo
      close(scratch_unit, status='delete')
    else
      open(newunit=scratch_unit, file=TRIM(scratch_aerocom_fname), status='old', action='read')
      close(scratch_unit, status='delete')
    endif
  enddo
endif

enddo  ! kcomp

do ifile=12,14
  close(ifile) 
enddo   
do ifile=40,44
  close(ifile) 
enddo
do ifile=60,64
  close(ifile) 
enddo
do ifile=132,136
  close(ifile) 
enddo
call log_close()
do ifile=9000,9003
  close(ifile) 
enddo
close(9600) 

call system('mkdir LUT-output')
call system('mv *.out LUT-output/')
call system('mkdir Extra-output')
call system('mv *.dat Extra-output/')


100 format(2(x,e10.4))
500 format(6(x,e12.5),f7.2,I3)
2000 format(I2,21e10.3)
2100 format(I2,22e10.3)
3000 format(I2,23e10.3)
4000 format(I2,7e11.4)


end
