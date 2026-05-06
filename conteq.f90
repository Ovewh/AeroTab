subroutine conteq(r, rp, rbcn, d, itot, imax, ictot, &
     & ictote, ifaq, imini, rhos, rhobc, rhooc, rhob, &
     & rhosv, rhoc2, Nnatk, fcondk, fcoagk, faqk, Cas1, Cas2, Cas3, &
     & Cabc, Caoc, Ctot0, dndlrk, dndlrkny, ntot, Dmsoa, Dmpsoa, Dm, &
     & Dmp, K12in, Kp12in, K12ocin, Kp12ocin, K12so4in, Kp12so4in, &
     & ismolar, vbci, voci, vsi, vai, cintbg, cintsc, cintsa, cintbc, &
     & cintoc, cintbg05, cintsc05, cintsa05, cintbc05, cintoc05, &
     & cintbg125, cintsc125, cintsa125, cintbc125, cintoc125, aaero, &
     & aaeros, vaero, vaeros, fracdim, kcomp, vombg, vbcbg, fac, &
     & extradiag)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!
!     Modified dry size distributions for process-specific SO4, BC and OC
!     internally mixed with the background aerosol are calculated here.

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI, SHR_CONST_E
use aerotab_logging
implicit none

integer(SHR_KIND_IN), intent(in)  :: imax, imini, itot, ictot, ictote, &
     &                               ismolar, ifaq, kcomp
integer(SHR_KIND_IN)              :: i, ic, ix, j, jmax, jmaxx, itest, incjmax, k
real(SHR_KIND_R8), intent(in)     :: K12in(0:101), Kp12in(0:101), K12ocin(0:101), &
     &                               Kp12ocin(0:101), K12so4in(0:101), Kp12so4in(0:101)
real(SHR_KIND_R8)                 :: K12(0:101), Kp12(0:101), K12oc(0:101), &
     &                               Kp12oc(0:101), K12so4(0:101), Kp12so4(0:101)
real(SHR_KIND_R8), intent(in)     :: r(0:100), rp(0:100), Dm(0:100), &
     &                               Dmp(0:100), dndlrk(0:100), &
     &                               fracdim(0:100), Dmsoa(0:100), Dmpsoa(0:100)
real(SHR_KIND_R8), intent(inout)  :: dndlrkny(0:100)
real(SHR_KIND_R8)                 :: dip(0:100), dninc(0:100), dncny(0:100), &
     &                               cbg(0:100), csu12(0:100), csu3(0:100), &
     &                               csu(0:100), cbc(0:100), coc(0:100)
real(SHR_KIND_R8), intent(out)    :: vbci(0:100), voci(0:100), vsi(0:100), vai(0:100)
real(SHR_KIND_R8)                 :: vcbg(100), vcbc(100), vcoc(100), &
     &                               vcsu12(100), vcsu3(100), vcsu(100), &
     &                               dqsu12(100), dqsu3(100), dqbc(100), dqoc(100), &
     &                               dcincbg(100), dcincs12(100), dcincs3(100), &
     &                               dcincbc(100), dcincoc(100)
real(SHR_KIND_R8), intent(in)     :: rbcn, d, Nnatk, ntot, fcondk, fcoagk, faqk
real(SHR_KIND_R8)                 :: rc, Nag, NrD, NK12, NK12oc, NK12so4, NrDsoa, fr, frcoag
real(SHR_KIND_R8)                 :: dv, dvcon, dvcos, dvcoa, dvcoaoc, dvaq, dvbc, dvoc
real(SHR_KIND_R8)                 :: dvaq0, dvs1, dvs2, dvs3, dvsoa, dvconsoa
real(SHR_KIND_R8)                 :: rjm, rjmg, rjmax, rjmaxx
real(SHR_KIND_R8), intent(in)     :: rhos, rhooc, rhobc, rhob, rhosv, rhoc2
real(SHR_KIND_R8), intent(in)     :: Cas1, Cas2, Cas3, Cabc, Caoc, Ctot0
real(SHR_KIND_R8)                 :: Caso4
real(SHR_KIND_R8), intent(out)    :: cintbg, cintsc, cintsa, cintbc, cintoc
real(SHR_KIND_R8), intent(out)    :: cintbg05, cintsc05, cintsa05, cintbc05, cintoc05
real(SHR_KIND_R8), intent(out)    :: cintbg125, cintsc125, cintsa125, cintbc125, cintoc125
real(SHR_KIND_R8)                 :: dcintbg, vtot, nt
real(SHR_KIND_R8), intent(out)    :: aaero, aaeros, vaero, vaeros
real(SHR_KIND_R8)                 :: p1, p2
real(SHR_KIND_R8), intent(in)     :: fac, vombg, vbcbg
real(SHR_KIND_R8)                 :: rhobg, rhorbc(0:100)
logical, intent(in)               :: extradiag
character(len=200)                :: logmsg

real(SHR_KIND_R8), parameter :: rcmin = 0.05_SHR_KIND_R8
real(SHR_KIND_R8), parameter :: rcmax = 0.2_SHR_KIND_R8

Caso4  = Cas1 + Cas2 + Cas3
frcoag = Cas2 / Caso4
fr     = Cas3 / Caso4

!     One-time initialization of coagulation/diffusion coefficient arrays
K12(0:imax)     = K12in(0:imax)
Kp12(0:imax)    = Kp12in(0:imax)
K12oc(0:imax)   = K12ocin(0:imax)
Kp12oc(0:imax)  = Kp12ocin(0:imax)
K12so4(0:imax)  = K12so4in(0:imax)
Kp12so4(0:imax) = Kp12so4in(0:imax)

jmaxx   = 10000
itest   = 0
incjmax = 0

!     Outer loop: retry if number conservation fails or jmaxx too small
outer: do

  !     Re-initialize size distribution from background
  dndlrkny(0:imax) = dndlrk(0:imax)
  if (itot == 0) then
    ix = 0
  else
    if (itest == 0) ix = 1
  end if

  !     Inner loop: find stable jmax by stepping up ix if needed
  inner: do
    !     Zero out smallest bins up to ix (stability fix)
    K12(0:ix)      = 0.0_SHR_KIND_R8
    Kp12(0:ix)     = 0.0_SHR_KIND_R8
    K12oc(0:ix)    = 0.0_SHR_KIND_R8
    Kp12oc(0:ix)   = 0.0_SHR_KIND_R8
    K12so4(0:ix)   = 0.0_SHR_KIND_R8
    Kp12so4(0:ix)  = 0.0_SHR_KIND_R8
    dndlrkny(0:ix) = 1.0e-50_SHR_KIND_R8

    !     Integrated rate coefficients for current distribution
    NrD     = 0.0_SHR_KIND_R8
    NrDsoa  = 0.0_SHR_KIND_R8
    NK12    = 0.0_SHR_KIND_R8
    NK12oc  = 0.0_SHR_KIND_R8
    NK12so4 = 0.0_SHR_KIND_R8
    do i = 0, imax
      NrD     = NrD     + dndlrkny(i)*Dmp(i)*rp(i)*d
      NrDsoa  = NrDsoa  + dndlrkny(i)*Dmpsoa(i)*rp(i)*d
      NK12    = NK12    + dndlrkny(i)*Kp12(i)*d
      NK12oc  = NK12oc  + dndlrkny(i)*Kp12oc(i)*d
      NK12so4 = NK12so4 + dndlrkny(i)*Kp12so4(i)*d
    end do

    !     First-pass volumes (without jmax denominator) for stability search
    dvs1 = (fcondk/Nnatk)*1.0e-9_SHR_KIND_R8*(1.0_SHR_KIND_R8-frcoag-fr)*Caso4/rhosv
    dvs2 = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*frcoag*Caso4/rhosv
    dvbc = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*Cabc/rhobc
    if (kcomp >= 1 .and. kcomp <= 4) then
      dvsoa = 1.0e-9_SHR_KIND_R8*Caoc/rhooc
      dvoc  = 1.0e-50_SHR_KIND_R8
    else
      dvsoa = 1.0e-50_SHR_KIND_R8
      dvoc  = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*Caoc/rhooc
    end if

    if (incjmax == 0) then
      !     Search for minimum jmax satisfying the stability criterion
      rjmg  = 0.0_SHR_KIND_R8
      rjmax = 0.0_SHR_KIND_R8
      do i = ix+1, imax
        dvcon    = dvs1*rp(i)*Dmp(i)/NrD
        dvcos    = dvs2*Kp12so4(i)/NK12so4
        dvcoa    = dvbc*Kp12(i)/NK12
        dvcoaoc  = dvoc*Kp12oc(i)/NK12oc
        dvconsoa = dvsoa*rp(i)*Dmpsoa(i)/NrDsoa
        dv = dvcon + dvcoa + dvcos + dvcoaoc + dvconsoa
        rjm = 3.0e12_SHR_KIND_R8*dv &
              / (4.0_SHR_KIND_R8*SHR_CONST_PI*r(i)**3 &
                 * ((1.0_SHR_KIND_R8 + d/log10(SHR_CONST_E))**3 - 1.0_SHR_KIND_R8))
        rjm = rjm / (1.01_SHR_KIND_R8 - fr)
        if (rjm > rjmg) rjmax = rjm
        rjmg = rjm
      end do
      rjmaxx = real(jmaxx, SHR_KIND_R8)
      if (rjmax > rjmaxx) then
        ix = ix + 1
        if (ix > imini) then
          itest = 1
          jmaxx = jmaxx + jmaxx
          cycle outer
        end if
        cycle inner
      end if
      jmax = int(rjmax) + 1
      if (jmax < 10000 .and. (ictot > 1 .or. ictote > 1)) then
        jmax = 10000
        if (ifaq == 6) jmax = 20000
      end if
      write(logmsg, *) 'jmax, ix =', jmax, ix
      call log_write(LOG_DEBUG, 'conteq', logmsg)
    end if

    exit inner
  end do inner

  !     Per-iteration volumes (with jmax denominator)
  dvs1 = (fcondk/Nnatk)*1.0e-9_SHR_KIND_R8*(1.0_SHR_KIND_R8-frcoag-fr)*Caso4/(rhosv*jmax)
  dvs2 = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*frcoag*Caso4/(rhosv*jmax)
  dvs3 = (faqk/Nnatk)*1.0e-9_SHR_KIND_R8*fr*Caso4/(rhos*jmax)
  dvbc = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*Cabc/(rhobc*jmax)
  if (kcomp >= 1 .and. kcomp <= 4) then
    dvsoa = 1.0e-9_SHR_KIND_R8*Caoc/(rhooc*jmax)
    dvoc  = 1.0e-50_SHR_KIND_R8
  else
    dvsoa = 1.0e-50_SHR_KIND_R8
    dvoc  = (fcoagk/Nnatk)*1.0e-9_SHR_KIND_R8*Caoc/(rhooc*jmax)
  end if

  !     Background density accounting for internal mixtures
  if (kcomp == 1) then
    rhobg = rhob*(1.0_SHR_KIND_R8 + vombg*(rhooc/rhob - 1.0_SHR_KIND_R8))
  elseif (kcomp == 4) then
    rhobg = rhob*(1.0_SHR_KIND_R8 + vbcbg*(rhobc/rhob - 1.0_SHR_KIND_R8))
  else
    rhobg = rhob
  end if

  !     Initialize background mass concentration array
  do i = 1, imax
    cbg(i) = 1.0e-3_SHR_KIND_R8*(4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &        * r(i)**3 * (rhobg*dndlrkny(i))
  end do

  !     Initialize internally-mixed component concentration arrays
  cbc(0:imax)  = 1.0e-100_SHR_KIND_R8
  coc(0:imax)  = 1.0e-100_SHR_KIND_R8
  csu12(0:imax)= 1.0e-100_SHR_KIND_R8
  csu3(0:imax) = 1.0e-100_SHR_KIND_R8

  !     Solve continuity equation (upwind advection) over jmax iterations
  do j = 1, jmax
    rc = rcmin + j*(rcmax-rcmin)/jmax

    NrD     = 0.0_SHR_KIND_R8
    NrDsoa  = 0.0_SHR_KIND_R8
    NK12    = 0.0_SHR_KIND_R8
    NK12oc  = 0.0_SHR_KIND_R8
    NK12so4 = 0.0_SHR_KIND_R8
    Nag     = 0.0_SHR_KIND_R8
    k       = 0
    do i = 1, imax
      if (i <= ix .or. dndlrkny(i) < 1.0e-50_SHR_KIND_R8) dndlrkny(i) = 1.0e-50_SHR_KIND_R8
      NrD     = NrD     + dndlrkny(i)*Dmp(i)*rp(i)*d
      NrDsoa  = NrDsoa  + dndlrkny(i)*Dmpsoa(i)*rp(i)*d
      NK12    = NK12    + dndlrkny(i)*Kp12(i)*d
      NK12oc  = NK12oc  + dndlrkny(i)*Kp12oc(i)*d
      NK12so4 = NK12so4 + dndlrkny(i)*Kp12so4(i)*d
      if (rp(i) >= rc) k = k + 1
      if (k == 1) ic = i
    end do
    Nag = dndlrkny(ic)*log10(rp(ic)/rc)
    if (Nag < 0.0_SHR_KIND_R8) then
      write(logmsg, *) 'ic, dndlrkny =', ic, dndlrkny(ic)
      call log_write(LOG_VERBOSE, 'conteq', logmsg)
    end if
    do i = ic+1, imax
      Nag = Nag + dndlrkny(i)*d
    end do
    dvaq0 = dvs3 / Nag

    do i = 1, imax
      if (i < ic) then
        dvaq = 0.0_SHR_KIND_R8
      elseif (i == ic) then
        dvaq = dvaq0*(log10(rp(ic)/rc))/d
      else
        dvaq = dvaq0
      end if
      dvcon    = dvs1*rp(i)*Dmp(i)/NrD
      dvcos    = dvs2*Kp12so4(i)/NK12so4
      dvcoa    = dvbc*Kp12(i)/NK12
      dvcoaoc  = dvoc*Kp12oc(i)/NK12oc
      dvconsoa = dvsoa*rp(i)*Dmpsoa(i)/NrDsoa
      dv = dvcon + dvaq + dvcoa + dvcos + dvcoaoc + dvconsoa
      dip(i) = log10(SHR_CONST_E) * ((1.0_SHR_KIND_R8 + 3.0e12_SHR_KIND_R8*dv &
     &          / (4.0_SHR_KIND_R8*SHR_CONST_PI*rp(i)**3))**(1.0_SHR_KIND_R8/3.0_SHR_KIND_R8) &
     &          - 1.0_SHR_KIND_R8)
      if (dip(i) < 0.0_SHR_KIND_R8) then
        write(logmsg, *) 'r, dip =', r(i), dip(i)
        call log_write(LOG_VERBOSE, 'conteq', logmsg)
      end if
      dqbc(i)   = 1.0e9_SHR_KIND_R8*rhobc*dvcoa*dndlrkny(i)
      dqoc(i)   = 1.0e9_SHR_KIND_R8*rhooc*(dvcoaoc+dvconsoa)*dndlrkny(i)
      dqsu12(i) = 1.0e9_SHR_KIND_R8*rhosv*(dvcon+dvcos)*dndlrkny(i)
      dqsu3(i)  = 1.0e9_SHR_KIND_R8*rhos*dvaq*dndlrkny(i)
    end do

    !     Upwind advection step
    dip(0) = 0.0_SHR_KIND_R8
    do i = 1, imax
      dninc(i)   = -(dndlrkny(i)*dip(i) - dndlrkny(i-1)*dip(i-1))/d
      dcincbg(i) = -(cbg(i)*dip(i) - cbg(i-1)*dip(i-1))/d
      if (ismolar == 0) then
        dcincbc(i)  = -(cbc(i)*dip(i)  - cbc(i-1)*dip(i-1))/d  + dqbc(i)
        dcincoc(i)  = -(coc(i)*dip(i)  - coc(i-1)*dip(i-1))/d  + dqoc(i)
        dcincs12(i) = -(csu12(i)*dip(i)- csu12(i-1)*dip(i-1))/d + dqsu12(i)
        dcincs3(i)  = -(csu3(i)*dip(i) - csu3(i-1)*dip(i-1))/d  + dqsu3(i)
      else
        dcincbc(i)  = -(cbc(i)*dip(i)  - cbc(i-1)*dip(i-1))/d
        dcincoc(i)  = -(coc(i)*dip(i)  - coc(i-1)*dip(i-1))/d
        dcincs12(i) = -(csu12(i)*dip(i)- csu12(i-1)*dip(i-1))/d
        dcincs3(i)  = -(csu3(i)*dip(i) - csu3(i-1)*dip(i-1))/d
      end if
    end do
    do i = 1, imax
      dndlrkny(i) = max(dndlrkny(i) + dninc(i), 1.0e-99_SHR_KIND_R8)
      cbg(i)  = max(cbg(i)  + dcincbg(i),  0.0_SHR_KIND_R8)
      coc(i)  = max(coc(i)  + dcincoc(i),  0.0_SHR_KIND_R8)
      cbc(i)  = max(cbc(i)  + dcincbc(i),  0.0_SHR_KIND_R8)
      csu12(i)= max(csu12(i)+ dcincs12(i), 0.0_SHR_KIND_R8)
      csu3(i) = max(csu3(i) + dcincs3(i),  0.0_SHR_KIND_R8)
      csu(i)  = csu12(i) + csu3(i)
    end do

    !     Anti-diffusive correction (Smolarkiewicz 1983)
    if (ismolar > 0) then
      call smolar(ismolar, imax, d, dndlrkny, dip)
      call smolar(ismolar, imax, d, cbg, dip)
      dncny(1:imax) = coc(1:imax)
      call smolar(ismolar, imax, d, dncny, dip)
      coc(1:imax) = dncny(1:imax) + dqoc(1:imax)
      dncny(1:imax) = cbc(1:imax)
      call smolar(ismolar, imax, d, dncny, dip)
      cbc(1:imax) = dncny(1:imax) + dqbc(1:imax)
      dncny(1:imax) = csu12(1:imax)
      call smolar(ismolar, imax, d, dncny, dip)
      csu12(1:imax) = dncny(1:imax) + dqsu12(1:imax)
      dncny(1:imax) = csu3(1:imax)
      call smolar(ismolar, imax, d, dncny, dip)
      csu3(1:imax) = dncny(1:imax) + dqsu3(1:imax)
      csu(1:imax)  = csu12(1:imax) + csu3(1:imax)
    end if
  end do  ! j=1,jmax

  !     Check number conservation; compute aerosol area and volume
  nt     = 0.0_SHR_KIND_R8
  aaero  = 0.0_SHR_KIND_R8
  vaero  = 0.0_SHR_KIND_R8
  p1 = 4.0_SHR_KIND_R8*SHR_CONST_PI
  p2 = p1/3.0_SHR_KIND_R8
  aaeros = 0.99_SHR_KIND_R8*p1*r(28)**2*dndlrkny(28)*d
  vaeros = 0.99_SHR_KIND_R8*p2*r(28)**3*dndlrkny(28)*d
  do i = 1, imax
    nt    = nt    + dndlrkny(i)*d
    aaero = aaero + p1*r(i)**2*dndlrkny(i)*d
    vaero = vaero + p2*r(i)**3*dndlrkny(i)*d
    if (i <= 27) then
      aaeros = aaeros + p1*r(i)**2*dndlrkny(i)*d
      vaeros = vaeros + p2*r(i)**3*dndlrkny(i)*d
    end if
  end do
  write(logmsg, *) 'Nt / Ntot = :', nt / ntot
  call log_write(LOG_INFO, 'conteq', logmsg)

  if (((nt/ntot < 0.95_SHR_KIND_R8 .or. nt/ntot > 1.05_SHR_KIND_R8) &
     &  .and. jmax <= 300000) &
     &  .or. ((nt/ntot < 0.1_SHR_KIND_R8 .or. nt/ntot > 1.05_SHR_KIND_R8) &
     &  .and. jmax > 300000)) then
    jmax    = jmax * 2
    incjmax = 1
    write(logmsg, *) 'jmax_ny, ix =', jmax, ix
    call log_write(LOG_DEBUG, 'conteq', logmsg)
    cycle outer
  end if

  exit outer
end do outer

!     Size-integrated dry mass concentrations (total, <0.5um, >1.25um)
cintbg   = 0.0_SHR_KIND_R8
cintbc   = 0.0_SHR_KIND_R8
cintoc   = 0.0_SHR_KIND_R8
cintsc   = 0.0_SHR_KIND_R8
cintsa   = 0.0_SHR_KIND_R8
cintbg05 = 0.99_SHR_KIND_R8*cbg(28)*d
cintbc05 = 0.99_SHR_KIND_R8*cbc(28)*d
cintoc05 = 0.99_SHR_KIND_R8*coc(28)*d
cintsc05 = 0.99_SHR_KIND_R8*csu12(28)*d
cintsa05 = 0.99_SHR_KIND_R8*csu3(28)*d
cintbg125= 0.03_SHR_KIND_R8*cbg(31)*d
cintbc125= 0.03_SHR_KIND_R8*cbc(31)*d
cintoc125= 0.03_SHR_KIND_R8*coc(31)*d
cintsc125= 0.03_SHR_KIND_R8*csu12(31)*d
cintsa125= 0.03_SHR_KIND_R8*csu3(31)*d

do i = 1, imax
  if (cbg(i)  < 1.0e-100_SHR_KIND_R8) cbg(i)  = 1.0e-100_SHR_KIND_R8
  if (cbc(i)  < 1.0e-100_SHR_KIND_R8) cbc(i)  = 1.0e-100_SHR_KIND_R8
  if (coc(i)  < 1.0e-100_SHR_KIND_R8) coc(i)  = 1.0e-100_SHR_KIND_R8
  if (csu12(i)< 1.0e-100_SHR_KIND_R8) csu12(i)= 1.0e-100_SHR_KIND_R8
  if (csu3(i) < 1.0e-100_SHR_KIND_R8) csu3(i) = 1.0e-100_SHR_KIND_R8
  csu(i)  = csu12(i) + csu3(i)
  cintbg  = cintbg  + cbg(i)*d
  cintbc  = cintbc  + cbc(i)*d
  cintoc  = cintoc  + coc(i)*d
  cintsc  = cintsc  + csu12(i)*d
  cintsa  = cintsa  + csu3(i)*d
  if (i <= 27) then
    cintbg05 = cintbg05 + cbg(i)*d
    cintbc05 = cintbc05 + cbc(i)*d
    cintoc05 = cintoc05 + coc(i)*d
    cintsc05 = cintsc05 + csu12(i)*d
    cintsa05 = cintsa05 + csu3(i)*d
  end if
  if (i >= 32) then
    cintbg125 = cintbg125 + cbg(i)*d
    cintbc125 = cintbc125 + cbc(i)*d
    cintoc125 = cintoc125 + coc(i)*d
    cintsc125 = cintsc125 + csu12(i)*d
    cintsa125 = cintsa125 + csu3(i)*d
  end if
end do

!     Special treatment for fractal BC mode (kcomp=0)
if (kcomp == 0) then
  do i = 0, imax
    if (r(i) <= rbcn) then
      rhorbc(i) = rhobc
    else
      rhorbc(i) = rhobc*(rbcn/r(i))**(3.0_SHR_KIND_R8-fracdim(i))
    end if
  end do
  cintbg    = 0.0_SHR_KIND_R8
  cintbg05  = 0.99_SHR_KIND_R8*1.0e-3_SHR_KIND_R8*(4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &        *r(28)**3*(rhorbc(28)*dndlrk(28))*d
  cintbg125 = 0.03_SHR_KIND_R8*1.0e-3_SHR_KIND_R8*(4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &        *r(31)**3*(rhorbc(31)*dndlrk(31))*d
  do i = 0, imax
    dcintbg   = 1.0e-3_SHR_KIND_R8*p2*r(i)**3*(rhorbc(i)*dndlrk(i))*d
    cintbg    = cintbg    + dcintbg
    if (i <= 27) cintbg05  = cintbg05  + dcintbg
    if (i >= 32) cintbg125 = cintbg125 + dcintbg
  end do
end if

call log_write(LOG_INFO, 'conteq', 'Cbc, Coc, Csu12, Csu3, Cbg =')
if (log_level >= LOG_INFO) write(log_unit, *) cintbc, cintoc, cintsc, cintsa, cintbg
write(logmsg, *) 'Ctot integrated / Ctot in =', &
     & (cintbc + cintoc + cintsc + cintsa + cintbg) / &
     & (Ctot0 + Caso4 + Cabc + Caoc)
call log_write(LOG_INFO, 'conteq', logmsg)
write(logmsg, *) 'Ntot integrated / Ntot in =', nt / ntot
call log_write(LOG_INFO, 'conteq', logmsg)

!     Dry volume fractions: vsi (sulfate), vbci (BC), voci (OC), vai (background)
do i = 1, imax
  vtot      = cbc(i)/rhobc + coc(i)/rhooc + csu12(i)/rhosv + csu3(i)/rhos + cbg(i)/rhobg
  vcbg(i)   = (cbg(i)/rhobg)/vtot
  vcbc(i)   = (cbc(i)/rhobc)/vtot
  vcoc(i)   = (coc(i)/rhooc)/vtot
  vcsu12(i) = (csu12(i)/rhosv)/vtot
  vcsu3(i)  = (csu3(i)/rhos)/vtot
  vcsu(i)   = vcsu12(i) + vcsu3(i)
  vai(i)    = vcbg(i)
  vbci(i)   = vcbc(i)
  voci(i)   = vcoc(i)
  vsi(i)    = vcsu(i)
end do

if (extradiag) then
  do i = 1, imax
    write(60,*) r(i), vsi(i)
    write(61,*) r(i), vbci(i)
    write(62,*) r(i), voci(i)
    write(63,*) r(i), vai(i)
  end do
end if

end subroutine conteq
