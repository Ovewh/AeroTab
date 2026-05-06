subroutine conteqlight (r, rbcn, d, imax, rhos, rhobc, rhooc, &
     & rhob, rhosv, Nnatk, fcondk, fcoagk, faqk, &
     & Cas1, Cas2, Cas3, Cabc, Caoc, Ctot0, dndlrk, dndlrkny, ntot, &
     & vbci, voci, vsi, vai, cintbg, cintsc, cintsa, cintbc, &
     & cintoc, cintbg05, cintsc05, cintsa05, cintbc05, cintoc05, &
     & cintbg125, cintsc125, cintsa125, cintbc125, cintoc125, &
     & aaero, aaeros, vaero, vaeros, fracdim, kcomp, vombg, vbcbg, &
     & rk, rkny, logsk, extradiag)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************
!     New treatment for simplified code version, AeroTab light: We here
!     assume homogenous internal mixing (no r dependency) and that size
!     distributions remain log-normal (new R, but unchanged SIGMA)

use shr_kind_mod, only: SHR_KIND_R8, SHR_KIND_IN, SHR_CONST_PI
use aerotab_logging

implicit none

integer(SHR_KIND_IN), intent(in)    :: imax, kcomp
real(SHR_KIND_R8),    intent(in)    :: r(0:100), d, rbcn, fracdim(0:100)
real(SHR_KIND_R8),    intent(in)    :: rhos, rhobc, rhooc, rhob, rhosv
real(SHR_KIND_R8),    intent(in)    :: Nnatk, fcondk, fcoagk, faqk
real(SHR_KIND_R8),    intent(in)    :: Cas1, Cas2, Cas3, Cabc, Caoc, Ctot0
real(SHR_KIND_R8),    intent(in)    :: dndlrk(0:100), rk, logsk
real(SHR_KIND_R8),    intent(in)    :: vombg, vbcbg
real(SHR_KIND_R8),    intent(out)   :: dndlrkny(0:100), ntot, rkny
real(SHR_KIND_R8),    intent(out)   :: vbci(0:100), voci(0:100), vsi(0:100), vai(0:100)
real(SHR_KIND_R8),    intent(out)   :: cintbg,    cintsc,    cintsa,    cintbc,    cintoc
real(SHR_KIND_R8),    intent(out)   :: cintbg05,  cintsc05,  cintsa05,  cintbc05,  cintoc05
real(SHR_KIND_R8),    intent(out)   :: cintbg125, cintsc125, cintsa125, cintbc125, cintoc125
real(SHR_KIND_R8),    intent(out)   :: aaero, aaeros, vaero, vaeros
logical,              intent(in)    :: extradiag

integer(SHR_KIND_IN) :: i
character(len=200)   :: logmsg
real(SHR_KIND_R8)    :: cbg(0:100), csu12(0:100), csu3(0:100), csu(0:100)
real(SHR_KIND_R8)    :: cbc(0:100), coc(0:100), rhorbc(0:100), vtotal(0:100)
real(SHR_KIND_R8)    :: vcbg(100), vcbc(100), vcoc(100), vcsu12(100), vcsu3(100), vcsu(100)
real(SHR_KIND_R8)    :: fr, frcoag, dv, dvbc, dvoc, dvs1, dvs2, dvs3, dvsoa
real(SHR_KIND_R8)    :: Caso4, dCtot, Ctot, lnsk, fv, v0, rhotot, rhobg
real(SHR_KIND_R8)    :: nt, dcintbg, vtot, p1, p2, nk

Caso4  = Cas1 + Cas2 + Cas3
frcoag = Cas2 / Caso4
fr     = Cas3 / Caso4

write(logmsg, *) 'Cas1,2,3=', Cas1, Cas2, Cas3
call log_write(LOG_DEBUG, 'conteqlight', logmsg)
write(logmsg, *) 'fr, frcoag=', fr, frcoag
call log_write(LOG_DEBUG, 'conteqlight', logmsg)

dvs1 = (fcondk/Nnatk) * 1.0e-9_SHR_KIND_R8 * (1.0_SHR_KIND_R8-frcoag-fr) * Caso4/rhosv
dvs2 = (fcoagk/Nnatk) * 1.0e-9_SHR_KIND_R8 * frcoag * Caso4/rhosv
dvbc = (fcoagk/Nnatk) * 1.0e-9_SHR_KIND_R8 * Cabc/rhobc
if (kcomp >= 1 .and. kcomp <= 4) then
  dvsoa = 1.0e-9_SHR_KIND_R8 * Caoc/rhooc
  dvoc  = 0.0_SHR_KIND_R8
else
  dvsoa = 0.0_SHR_KIND_R8
  dvoc  = (fcoagk/Nnatk) * 1.0e-9_SHR_KIND_R8 * Caoc/rhooc
end if

dvs3 = (faqk/Nnatk) * 1.0e-9_SHR_KIND_R8 * fr * Caso4/rhos
dv   = dvs1 + dvs2 + dvs3 + dvbc + dvoc + dvsoa
lnsk = log(10.0_SHR_KIND_R8**logsk)
v0   = 1.0e-12_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     & * rk**3 * exp(4.5_SHR_KIND_R8*lnsk**2)
fv   = (v0 + dv) / v0
rkny = rk * fv**(1.0_SHR_KIND_R8/3.0_SHR_KIND_R8)
write(logmsg, *) 'rk, rkny =', rk, rkny
call log_write(LOG_INFO, 'conteqlight', logmsg)

dndlrkny(0:imax) = (Nnatk/logsk) &
     &             * exp(-0.5_SHR_KIND_R8*(log10(r(0:imax)/rkny)/logsk)**2) &
     &             / sqrt(2.0_SHR_KIND_R8*SHR_CONST_PI)
ntot = sum(dndlrkny(0:imax)) * d

rhotot = (v0*rhob + (dvs1+dvs2)*rhosv + dvs3*rhos &
     &   + dvbc*rhobc + (dvoc+dvsoa)*rhooc) / (v0+dv)
write(logmsg, *) 'rhotot =', rhotot
call log_write(LOG_DEBUG, 'conteqlight', logmsg)

Ctot = 0.0_SHR_KIND_R8
if (kcomp /= 0) then
  Ctot = 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
       & * d * rhotot * sum(r(0:imax)**3 * dndlrkny(0:imax))
  write(logmsg, *) 'Total dry mass conc. =', Ctot
  call log_write(LOG_INFO, 'conteqlight', logmsg)
end if

if (kcomp == 1) then
  rhobg = rhob * (1.0_SHR_KIND_R8 + vombg*(rhooc/rhob - 1.0_SHR_KIND_R8))
else if (kcomp == 4) then
  rhobg = rhob * (1.0_SHR_KIND_R8 + vbcbg*(rhobc/rhob - 1.0_SHR_KIND_R8))
else
  rhobg = rhob
end if

vtotal(1:imax) = 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
     &           * r(1:imax)**3 * dndlrkny(1:imax)
cbg(1:imax)   = rhobg * v0/(v0+dv)           * vtotal(1:imax)
cbc(1:imax)   = rhobc * dvbc/(v0+dv)         * vtotal(1:imax)
coc(1:imax)   = rhooc * (dvoc+dvsoa)/(v0+dv) * vtotal(1:imax)
csu12(1:imax) = rhosv * (dvs1+dvs2)/(v0+dv)  * vtotal(1:imax)
csu3(1:imax)  = rhos  * dvs3/(v0+dv)          * vtotal(1:imax)

nt    = 0.0_SHR_KIND_R8
aaero = 0.0_SHR_KIND_R8
vaero = 0.0_SHR_KIND_R8
p1    = 4.0_SHR_KIND_R8 * SHR_CONST_PI
p2    = p1 / 3.0_SHR_KIND_R8
aaeros = 0.99_SHR_KIND_R8 * p1 * r(28)**2 * dndlrkny(28) * d
vaeros = 0.99_SHR_KIND_R8 * p2 * r(28)**3 * dndlrkny(28) * d
do i = 1, imax
  nt    = nt    + dndlrkny(i) * d
  aaero = aaero + p1 * r(i)**2 * dndlrkny(i) * d
  vaero = vaero + p2 * r(i)**3 * dndlrkny(i) * d
  if (i <= 27) then
    aaeros = aaeros + p1 * r(i)**2 * dndlrkny(i) * d
    vaeros = vaeros + p2 * r(i)**3 * dndlrkny(i) * d
  end if
end do
write(logmsg, *) 'Nt / Ntot = :', nt / ntot
call log_write(LOG_INFO, 'conteqlight', logmsg)

cintbg    = 0.0_SHR_KIND_R8
cintbc    = 0.0_SHR_KIND_R8
cintoc    = 0.0_SHR_KIND_R8
cintsc    = 0.0_SHR_KIND_R8
cintsa    = 0.0_SHR_KIND_R8
cintbg05  = 0.99_SHR_KIND_R8 * cbg(28)   * d
cintbc05  = 0.99_SHR_KIND_R8 * cbc(28)   * d
cintoc05  = 0.99_SHR_KIND_R8 * coc(28)   * d
cintsc05  = 0.99_SHR_KIND_R8 * csu12(28) * d
cintsa05  = 0.99_SHR_KIND_R8 * csu3(28)  * d
cintbg125 = 0.03_SHR_KIND_R8 * cbg(31)   * d
cintbc125 = 0.03_SHR_KIND_R8 * cbc(31)   * d
cintoc125 = 0.03_SHR_KIND_R8 * coc(31)   * d
cintsc125 = 0.03_SHR_KIND_R8 * csu12(31) * d
cintsa125 = 0.03_SHR_KIND_R8 * csu3(31)  * d
do i = 1, imax
  if (cbg(i)   < 1.0e-100_SHR_KIND_R8) cbg(i)   = 1.0e-100_SHR_KIND_R8
  if (cbc(i)   < 1.0e-100_SHR_KIND_R8) cbc(i)   = 1.0e-100_SHR_KIND_R8
  if (coc(i)   < 1.0e-100_SHR_KIND_R8) coc(i)   = 1.0e-100_SHR_KIND_R8
  if (csu12(i) < 1.0e-100_SHR_KIND_R8) csu12(i) = 1.0e-100_SHR_KIND_R8
  if (csu3(i)  < 1.0e-100_SHR_KIND_R8) csu3(i)  = 1.0e-100_SHR_KIND_R8
  csu(i)  = csu12(i) + csu3(i)
  cintbg  = cintbg + cbg(i)   * d
  cintbc  = cintbc + cbc(i)   * d
  cintoc  = cintoc + coc(i)   * d
  cintsc  = cintsc + csu12(i) * d
  cintsa  = cintsa + csu3(i)  * d
  if (i <= 27) then
    cintbg05  = cintbg05  + cbg(i)   * d
    cintbc05  = cintbc05  + cbc(i)   * d
    cintoc05  = cintoc05  + coc(i)   * d
    cintsc05  = cintsc05  + csu12(i) * d
    cintsa05  = cintsa05  + csu3(i)  * d
  end if
  if (i >= 32) then
    cintbg125 = cintbg125 + cbg(i)   * d
    cintbc125 = cintbc125 + cbc(i)   * d
    cintoc125 = cintoc125 + coc(i)   * d
    cintsc125 = cintsc125 + csu12(i) * d
    cintsa125 = cintsa125 + csu3(i)  * d
  end if
end do

if (kcomp == 0) then
  do i = 0, imax
    if (r(i) <= rbcn) then
      rhorbc(i) = rhobc
    else
      rhorbc(i) = rhobc * (rbcn/r(i))**(3.0_SHR_KIND_R8 - fracdim(i))
    end if
  end do
  cintbg    = 0.0_SHR_KIND_R8
  cintbg05  = 0.99_SHR_KIND_R8 * 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
       &      * r(28)**3 * rhorbc(28) * dndlrk(28) * d
  cintbg125 = 0.03_SHR_KIND_R8 * 1.0e-3_SHR_KIND_R8 * (4.0_SHR_KIND_R8*SHR_CONST_PI/3.0_SHR_KIND_R8) &
       &      * r(31)**3 * rhorbc(31) * dndlrk(31) * d
  do i = 0, imax
    dcintbg   = 1.0e-3_SHR_KIND_R8 * p2 * r(i)**3 * rhorbc(i) * dndlrk(i) * d
    cintbg    = cintbg + dcintbg
    if (i <= 27) cintbg05  = cintbg05  + dcintbg
    if (i >= 32) cintbg125 = cintbg125 + dcintbg
  end do
end if

call log_write(LOG_INFO, 'conteqlight', 'Cbc, Coc, Csu12, Csu3, Cbg =')
if (log_level >= LOG_INFO) write(log_unit, *) cintbc, cintoc, cintsc, cintsa, cintbg
write(logmsg, *) 'Ctot integrated / Ctot in =', &
     & (cintbc + cintoc + cintsc + cintsa + cintbg) / &
     & (Ctot0 + Caso4 + Cabc + Caoc)
call log_write(LOG_INFO, 'conteqlight', logmsg)
write(logmsg, *) 'Ntot integrated / Ntot in =', nt / ntot
call log_write(LOG_INFO, 'conteqlight', logmsg)

do i = 1, imax
  vtot      = cbc(i)/rhobc + coc(i)/rhooc + csu12(i)/rhosv + csu3(i)/rhos + cbg(i)/rhobg
  vcbg(i)   = (cbg(i)/rhobg)   / vtot
  vcbc(i)   = (cbc(i)/rhobc)   / vtot
  vcoc(i)   = (coc(i)/rhooc)   / vtot
  vcsu12(i) = (csu12(i)/rhosv) / vtot
  vcsu3(i)  = (csu3(i)/rhos)   / vtot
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

end subroutine conteqlight
