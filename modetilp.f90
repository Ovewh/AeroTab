subroutine modetilp(pi,imax,d,r,dndlrkny,dndlrk, &
     & cat,fac,fabc,faq,kcomp)

! **********************************************************************************
!     Created by Alf Kirkevåg.
! **********************************************************************************

!     This subroutine produces look-up tables of modal parameters for lognormal
!     size distrubutions with best fit to the genrerally non-lognormal modified
!     size distributions from the code in conteq.f.
!
!     Note that the dry lognormal fitted size parameters do not depend
!     on the mass fraction fombc for kcomp=1, nor fbcbg for kcomp=4.

implicit none

INTEGER  i, ir, ilog, imax, j, jmin, jmax, jstep, kcomp
INTEGER  irmin, irmax, ilogmin, ilogmax, ilog1, ilog2
REAL     r(0:100), dndlrkny(0:100), dndlrktilp(0:100)
REAL     rlin(20000), nlin(20000), nlintilp(20000)
REAL     pi, d, nk, rk, rks, logsk, logsks, s, ss, &
     &         a, b, eps, nmin, nsum, nsummod, nsumtilp, &
     &         vsum, vsummod, vsumtilp, fact, logsksold  
REAL     cat, fac, fabc, faq
REAL     dres, invdres, sres, invsres 
REAL     const, deltan, deltav, deltavnew
INTEGER  j1nm, j19um, j20um, istep, isteps, jsteps
REAL     dndlrk(0:100), nsumorig

!     Due to the coarse resolution for large radii it is necessary to
!     evaluate interpolated dndlrk and dndlrktilp for linear r-grid
!     (to avoid that small sizes get weighted more than larger sizes) 
!     Note: j=1 and 20000 corresponds to 0.001 and 20 um radius for
!     dres=1.0e3. For testing with higher resolution solutions, using
!     dres=sres=1.0e4 arrays sizes for rlin, nlin and nlintilp must
!     be increased accordingly). A key formula for understanding the
!     code below is: 
!     r(i)=10**(d(i-1)-3), where i=1,1+int(4.3/d), see constsize.f.
dres=1.e3                 ! r resolution (number of values within 1 um: only 1.e3 well tested)
invdres=1.0/dres      ! width of each radius bin (dr)
j20um=int(20*dres)    ! j corresponding to r = 20 um
j19um=int(19*dres)    ! j corresponding to r = 19 um
j1nm=int(0.001*dres)  ! j corresponding to r = 1 nm
do j=j1nm,j19um                    
  rlin(j)=invdres*j            
  i=1+int((3+log10(1.0*j)+log10(invdres))/d)
  a=(log(dndlrkny(i+1))-log(dndlrkny(i)))/(r(i+1)-r(i))
  b=(r(i+1)*log(dndlrkny(i))-r(i) &
     &    *log(dndlrkny(i+1)))/(r(i+1)-r(i))
  nlin(j)=exp(a*rlin(j)+b)       ! exponentially interpolated dndklrny
!        write(888,*) i, r(i) 
!        write(887,*) j,i,a,b,nlin(j) 
!        write(889,*) rlin(j),nlin(j) 
enddo
do j=j19um+1,j20um                    
  rlin(j)=invdres*j            
  i=1+int((3+log10(1.0*j)+log10(invdres))/d)
  a=(dndlrkny(i+1)-dndlrkny(i))/(r(i+1)-r(i))
  b=dndlrkny(i)-a*r(i)  
  nlin(j)=a*rlin(j)+b            ! linearly interpolated dndklrny
!        write(888,*) i, r(i) 
!        write(887,*) j,i,a,b,nlin(j) 
!        write(889,*) rlin(j),nlin(j) 
enddo

!     Narrow down the search area for adapted modal radii (rks).
!     Find smallest rlin (rmin=r(jmin)) for which nlin*r**2>1.e-10?
eps=1.e-10
nmin=1.e-10  ! initial value
j=0
do while (nmin*rlin(j)**2.lt.eps.and.j.lt.j20um)
  j=j+1        
  jmin=j
  nmin=nlin(j)
enddo
!      write(*,*) 'rmin, nlinmin =', rlin(jmin), nlin(jmin)*rlin(jmin)**2 
!     Find largest rlin (rmin=r(jmax)) for which nlin*r**2>1.e-4?
eps=1.e-4 
nmin=1.e-10  ! initial value
j=j20um
do while (nmin*rlin(j)**2.lt.eps.and.j.gt.j1nm)
  j=j-1        
  jmax=j
  nmin=nlin(j)
enddo
!      write(*,*) 'rmax, nlinmax =', rlin(jmax), nlin(jmax)*rlin(jmax)**2 

!     Calculate best lognormal fitted dndlrkny, dndlrktilp: 

!     Calculate rks, logsk and deviation ss for first estimate (coarse r and logs resolution)
sres=1.e3                       ! sigma resolution (number of values within 0-1: only 1.e3 well tested)
invsres=1.0/sres                ! width of each sigma bin
istep=4                         ! step value for i (istep>1 for saving some CPU time)
ss=1.e6                         ! arbitrary large (enough) number
ilog1=int(0.04*sres)            ! ilog for assumed low limit sigma 
ilog2=int(0.4*sres)             ! ilog for assumed high limit sigma 
!     logs-loop
do ilog=ilog1,ilog2,istep
  logsk=invsres*ilog
!       r-loop
  do ir=jmin,jmax
   rk=rlin(ir)        
   jstep=int(0.05*dres*rk)+1     ! larger step values for large radii to save CPU time
   s=0.0
   do j=jmin,jmax,jstep
    nk=(1.0/logsk)*exp(-0.5*(log10(rlin(j)/rk)/logsk)**2)
    nlintilp(j)=nk/sqrt(2*pi)                 ! log-normal distribution
!          s=s+rlin(j)**4*(nlintilp(j)-nlin(j))**2  ! least squares method
    s=s+rlin(j)**2*abs(nlintilp(j)-nlin(j))   ! deviation w.r.t volume: r**2 due to linear r-axis and dN/dlogr=log10(e)*r*dN/dr
   enddo
   if(s.lt.ss) then
    ss=s 
    rks=rk
    logsks=logsk
!          write(*,*) 'rks, logsks, ss =', rks, logsks, ss
    isteps=istep
    jsteps=jstep          
   endif
  enddo  
enddo
!      write(*,*) 'rks1, logsks1 =', rks, logsks
!     terminate if outside or on the edge of the radius and sigma intervals     
if(rks.le.1e-2.or.rks.ge.19e-0) then
  write(*,*) 'Error: rks.le.1e-2.or.rks.ge.19e-0'
  stop
endif
if(logsks.le.ilog1*invsres.or.logsks.ge.ilog2*invsres) then
  write(*,*) 'Error: logsks outside interval -> modify the code!'
  write(*,*) '(e.g. by increasing the [logmin,logmax]) range)'
  write(*,*) 'logmin,logsks,logmax =', &
     & ilog1*invsres,logsks,ilog2*invsres
  stop
endif

!     Range of rk and logsk) for finer resolution solution 
irmin=max(jmin,int(dres*rks)-5*jsteps)
irmax=min(jmax,int(dres*rks)+5*jsteps)
ilogmin=max(ilog1,int(sres*logsks)-10*isteps) 
ilogmax=min(ilog2,int(sres*logsks)+10*isteps) 
if(kcomp.eq.4.or.kcomp.eq.8) then  ! special treatment for these fine modes
   irmin=1
   ilogmin=ilog1
   ilogmax=ilog2
endif
!test
!      if(kcomp.eq.8) then       ! special treatment for the fine SS mode
!         irmin=j1nm
!         irmax=j20um
!         ilog1=int(0.01*sres)            ! ilog for assumed low limit sigma 
!         ilog2=int(0.5*sres)             ! ilog for assumed high limit sigma 
!         ilogmin=ilog1
!         ilogmax=ilog2
!      endif
!test
!      write(*,*) 'rmin, rmax =', irmin*invdres, irmax*invdres
!      write(*,*) 'logmin, logmax =', ilogmin*invsres, ilogmax*invsres

!     Calculate rks, logsk and deviation for final estimate
ss=1.e6
!     logs-loop
do ilog=ilogmin,ilogmax
  logsk=invsres*ilog
!       r-loop
  do ir=irmin,irmax
   rk=rlin(ir)        
   jstep=int(0.01*dres*rk)+1      ! larger step values for large radii to save CPU time
   s=0.0
   do j=jmin,jmax,jstep
    nk=(1.0/logsk)*exp(-0.5*(log10(rlin(j)/rk)/logsk)**2)
    nlintilp(j)=nk/sqrt(2*pi)                 ! log-normal distribution
!          s=s+rlin(j)**4*(nlintilp(j)-nlin(j))**2  ! least squares method
    s=s+rlin(j)**2*abs(nlintilp(j)-nlin(j))   ! deviation w.r.t volume: r**2 due to linear r-axis and dN/dlogr=log10(e)*r*dN/dr
   enddo
   if(s.lt.ss) then
    ss=s 
    rks=rk
    logsks=logsk
!          write(*,*) 'rks, logsks, ss =', rks, logsks, ss 
    isteps=istep
    jsteps=jstep          
   endif
  enddo  
enddo
!jfr+    beregner også ss for initialverdiene for rks og logsks:
!         rks=0.0118
!         logsks=0.2553
!         s=0.0
!         do j=jmin,jmax
!          nk=(1.0/logsks)*exp(-0.5*(log10(rlin(j)/rks)/logsks)**2)
!          nlintilp(j)=nk/sqrt(2*pi)                 ! log-normal distribution
!c          s=s+rlin(j)**4*(nlintilp(j)-nlin(j))**2  ! least squares method
!          s=s+rlin(j)**2*abs(nlintilp(j)-nlin(j))   ! deviation w.r.t volume: r**2 due to linear r-axis and dN/dlogr=log(e)*r*dN/dr
!         enddo
!         write(*,*) 'jfr. rks, logsks, ss =', rks, logsks, s
!jfr-
!      write(*,*) 'rks, logsks, ss =', rks, logsks, ss

! terminate if outside or on the edge of the radius and sigma intervals     
if(rks.le.irmin*invdres.or.rks.ge.irmax*invdres) then
 write(*,*) 'Error: rks outside interval -> modify the code!'
 write(*,*) '(e.g. by increasing the [rmin,rmax] range)' 
 write(*,*) 'rmin, rks, rmax =',irmin*invdres, rks,irmax*invdres  
 stop
endif
if(logsks.le.ilogmin*invsres.or.logsks.ge.ilogmax*invsres) then
 write(*,*) 'Error: logsks outside interval -> modify the code!'
 write(*,*) '(e.g. by increasing the [logmin,logmax]) range)'
 write(*,*) 'logmin,logsks,logmax =', &
     & ilogmin*invsres,logsks,ilogmax*invsres
 stop
endif

! when logsks and rks are found, calculate fitted log-normal distribution
! and testing normality (integrated number = 1)**************************
!       nsum=0.0
123  do i=j1nm,j20um
  nk=(1.0/logsks)*exp(-0.5*(log10(rlin(i)/rks)/logsks)**2)
  nlintilp(i)=nk/sqrt(2*pi)
!        write(890,*) rlin(i), max(1.e-50,nlintilp(i))
!        nsum=nsum+nlintilp(i)/rlin(i)
!        nsum=nsum+nlintilp(i)*rlin(i)**2
 enddo
!       write(*,*) 'rks, logsks, ss, nsum =', rks, logsks, ss, nsum
!       write(*,*) 'kcomp, rks, logsks =', kcomp, rks, logsks
 nsum=0.0
 vsum=0.0
 do i=1,imax
  nk=dndlrkny(i)
  vsum=vsum+nk*r(i)**3  ! volum
  nsum=nsum+nk  
 enddo
 nsummod=0.1*nsum
 vsummod=0.1*vsum
!+      alternative estimate   (gives somewhat larger deviations nsumtilp/nsummod-1)
!       vsum=0.0
!       do j=j1nm,j20um                    
!        vsum=vsum+nlin(j)*rlin(j)**3  ! w.r.t. volume (r**3 due to logarithmic r axis again)
!       enddo
!       vsummod=(invdres/d)*vsum
!- 
 nsum=0.0
 vsum=0.0
 do i=1,imax
  nk=(1.0/logsks)*exp(-0.5*(log10(r(i)/rks)/logsks)**2)/sqrt(2*pi)
  vsum=vsum+nk*r(i)**3  ! w.r.t. volume (r**3 due to logarithmic r axis again)
  nsum=nsum+nk
 enddo
 nsumtilp=d*nsum
 vsumtilp=d*vsum
!       write(*,*) 'nsumtilp =', nsumtilp
!       write(*,*) 'nsumtilp/nsummod =', nsumtilp/nsummod
!       write(*,*) 'vsumtilp/vsummod =', vsumtilp/vsummod
!       write(*,*) 'rks, logsks =', rks, logsks
 logsksold=logsks
!c******************************************************************************

!      Find new logsks that no longer fulfills least square method requirements
!      (minimum ss) but which preserves volume (since number is already well conserved 
!      and does not change with logsks)
 deltav=vsumtilp/vsummod-1.0
 if(deltav.lt.0.0) then
   fact=1.001
 else
   fact=0.999
 endif
 deltavnew=deltav
 do while (deltavnew/deltav.gt.0.0) 
 logsks=logsks*fact
!       write(*,*) 'rks, logsksny=', rks, logsks

 nsum=0.0
 vsum=0.0
 do i=1,imax
  nk=(1.0/logsks)*exp(-0.5*(log10(r(i)/rks)/logsks)**2)/sqrt(2*pi)
  vsum=vsum+nk*r(i)**3  ! w.r.t. volume (r**3 due to logarithmic r axis again)
  nsum=nsum+nk
 enddo
 nsumtilp=d*nsum
 vsumtilp=d*vsum
 deltavnew=vsumtilp/vsummod-1.0
 enddo
!       write(*,*) 'nsumtilp =', nsumtilp
!       write(*,*) 'nsumtilp/nsummod mod=', nsumtilp/nsummod
!       write(*,*) 'vsumtilp/vsummod mod=', vsumtilp/vsummod
!       write(*,*) 'rks, logsksny=', rks, logsks
!       write(900,*) kcomp, rks, logsksold, logsks, nsumtilp/nsummod, 
!     $ vsumtilp/vsummod 
!t     Compared to original size distribution
 nsum=0.0
 do i=1,imax
  nk=dndlrk(i)
  nsum=nsum+nk
 enddo
 nsumorig=d*nsum
!       write(*,*) 'nsumtilp/nsumorig =', nsumtilp/nsumorig
!       write(*,*) 'nsumtilp/nsummod  =', nsumtilp/nsummod
!       write(*,*) 'vsumtilp/vsummod =', vsumtilp/vsummod
!       write(901,*) cat, fac, fabc, faq, nsumtilp/nsumorig,
!     $ nsumtilp/nsummod, vsumtilp/vsummod 
!t
!c******************************************************************************

!
!      Here comes the logntilp*.out look-up tables:
!
  if(kcomp.ge.1.and.kcomp.le.3) then
    write(9003,150) kcomp, cat, fac, rks, logsks
  elseif(kcomp.eq.4) then
    write(9003,200) kcomp, cat, fac, faq, rks, logsks
  elseif(kcomp.ge.5.and.kcomp.le.10) then
    write(9003,300) kcomp, cat, fac, fabc, faq, rks, logsks
    write(*,300) kcomp, cat, fac, fabc, faq, rks, logsks
  else
    write(*,*) 'Only calculations for modes 1-10 are necessary'
    stop
  endif

100 format(I3,3(x,e12.5))
150 format(I3,4(x,e12.5))
200 format(I3,5(x,e12.5))
300 format(I3,6(x,e12.5))

return
end

