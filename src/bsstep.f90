! Bulirsch-Stoer integrator taken from Numerical Recipies
      SUBROUTINE bsstep(y,dydx,nv,x,htry,eps,yscal,hdid,hnext,nsurf)
!     y(1...nv), to be integrated
!     dy(1...nv), derivatives
!     nv, number of elements in y
!     x, independent variable (time)
!     htry, attempted stepsize
!     eps, required accuracy
!     yscal(1...nv), scale errors by yscal
!     y and x are updated before output
!     hdid is the size of the step taken
!     hnext is the step size to be tried next

      use param, only: mnyarray, autofs
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

      implicit none
      INTEGER :: nv,KMAXX,IMAX
      DOUBLE PRECISION :: hdid,hnext,htry,x,dydx(mnyarray), &
                          y(mnyarray),yscal(mnyarray),  &
                          SAFE1,SAFE2,eps,  &
                          REDMAX,REDMIN,TINY,SCALMX
      PARAMETER (KMAXX=8,IMAX=KMAXX+1,SAFE1=.25,SAFE2=.7,  &
!      PARAMETER (KMAXX=16,IMAX=KMAXX+1,SAFE1=.25,SAFE2=.7,  &
      REDMAX=1.d-5,REDMIN=.7d0,TINY=1.d-30,SCALMX=.1d0)
!     USES mid,pzextr
      INTEGER :: i,iq,k,kk,km,kmax,kopt,nseq(IMAX),nsurf
      DOUBLE PRECISION :: eps1,epsold,errmax,fact,h,red,scale,work,wrkmin, &
                          xest,xnew,a(IMAX),alf(KMAXX,KMAXX),err(KMAXX),&
                          yerr(mnyarray),ysav(mnyarray),yseq(mnyarray)
      LOGICAL :: first,reduct,midpoint_failed
      INTEGER, SAVE :: previous_nsurf=-1
      SAVE a,alf,epsold,first,kmax,kopt,nseq,xnew
      DATA first/.true./,epsold/-1.d0/
      DATA nseq /2,4,6,8,10,12,14,16,18/
!      DATA nseq /2,4,6,8,10,12,14,16,24,32,48,64,96,128,192,256,384/
      double precision :: minstep
      minstep=0.001d0/autofs

! An invalid accepted state/RHS cannot be repaired by shrinking a trial.
      if (.not.all(ieee_is_finite(y(1:nv))) .or. &
          .not.all(ieee_is_finite(dydx(1:nv)))) then
        write(6,*) 'BSSTEP: nonfinite starting state or derivative'
        stop 1
      endif

      if(eps.ne.epsold)then
        hnext=-1.d29
        xnew=-1.d29
        eps1=SAFE1*eps
        a(1)=nseq(1)+1
        do 11 k=1,KMAXX
          a(k+1)=a(k)+nseq(k+1)
11      continue
        do 13 iq=2,KMAXX
          do 12 k=1,iq-1
            alf(k,iq)=eps1**((a(k+1)-a(iq+1))/((a(iq+1)-a(1)+1.)*(2*k+1)))
12        continue
13      continue
        epsold=eps
        do 14 kopt=2,KMAXX-1
          if(a(kopt+1).gt.a(kopt)*alf(kopt-1,kopt))goto 1
14      continue
1       kmax=kopt
      endif

      h=htry
      do 15 i=1,nv
        ysav(i)=y(i)
15    continue
! A pointer change invalidates the previous adaptive-order history.
      if(h.ne.hnext.or.x.ne.xnew.or.nsurf.ne.previous_nsurf)then
        first=.true.
        kopt=kmax
      endif
      previous_nsurf=nsurf
      reduct=.false.
2     do 17 k=1,kmax
        xnew=x+h
        if(xnew.eq.x) then
          write(6,*) 'BSSTEP: step size underflow at time = ',x
          stop 1
        endif
        call mmid(ysav,dydx,nv,x,h,nseq(k),yseq,midpoint_failed)
        if (midpoint_failed) then
! Reject the entire trial; do not extrapolate or normalize a bad stage.
          red=0.25d0
          first=.true.
          kopt=kmax
          goto 3
        endif
        xest=(h/nseq(k))**2
        call pzextr(k,xest,yseq,y,yerr,nv)
        if (.not.all(ieee_is_finite(y(1:nv))) .or. &
            .not.all(ieee_is_finite(yerr(1:nv)))) then
          midpoint_failed=.true.
          red=0.25d0
          first=.true.
          kopt=kmax
          goto 3
        endif
        if(k.ne.1)then
          errmax=TINY
          do 16 i=1,nv
            errmax=max(errmax,abs(yerr(i)/yscal(i)))
16        continue
          errmax=errmax/eps
          km=k-1
          err(km)=(errmax/SAFE1)**(1./(2*km+1))
        endif
        if(k.ne.1.and.(k.ge.kopt-1.or.first))then
          if(errmax.lt.1.)goto 4
          if(k.eq.kmax.or.k.eq.kopt+1)then
            red=SAFE2/err(km)
            goto 3
          else if(k.eq.kopt)then
            if(alf(kopt-1,kopt).lt.err(km))then
              red=1./err(km)
              goto 3
            endif
          else if(kopt.eq.kmax)then
            if(alf(km,kmax-1).lt.err(km))then
              red=alf(km,kmax-1)*SAFE2/err(km)
              goto 3
            endif
          else if(alf(km,kopt).lt.err(km))then
            red=alf(km,kopt-1)/err(km)
            goto 3
          endif
        endif
17    continue
3     red=min(red,REDMIN)
      red=max(red,REDMAX)
      h=h*red
      reduct=.true.
! Restore the saved state/RHS after a new invalid-stage rejection.
! X has not advanced. Restarting at K=1 rebuilds PZEXTR's table.
      if (midpoint_failed) then
        y(1:nv)=ysav(1:nv)
        call derivs(x,y,dydx,nv,0)
        if (.not.all(ieee_is_finite(dydx(1:nv)))) then
          write(6,*) 'BSSTEP: nonfinite derivative at restored starting state'
          stop 1
        endif
      endif
      goto 2
4     x=xnew
      hdid=h
      first=.false.
      wrkmin=1.e35
      do 18 kk=1,km
        fact=max(err(kk),SCALMX)
        work=fact*a(kk+1)
        if(work.lt.wrkmin)then
          scale=fact
          wrkmin=work
          kopt=kk+1
        endif
18    continue
      hnext=h/scale
      if(kopt.ge.k.and.kopt.ne.kmax.and..not.reduct)then
        fact=max(scale/alf(kopt-1,kopt),SCALMX)
        if(a(kopt+1)*fact.le.wrkmin)then
          hnext=h/fact
          kopt=kopt+1
        endif
      endif
!      hnext=max(hnext,minstep)
      END SUBROUTINE bsstep

