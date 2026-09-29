      SUBROUTINE mmid(y,dydx,nv,time,htot,nstep,yout,failed)
! Modified midpoint method from Numerical Recipes
! Used by the Bulirsch-Stoer integrator.
      use param, only: mnyarray
      use c_struct, only: natoms
      use c_sys, only: nsurft, methflag
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      INTEGER nstep,nv
      LOGICAL, INTENT(OUT) :: failed
      INTEGER i,n, ii
      DOUBLE PRECISION htot,time,dydx(mnyarray),y(mnyarray),yout(mnyarray)
      DOUBLE PRECISION h,h2,swap,x,ym(mnyarray),yn(mnyarray)
      failed=.true.
      yout(1:nv)=dydx(1:nv)
      h=htot/dble(nstep)
      do 11 i=1,nv
        ym(i)=y(i)
        yn(i)=y(i)+h*dydx(i)
11    continue
      x=time+h
      if (.not.valid_trial(yn)) return
      call derivs(x,yn,yout,nv,0)
      if (.not.all(ieee_is_finite(yout(1:nv)))) return
!     write(6,'(a,3f12.4)') 'gcre - derivs ',gcre(1),gcre(2),gcre(3)
!     write(6,'(a,3f12.4)') 'gcim - derivs ',gcim(1),gcim(2),gcim(3)
      h2=2.d0*h
      do 13 n=2,nstep
        do 12 i=1,nv
          swap=ym(i)+h2*yout(i)
          ym(i)=yn(i)
          yn(i)=swap
12      continue
        x=x+h
        if (.not.valid_trial(yn)) return
        call derivs(x,yn,yout,nv,0)
        if (.not.all(ieee_is_finite(yout(1:nv)))) return
13    continue
      do 14 i=1,nv
        yout(i)=0.5d0*(ym(i)+yn(i)+h*yout(i))
14    continue
      if (.not.valid_trial(yout)) return
      failed=.false.

      contains

      logical function valid_trial(state)
      double precision, intent(in) :: state(mnyarray)
      double precision :: norm2
      integer :: ir, ii

      valid_trial=.false.
      if (.not.all(ieee_is_finite(state(1:nv)))) return

! Guard only the true amplitudes in SCDM/CSDM (including CSDM/TU).
! This is a broad trial-stage safety envelope, NOT an accuracy tolerance.
! Accepted steps must still pass the original BS error test using EPS.
! No coefficients are rescaled and no trajectory is discarded.
      if (nsurft.gt.1.and.(methflag.eq.3.or.methflag.eq.4.or.methflag.ge.6)) then
        ir=6*natoms+nsurft
        ii=6*natoms+2*nsurft
! Bound components before squaring to avoid overflow in this check.
        if (any(abs(state(ir+1:ii+nsurft)).gt.2.d0)) return
        norm2=sum(state(ir+1:ir+nsurft)**2+ &
                  state(ii+1:ii+nsurft)**2)
        if (norm2.lt.0.25d0.or.norm2.gt.4.d0) return
      endif
      valid_trial=.true.
      end function valid_trial

      END SUBROUTINE mmid

