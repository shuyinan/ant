!**********************************************************************
! Subroutine for finding minimum or local maximum of the diatom PES.
! Adapted from Jason's code diamin_max.f90 subroutine.
! Modified by Linyao Zhang 2018-11-04
! Modified by Yinan Shu March 21, 2023 - improved initial guess
!**********************************************************************
recursive subroutine diamin_max(xopt, optval, xj, im, mm, nsurf, max_opt)
    ! Adapted from numerical recipes
    ! additionally modified to support the parameters in diapot
    ! subroutine that return (ax, bx, cx) bracket region that for sure
    ! includes the minimum
    ! ax: initial guess for bracketing region of maximum/minimum
    ! xj: integer, the rotational quantum number, might be changed to
    ! double precision instead of integer

    ! NOTE:  The code will automatically check for minima
    ! for all surfaces and for all three molecular
    ! arrangements.  If one of these combinations is
    ! unbound, the code may return an error message
    ! and non-physical values.  This is OK because
    ! the code does not use these values for molecular
    ! arrangements that are not energetically accessible.

    use param, only: mnat
    implicit none

    ! general variables for calculating potential energy
    integer, intent(in) :: max_opt
    integer im, nsurf
    double precision mm(mnat), xj

    ! variables for bracketing using mnbrak
    double precision ax, bx, cx, fa, fb, fc
    double precision rmin, emin
    double precision GOLD, GLIMIT, TINY, dum
    double precision fu, q, r, u, ulim
    parameter (GOLD = 1.618034d0, GLIMIT = 100.0d0, TINY = 1.0d-20)

    ! additional parameters for brent optimization
    integer ITMAX
    double precision optval, xopt, tol, CGOLD
    double precision ZEPS
    parameter (ITMAX=100,CGOLD=.3819660,ZEPS=1.0e-10)
    integer iter
    double precision ai, bi, dx, e, etemp, fv
    double precision fw, fx, p, tol1, tol2
    double precision v, w, x, xm

    !**************************************************
    ! MNBRAK: Bracketing the region with optimal value
    !**************************************************
    ! ax, bx: initial region for bracketing
    ! cx: the third point
    ! fa, fb, fc: values of function at ax, bx, cx
    ! GOLD: golden ratio
    ! GLIMIT: search limit, used to defined ulim, which
    ! is the furthest that we are searching for the third point
    ! TINY: variables to prevent division by 0
    ! u: guess for the third point
    ! q, r: defined below
    ! func: function that is being minimized
    ! dum: dummy variable, used for swapping a and b
    ! max_opt is an option to do maximum
    ! if max_opt = -1: multiply all the value of function by - 1
    ! (do maximum)
    ! if max_opt = 1: minimizing the function, multipying by 1
    !**************************************************

    tol = 1d-15

    if (max_opt==-1) then

      ! Preserve the existing xj=0 asymptotic-reference convention.
      if (xj==0.d0) then
        xopt = 100.d0
        call diapot(xopt, im, optval, xj, mm, nsurf)
        return
      endif

      ! Find the minimum, then bracket the maximum by scanning outward.
      call diamin_max(rmin, emin, xj, im, mm, nsurf, 1)

      ax = rmin
      fa = emin
      bx = min(1.01d0*ax, 100.d0)
      call diapot(bx, im, fb, xj, mm, nsurf)

      do while (bx < 100.d0)
        cx = min(1.01d0*bx, 100.d0)
        call diapot(cx, im, fc, xj, mm, nsurf)

        if (fb >= fa .and. fb > fc) goto 100

        ax = bx
        fa = fb
        bx = cx
        fb = fc
      enddo

      ! No maximum bracket: retain the finite-distance reference.
      xopt = 100.d0
      optval = fb
      write(6,*) 'DIAMIN_MAX: no outer maximum bracket; returning the 100-bohr reference.'
      return

    elseif (max_opt<-1) then

      ! Retry modes use the same outward search without changing MAX_OPT.
      call diamin_max(xopt, optval, xj, im, mm, nsurf, -1)
      return

    elseif (max_opt==1) then

      ! Original minimum-search initialization.
      ax = 1.7
      bx = 1.05d0*ax

    endif

    ! FIRST: evaluate if f(b) < f(a), (decreasing interval)
    ! if not: swap position of a and b
    call diapot(ax, im, fa, xj, mm, nsurf)
    call diapot(bx, im, fb, xj, mm, nsurf)
    fa = max_opt*fa
    fb = max_opt*fb

    if (fb > fa) then
      dum = ax
      ax = bx
      bx = dum
      dum = fb
      fa = fb
      fb = dum
    endif

    ! move on to finding c
    ! first guess for c
    cx = bx + GOLD*(bx - ax)
    call diapot(cx, im, fc, xj, mm, nsurf)
    fc = max_opt*fc

    ! entering the loop until the third point is found
2   if (fb > fc) then

      ! quadratic interpolation
      r = (bx - ax)*(fb - fc)
      q = (bx - cx)*(fb - fa)
      u = bx-((bx-cx)*q-(bx-ax)*r)/(2d0*sign(max(abs(q-r),TINY),q-r))

      ! setting the limit for searching u
      ! won't be searching for u beyond this point
      ulim = bx + GLIMIT*(cx - bx)

      ! checking if u is between b and c
      if ((bx-u)*(u-cx) > 0) then
        call diapot(u, im, fu, xj, mm, nsurf)
        fu = max_opt*fu

        ! consider if u is a minimum
        ! case 1: f(u) < f(c) < f(b) and u is between b and c
        ! then interval containing minimum is b, u, c
        if (fu < fc) then
          ax = bx
          fa = fb
          bx = u
          fb = fu
          goto 100

        ! case 2: if f(u) > f(b) and f(a) > f(b) then
        ! interval containing minimum is a, b, u
        elseif (fu > fb) then
          cx = u
          fc = fu
          goto 100
        endif

        ! otherwise: parabolic interpolation yielded no result
        ! use the default magnification
        u = cx + GOLD*(cx - bx)
        call diapot(u, im, fu, xj, mm, nsurf)
        fu = max_opt*fu

      ! if u is not between b and c but between c and ulim
      elseif ((cx-u)*(u-ulim) > 0) then
        call diapot(u, im, fu, xj, mm, nsurf)
        fu = max_opt*fu

        ! case 1: if f(u) < f(c)
        if (fu < fc) then
          bx = cx
          cx = u
          u = cx + GOLD*(cx - bx)
          fb = fc
          fc = fu
          call diapot(u, im, fu, xj, mm, nsurf)
          fu = max_opt*fu
        endif

      ! case 2: parabolic value is to the limit value
      elseif ((u - ulim)*(ulim - cx) > 0) then
        u = ulim
        call diapot(u, im, fu, xj, mm, nsurf)
        fu = max_opt*fu

      else
        u = cx + GOLD*(cx - bx)
        call diapot(u, im, fu, xj, mm, nsurf)
        fu = max_opt*fu
      endif

      ! if the searched distance is greater than 20 bohr
      ! stop searching, and we know it's repulsive
      ! and we set minimum with x=100 bohr
      if (u.ge.20.0) then
        x = 100.d0
        goto 5
      endif

      ! eliminate the initial point and continue guessing
      ax = bx
      bx = cx
      cx = u
      fa = fb
      fb = fc
      fc = fu
      goto 2

    endif

    !***************************************
    ! BRENT OPTIMIZATION (MINIMIZATION)
    !***************************************
100 continue

    ai = min(ax, cx)
    bi = max(ax, cx)
    v = bx
    w = v
    x = v
    e = 0.

    call diapot(x, im, fx, xj, mm, nsurf)
    fx = max_opt*fx
    fv = fx
    fw = fx

    do iter = 1, ITMAX

      xm = 0.5*(ai + bi)
      tol1 = tol*abs(x)+ZEPS
      tol2 = 2.*tol1

      if (abs(x-xm).le.(tol2-.5*(bi-ai))) goto 5

      if (abs(e).gt.tol1) then
        r = (x - w)*(fx - fv)
        q = (x - v)*(fx - fw)
        p = (x - v)*q - (x - w)*r
        q = 2.*(q - r)

        if (q.gt.0.) p = -p

        q = abs(q)
        etemp = e
        e = dx

        if (abs(p).ge.abs(.5*q*etemp) .or. &
            p.le.q*(ai-x) .or. p.ge.q*(bi-x)) goto 3

        dx = p/q
        u = x + dx

        if (u-ai.lt.tol2 .or. bi-u.lt.tol2) dx = sign(tol1,xm-x)

        goto 4
      endif

3     if (x.ge.xm) then
        e = ai - x
      else
        e = bi - x
      endif

      dx = CGOLD*e

4     if (abs(dx).ge.tol1) then
        u = x + dx
      else
        u = x + sign(tol1,dx)
      endif

      call diapot(u, im, fu, xj, mm, nsurf)
      fu = max_opt*fu

      if (fu.le.fx) then

        if (u.ge.x) then
          ai = x
        else
          bi = x
        endif

        v = w
        fv = fw
        w = x
        fw = fx
        x = u
        fx = fu

      else

        if (u.lt.x) then
          ai = u
        else
          bi = u
        endif

        if (fu.le.fw .or. w.eq.x) then
          v = w
          fv = fw
          w = u
          fw = fu
        elseif (fu.le.fv .or. v.eq.x .or. v.eq.w) then
          v = u
          fv = fu
        endif

      endif

    enddo

    print*, 'brent exceed maximum iterations'

5   xopt = x
    call diapot(xopt, im, optval, xj, mm, nsurf)
    return

end subroutine diamin_max
