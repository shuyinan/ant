!**********************************************************************
! ewkb subroutine to calculate the energy of a given vibrational and
! rotational state
! Modified by Linyao Zhang 2018-11-04
!**********************************************************************
subroutine ewkb2(ji, vi, im, mm, edia, rin, rout, nsurf)
    ! calculate the value of eInt using bisection method:
    ! eInt is the root of equation v_wkb(eInt) - v = 0
    use param, only: mnat, autoev
    implicit none
    double precision ji, vi
    integer iter, opt_max
    integer i, numIter, im, nsurf
    double precision xv, xj, rmin, rmax, high, low, edia, emin, emax, rin, rout
    double precision  xvguess, vTol, mm(mnat)
    parameter(numIter = 100)
    parameter(vtol = 1.0d-5)
    ! j and v values are integer in some subroutine,
    ! but in double in some subroutine
    ! the variable should in same type when calling
    xj=ji
    xv=vi
    ! Variables:
    ! vi, ji: integer, vibrational and rotational quantum numbers
    ! xj, xv: double, vibrational and rotational quantum numbers
    ! numIter: number of iterations; i: loop variable
    ! max_opt: maximization option, see diamin_max to see how to use
    ! rMin, rMax: value of r tha minimizes/maximizes potential
    ! eMin, eMax: minimum/maximum of the potential well
    ! high, low: bound values in bisections
    ! rIn, rOut: inner and outer turning points, calculated by turn.f
    ! ax_min, ax_max: initial point for bracketing minimum, maximum
    ! vGuess: values of v calculated from the vwkb subroutine
    ! we need to have vGuess as close as v as possible, within an
    ! error of vTol
    ! calculate the minumum energy
    call diamin_max(rmin, emin, xj, im, mm, nsurf, 1)
    ! calculate the maximum energy
    ! call diapot(100.d0, im, emax, 0.d0, mm, nsurf)
    call diamin_max(rmax, emax, xj, im, mm, nsurf, -1)
    write(6,'(a,f4.0,a,f4.0)')'Input v =',xv, ' j =', xj
    write(6,'(a,f4.0)')'For v = 0, j =',xj
    write(6,'(a,i2,a,es17.10,a,f16.10,a)')'Minimum energy for diatom in arr ',im,  &
      ' is ',emin*autoev,' eV at ',rmin,' bohr'
    write(6,*)'Local maximum or asym energy is ',emax*autoev,' eV'
    write(6,*)'Rmax=', rmax
    if (rmax < rmin) then
      write(6,*) 'rmax is less than rmin, this can happen when initial guess is bad'
      write(6,*) 'rmin=',rmin,'rmax=',rmax
      write(6,*) 'continuous searching rmax with new initial guesses.'
      iter=0
      do while (rmax<rmin .and. iter<=20)
        iter=iter+1
        opt_max=-iter-1
        call diamin_max(rmax, emax, xj, im, mm, nsurf, opt_max)
        write(6,*) 'iteration=',iter
        write(6,*) 'rmin=',rmin,'rmax=',rmax
      enddo
      write(6,*)'After reguess:'
      write(6,*)'Local maximum or asym energy is ',emax*autoev,' eV'
      write(6,*)'Rmax=', rmax
    endif


    ! entering bisection search for root v
    high = emax
    low = emin
    do i = 1, numIter
      edia = 0.5d0*(high + low)
      ! need to recalculate the values of turning point
      ! after each iteration
      if (abs(edia - emax).lt.1.0d-15) then
        ! if we are too close to the maximum
        ! exit loop and just return the best value
        ! print*,'v is too close to the limit.'
        edia = -100d0
        return
      endif
      call vwkb(im, mm, edia, xj, xvguess, rin, rout, nsurf)
      if (abs(xvguess - dble(xv)).le.vtol) then
        goto 6
      else
        if (xvguess > dble(xv)) then
          ! guess is too high
          high = edia
          low = low
        else
          ! guess is too low
          low = edia
          high = high
        endif
        if (abs(edia - emax) < 1.0d0-10) then
          print*, 'value of e too close to the limit'
          return
        endif
      endif
    enddo
6   return
    print*, 'too many iterations in bisection!'
    print*, 'returning the best value for e'
end subroutine ewkb2
