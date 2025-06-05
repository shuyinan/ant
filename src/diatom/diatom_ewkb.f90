!**********************************************************************
! Calculates the diatomic internal energy corresponding to a
! pair of continuous rotational and vibrational "quantum numbers".
! Calculate the value of eInt using bisection method:
! eInt is the root of equation v_wkb(eInt) - v = 0
!
! Inputs:
! - 'xv' is the continuous vibrational quantum number.
! - 'xj' is the continuous rotational quantum number.
! - 'mdia' is the mass of the two atoms.
! - 'diatom_flag', 'nsurf'
!   specify the effective diatomic potential energy curve.
!
! Output:
! - 'edia' is the total diatomic internal energy,
!   (i.e., from both rotation and vibration).
!   The zero of energy is for a stationary diatom with its atoms
!   separated by the equilibrium bond distance.
! - 'rin' and 'rout' are the separation distances at the inner
!   and outer turning points, respectively.
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_ewkb(xv, xj, mdia, edia, rin, rout, diatom_flag, nsurf)
    ! Variables:
    ! xv, xj: vibrational and rotational quantum numbers
    ! numIter: number of iterations; i: loop variable
    ! max_opt: maximization option, see diatom_minmax to see how to use
    ! rMin, rMax: value of r tha minimizes/maximizes potential
    ! eMin, eMax: minimum/maximum of the potential well
    ! high, low: bound values in bisections
    ! rIn, rOut: inner and outer turning points, calculated by turn.f
    ! ax_min, ax_max: initial point for bracketing minimum, maximum
    ! vGuess: values of v calculated from the diatom_vwkb subroutine
    ! we need to have vGuess as close as v as possible, within an
    ! error of vTol
    implicit none
    integer :: i, im, diatom_flag, nsurf
    double precision :: xv, xj, rmin, rmax, high, low, edia, &
                        emin, emax, rin, rout, xvguess, mdia(2)
    integer, parameter :: numIter = 100
    double precision, parameter :: vtol = 1.0d-5

    ! calculate the minumum energy
    call diatom_minmax(rmin, emin, xj, mdia, diatom_flag, nsurf, 1)
    ! calculate the maximum energy
    call diatom_minmax(rmax, emax, xj, mdia, diatom_flag, nsurf, -1)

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
      call diatom_vwkb(edia, xj, xvguess, rin, rout, mdia, diatom_flag, nsurf)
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
end subroutine diatom_ewkb
