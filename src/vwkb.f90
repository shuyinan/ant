!**********************************************************************
! vwkb subroutine for calculating v
! Modified by Linyao Zhang 2018-11-04
!**********************************************************************
subroutine vwkb(arr, mm, edia, xj, xv, rin, rout, nsurf)
    ! calculate the vibrational quantum number at energy level eInt
    ! using WKB method with Chebyshev-Gauss quadrature for numerical
    ! integration
    ! add output inner and outer turning points
    use param, only: mnat, pi
    implicit none
    integer, parameter :: ncheb = 20
    integer :: i, arr, nsurf
    double precision :: edia, xv, xj, rin, rout
    double precision :: pot, val, r, mm(mnat)
    double precision sum_val, x(ncheb), w(ncheb), arg, rmass, rmid, rdif
    ! Variables:
    ! edia: float, internal energy level
    ! ncheb: number of points to be calculated in CG quadrature
    ! x and w: arrays of points and weights in CG quadrature
    ! sum_val: weighted sum of all values in CG quadrature (val)
    ! rin, rout: inner and outer turning points, calculated from turn
    ! subroutine
    ! rmid: midpoint (rIn + rOut)/2
    ! rdif: half of the difference between rOut and rIn
    ! r: defined below, used to calculate the values of points in CG
    ! arg: argument for calculating the x's and w's
    ! pot: potential energy at a given r
    ! i: loop parameter
    ! return:
    ! xv: the vibrational quantum number
    sum_val = 0.0d0
    ! calculate the inner and outer turning points
    !print*, xj
    call turn(arr, mm, edia, xj, rin, rout, nsurf)
    ! now calculate the value of v
    ! calculate the values of each point and weights in CG quadrature
    do i = 1, ncheb
      arg = i*pi/dble(ncheb + 1)
      x(i) = cos(arg)
      w(i) = (pi/dble(ncheb + 1))*(sin(arg)**2)
    enddo
    ! do some checking
    if (rin > rout) then
      print*, 'inner turning point is greater then outer!'
      print*, 'inner turning point:', rin
      print*, 'outter turning point:', rout
      stop
    else if (rin == rout) then
      xv = -0.5
      return
    ! pass all the checks, i.e. rOut > rIn
    ! do calculate the values of integral in CG
    else
      rmid = 0.5d0*(rin + rout)
      rdif = 0.5d0*(rout - rin)
      do i = 1, ncheb
        r = rmid + x(i)*rdif
        call diapot(r, arr, pot, xj, mm, nsurf)
        !print*, r, pot, edia
        if (edia - pot < 0.0d0) then
          print*, 'Energy is less than the potential?', 'Try diamin_max again'
          print*, 'actual diatomic potential', pot, 'input diatomic potential', edia
          stop
        else
          val = w(i)*sqrt((edia - pot)/((r - rin)*(rout - r)))
          sum_val = sum_val + val
        endif
      enddo
      if (arr.eq.1) rmass = mm(1)*mm(2)/(mm(1)+mm(2))
      if (arr.eq.2) rmass = mm(2)*mm(3)/(mm(2)+mm(3))
      if (arr.eq.3) rmass = mm(3)*mm(1)/(mm(3)+mm(1))
      xv = -0.5d0 + (sqrt(2.0d0*rmass)*(rdif**2)*sum_val)/pi
    endif
end subroutine vwkb
