!**********************************************************************
! diatom_vwkb subroutine for calculating
! continuous vibrational quantum number of a diatom v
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
!
! The integral we need to evaluate, transformed to atomic units,
! is, (with a= rin and b= rout, the inner and outer turning
! points, respectively):
!   xv= -0.5+ ((2m)^0.5/pi)*
!                integral_{a}^{b} [edia- V_{D,eff}(r)]^0.5 dr.
! With the variable transformation,
!   r= r(x)= ((b-a)/2)*x + ((b+a)/2)*x,
! we arrive at the numerical approximation for xv,
!   xv= -0.5+ ((2m)^0.5/pi)*((b-a)/2)^2*
!               sum_{i=1}^{n} [w_i * g(r(x_i))],
! where,
!   g(r)= ((edia- V_{D,eff}(r))/((r-a)(b-r)))^0.5= g(r(x)),
!   x_i= cos(i*pi/(n+1)), and,
!   w_i= (pi/(n+1))* sin^2(i*pi/(n+1)).
! The x_i are called the integration points, and the w_i are
! called the weights. n is the number of integration points.
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_vwkb(edia, xj, xv, rin, rout, mdia, diatom_flag, nsurf)
    ! calculate the vibrational quantum number at energy level edia
    ! using WKB method with Chebyshev-Gauss quadrature for numerical
    ! integration
    ! add output inner and outer turning points
    use diatom_param, only: pi, ncheb
    implicit none
    integer :: i, diatom_flag, nsurf
    double precision :: edia, xv, xj, rin, rout, &
                        pot, val, r, mdia(2), &
                        sum_val, x(ncheb), w(ncheb), &
                        arg, rmass, rmid, rdif, dvdr

    sum_val = 0.0d0
    ! calculate the inner and outer turning points
    call diatom_turn(mdia, edia, xj, rin, rout, diatom_flag, nsurf)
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
        call diatom_pot(r,xj,pot,mdia,diatom_flag,nsurf,dvdr,0)
        if (edia - pot < 0.0d0) then
          ! Note: During development, we noticed that this error
          ! could occur if the turning points were not determined
          ! to sufficient accuracy in 'turn'. If you get this
          ! error, try decreasing the tolerance in 'turn', or
          ! decrease the value for 'ncheb', the number of integration
          ! points.
          !print*, edia, pot
          !print*, 'Energy is less than the potential? Check turning points!'
          !print*, 'The value of edia may not be physical.'
          !read *

          if (abs(edia - pot) < 1d-4) then
            ! the PES may not smooth enough
            val = w(i)*sqrt(abs((edia - pot))/((r - rin)*(rout - r)))
            sum_val = sum_val + val
          else
            print*, 'Energy is less than the potential? Check turning points!'
            print*, 'The value of edia may not be physical.'
            print*, edia, pot
            read *
            stop
          endif

        else
          val = w(i)*sqrt((edia - pot)/((r - rin)*(rout - r)))
          sum_val = sum_val + val
        endif
      enddo

      rmass = mdia(1)*mdia(2)/(mdia(1)+mdia(2))
      xv = -0.5d0 + (sqrt(2.0d0*rmass)*(rdif**2)*sum_val)/pi
    endif
end subroutine diatom_vwkb
