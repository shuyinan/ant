!**********************************************************************
! Calculates the separation distances at the inner and outer
! turning points, corresponding an effective diatomic potential
! energy curve and a diatomic internal energy.
!
! Inputs:
!  - 'edia' is the diatomic internal energy.
!  - 'xj',  'mdia', 'diatom_flag', and 'nsurf' specify the
!    effective diatomic potential energy curve.
! Ouputs:
!  - 'rin' and 'rout' are the separation distances at the inner
!    and outer turning points, respectively.
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
module diatom_mod
    ! saving several variables for calculating potential
    implicit none
    integer, save :: nsurf_pass, diatom_flag_pass
    double precision, save ::  xj_pass, edia_pass, mdia_pass(2)
end module diatom_mod

subroutine diatom_turn(mdia, edia, xj, rin, rout, diatom_flag, nsurf)
    use diatom_mod, only: xj_pass, nsurf_pass, diatom_flag_pass, &
                          edia_pass, mdia_pass
    implicit none
    integer :: diatom_flag, nsurf
    double precision :: rin, rout, edia, rmin, rmax, &
                        mdia(2), diatom_brent, f_diatom_turn, &
                        xj, emin, emax, ai, bi
    external :: diatom_brent, f_diatom_turn
    double precision, parameter :: tol = 1.0d-12
    ! Calculate the inner and outer turning points given an energy level
    ! rIn and rOut are values to be calculated of turning points
    ! eInt: internal energy, or energy level
    ! xj: integer, rotational quantum number
    edia_pass = edia
    xj_pass = xj
    mdia_pass = mdia
    diatom_flag_pass = diatom_flag
    nsurf_pass = nsurf
    ! get the minimum energy eMin and distance rMin
    call diatom_minmax(rmin, emin, xj, mdia, diatom_flag, nsurf, 1)
    ! get the maximum
    if (xj.ge.0) then
      ! if j >= 0 then get the local maximum/asymptotic energy
      call diatom_minmax(rmax, emax, xj, mdia, diatom_flag, nsurf, -1)
    else if (xj < 0) then
      ! the case of j < 0 is not legal
      write(6,*) 'j =', xj,', which cannot be < 0! Try again.'
      stop
    endif
    ! initialize some paramters for Brent's root finding
    ! bracketing the first turning point
    ai = 0.1d0
    bi = rmin
    if (edia < emin) then
      rIn = rmin
      rOut = rmin
      write(6,*) 'diatomic energy',edia,' is less than the', ' minimum vib', &
                 ' energy ',emin, 'for this value of j (',xj,')'
    else if (edia == emin) then
      rin = rmin
      rout = rmin
    else
      ! now compute the other turning point (outer)
      rin = diatom_brent(ai, bi, f_diatom_turn, tol, 0.d0, 0.d0)
      if (edia > emax) then
        print*, 'failure to bracket outer turning point'
        print*, 'energy level is larger than maximum energy'
        stop
      else
        ai = rmin
        bi = rmax
        rout = diatom_brent(ai, bi, f_diatom_turn, tol, 0.d0, 0.d0)
      endif
    endif
end subroutine diatom_turn

! the below function is used to calculated the difference (potential - energy level)
double precision function f_diatom_turn(r)
    use diatom_mod, only: diatom_flag_pass, xj_pass, edia_pass, &
                            nsurf_pass, mdia_pass
    implicit none
    double precision :: r, pot, dvdr
    call diatom_pot(r,xj_pass,pot,mdia_pass,diatom_flag_pass,nsurf_pass,dvdr,0)
    f_diatom_turn = pot - edia_pass

end function f_diatom_turn
