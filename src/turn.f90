!**********************************************************************
! TURNING POINT FINDING
! Modified by Linyao Zhang 2018-11-04
!**********************************************************************
module diaturn_mod
    ! saving several variables for calculating potential
    use param, only: mnat
    implicit none
    integer, save :: nsurf_pass, im_pass
    double precision, save ::  xj_pass, edia_pass, mmm(mnat)
end module diaturn_mod

subroutine turn(im, mm, edia, xj, rin, rout, nsurf)
    use param, only: mnat
    use diaturn_mod, only: xj_pass, nsurf_pass, im_pass, edia_pass, mmm
    implicit none
    double precision rin, rout, edia, rmin, rmax, f_diaturn, brent, mm(mnat)
    integer  im, nsurf, iter, opt_max
    double precision xj, emin, emax, tol, ai, bi
    external brent, f_diaturn
    parameter(tol = 1.0d-12)
    ! Calculate the inner and outer turning points given an energy level
    ! rIn and rOut are values to be calculated of turning points
    ! eInt: internal energy, or energy level
    ! xj: integer, rotational quantum number
    edia_pass = edia
    xj_pass = xj
    im_pass = im
    mmm(:) = mm(:)
    nsurf_pass = nsurf
    ! get the minimum energy eMin and distance rMin
    call diamin_max(rmin, emin, xj, im, mm, nsurf, 1)
    ! get the maximum
    if (xj.ge.0) then
      ! if j >= 0 then get the local maximum/asymptotic energy
      call diamin_max(rmax, emax, xj, im, mm, nsurf, -1)
      ! -Yinan changed here. 
      ! now i have rmax computed, if rmax is too small, recompute it with new
      ! bracket value. This can happen when the ax in diamin is close to minimum
      ! for max_opt=-1. Then it searches the wrong direction, and rmax goes all
      ! the way back to r is close to 0.0, i.e. in repulsive region 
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
      endif
    else if (xj < 0) then
      ! the case of j < 0 is not legal
      write(6,*) 'j =', xj,', which cannot be < 0! Try again.'
      stop
    endif

    ! initialize some paramters for Brent's root finding
    ! bracketing the first turning point
    ai = 0.3d0
    bi = rmin
    if (edia < emin) then
      rIn = rmin
      rOut = rmin
      write(6,*)  'diatomic energy',edia,' is less than the', ' minimum vib', &
                  ' energy ',emin, 'for this value of j (',xj,')'
    else if (edia == emin) then
      rin = rmin
      rout = rmin
    else
      ! now compute the other turning point (outer)
      rin = brent(ai, bi, f_diaturn, tol, 0.d0, 0.d0)
      if (edia > emax) then
        print*, 'failure to bracket outer turning point'
        print*, 'energy level is larger than maximum energy'
        stop
      else
        ai = rmin
        bi = rmax
        rout = brent(ai, bi, f_diaturn, tol, 0.d0, 0.d0)
      endif
    endif
end subroutine turn

! the below function is used to calculated the difference (potential - energy level)
double precision function f_diaturn(r)
    use diaturn_mod, only: im_pass, xj_pass, edia_pass, nsurf_pass, mmm
    implicit none
    double precision :: r, pot
    call diapot(r, im_pass, pot, xj_pass, mmm, nsurf_pass)
    f_diaturn = pot - edia_pass
end function f_diaturn
