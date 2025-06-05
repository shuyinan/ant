!**********************************************************************
! Generating all possible ro-vib states of a diatomic molecule.
!
! Input:
! 'filename': file name for storing finial information.
! 'jvtemp': temperature for calculating probability of each state.
! 'mdia': is the mass of the two atoms.
!
! Output:
! xjmax: the j max value, i.e. if j is beyond this value then the
! potential energy surace is purely repulsive
! totstates: total number of rotational and vibrational states
! stidx: array of integer, indices of each rovib state
!
! general outline:
! Start with the value of xj = 0,
! attempt to calculate the internal energy of each v state
! if the internal energy is reasonable (the diatom_ewkb subroutine
! returns - 100.d0 if the energy is too close to the limit, or
! bisection takes many iterations),
! then append the j, v, edia, rin
! and rout value to  the correspinding array,
! then increase the v value by 1 until all the diatom_ewkb returns
! a non-physical value.
! Then increase the j value by 1 and start again (from v = 0)
! the process is looped until at a value xj where
! diatom_ewkb returns non-physical  value even for v = 0 (edia = -100.d0)
! then this j is beyond the maximum
! j allowed, so stop the loop and return jmax = j - 1
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_genjvstate(filename,mdia,state_info,diatom_flag,nsurf)
    use diatom_param, only: maxstates,xjarray,xvarray,ediaarray,rinarray, &
                            routarray,tauarray,stateprob,cumprob,maxjstate, &
                            totstates
    implicit none
    integer, intent(in) :: diatom_flag, nsurf
    double precision, intent(in) ::  mdia(2)
    character (len=*), intent(in) :: filename
    double precision, intent(out) :: state_info(8,maxstates)

    integer :: xj, xv, xjmax, nbound, nqsbound, i, index
    integer :: stidx(maxstates)
    ! index start from 0 (j: 0-xjmax)
    double precision :: rmin(0:maxjstate), rmax(0:maxjstate), &
                        emin(0:maxjstate), emax(0:maxjstate), &
                        xvmax(0:maxjstate)
    double precision :: r_temp, e_bound, dummy, dvdr
    double precision :: edia, rin, rout, tau

    open(unit=201,file=filename,status='replace',action='write')
    nbound = 0
    nqsbound = 0
    xj = 0
    totstates = 0

    ! get enery e_bound
    call diatom_minmax(r_temp, e_bound, 0d0, mdia, diatom_flag, nsurf, -1)
1   call diatom_minmax(rmin(xj), emin(xj), dble(xj), mdia, diatom_flag, nsurf,  1)
    call diatom_minmax(rmax(xj), emax(xj), dble(xj), mdia, diatom_flag, nsurf, -1)
    if (rmax(xj).lt.0) goto 3
    call diatom_vwkb(emax(xj), dble(xj), xvmax(xj), rin, rout, mdia, diatom_flag, nsurf)

    xv = -1
2   xv = xv + 1
    if (xv<=xvmax(xj)) then
      call diatom_ewkb(dble(xv), dble(xj), mdia, edia, rin, rout, diatom_flag, nsurf)
      call diatom_tau(tau,edia,rin,rout,dble(xj),mdia,diatom_flag,nsurf)

      if (edia > e_bound) then
        nqsbound = nqsbound + 1
      else
        nbound = nbound + 1
      endif

      totstates = totstates + 1
      stidx(totstates) = totstates
      xjarray(totstates) = xj
      xvarray(totstates) = xv
      ediaarray(totstates) = edia
      rinarray(totstates) = rin
      routarray(totstates) = rout
      tauarray(totstates) = tau
      state_info(1:6,totstates) = (/dble(xj),dble(xv),edia,rin,rout,tau/)

      !print*,xj,xv,edia
      if (totstates.ge.maxstates) then
        write(201,*) 'ERROR (diatom_genjvstate): Number of available states '// &
                   'exceeds maximum allowed value. Increase maxstates.'
        stop
      endif
      go to 2
    else
      ! if no vibraional states are available for
      ! xj then we have reached jmax
      ! exit the loop
      if (xv==0) then
        go to 3
      else
        xj = xj + 1
        go to 1
      endif
    endif
3   xjmax = xj - 1

    write(201,*) 'Potential energy surface number:'
    write(201,'(i10)') nsurf
    write(201,*) 'Diatomic arrangement number:'
    write(201,'(i10)') diatom_flag
    write(201,*) 'Total number of rotational levels:'
    write(201,'(i10)') xjmax
    write(201,*) 'Maximum number of vibrational levels:'
    write(201,'(i10)') int(maxval(xvmax))+1
    write(201,*) 'Number of ro-vibrational levels (total, bound, quasibound):'
    write(201,'(3i10)') totstates, nbound, nqsbound
    write(201,*)
    write(201,'(2(1x,A6),4(1x,A23))') 'j','vmax','rmin [bohr]','emin [hartree]', &
                                              'rmax [bohr]', 'emax [hartree]'
    do i=0,xjmax
      write(201,'(2(1x,i6),4(1x,es23.16))') i,int(xvmax(i)),rmin(i),emin(i),rmax(i),emax(i)
    enddo
    write(201,*)

    write(201,'(3(1x,A6),4(1x,A23))') &
                                     'Index','j','v','edia [hartree]','rin [bohr]', &
                                     'rout [bohr]','tau [hbar/hartree]'
    do i=1,totstates
      write(201,'(3(1x,i6),4(1x,es23.16))') i,int(state_info(1:2,i)),state_info(3:6,i)
    enddo
    close(201)
    return
end subroutine diatom_genjvstate
