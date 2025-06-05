!**********************************************************************
! subroutine to calculate the probability density of each state
! in the one-temperature model (Tr = Tv)
! inputs:
! jvtemp: float, the rovib temperature in the one-temperature model
! maxstates: maximum number of rovib states possible, for declaring
! arrays
! nstates: total number of rovib states available
! xjarray, ediaarray: array of rotational quatum number and corresponding
! internal energy
! output
! stateprob: array of probability of each state given by j and e
! stateprob uses values of 2.0 for padding, similar to jason's code
! other variables:
! kb: parameter, boltzmann constant, here in hartree/K
! kbt: kb*T
! qpar: partition function
! cumprob: cumulative probability
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_jvprobs(jvtemp,nstates,state_info)
    use diatom_param, only: maxstates,xjarray,ediaarray, &
                            stateprob,cumprob,kb
    implicit none
    double precision :: jvtemp, kbt, qpar
    integer :: nstates, i
    double precision :: jvals2j1(maxstates), expargvals(maxstates)
    double precision :: state_info(8,maxstates)

    ! initialize some values
    xjarray = state_info(1,:)
    ediaarray = state_info(3,:)
    stateprob(:) = 2.d0
    kbt = kb*jvtemp
    ! now calculate the total probability
    ! create an array with elements (2j_k + 1), k = 1, ntots
    jvals2j1 = 2d0*dble(xjarray) + 1d0
    expargvals = exp((-1d0/kbt)*ediaarray)

    qpar = 0.0d0
    do i = 1, nstates
      qpar = qpar + jvals2j1(i)*expargvals(i)
    enddo

    do i = 1, nstates
      stateprob(i) = (1/qpar)*(jvals2j1(i)*expargvals(i))
      cumprob(i) = sum(stateprob(1:i))
      if (cumprob(i).gt.1d0) cumprob(i)=1d0
    enddo

    state_info(7,:)=stateprob(:)
    state_info(8,:)=cumprob(:)

end subroutine diatom_jvprobs
