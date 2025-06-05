!**********************************************************************
! Get information from file of state (j,v) either fix or randomly
! selected at temperature jvtemp.
! First check file, if not exist, then generate one.
!
! Return state_select(index), which include:
! j,x,edia,rin,rout,tau,probability,cumulative probability
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_getjvstate(filename,jvtemp,mdia,israndomjv, &
                             state_select,diatom_flag,nsurf)
    use diatom_param, only: maxstates,cumprob,totstates
    implicit none
    ! inputs and outputs
    integer, intent(in) :: diatom_flag, nsurf
    logical, intent(in) :: israndomjv
    character (len=*), intent(in) :: filename
    double precision, intent(in) :: jvtemp, mdia(2)
    double precision, intent(inout) :: state_select(8)
    double precision :: state_info(8,maxstates)
    ! internal variables
    integer :: index,indexl,indexu,indexm,indexf
    double precision :: probm,ran1
    ! file read
    logical :: res
    integer :: dum0, dum1, dum2, stat, nstates, i, xjmax

    ! check if file exist, creat one if not.
    inquire(file=trim(filename), exist=res)
    if (.not.res) then
      write(6,*) filename,' does not exist, now generating ...'
      call diatom_genjvstate(filename,mdia,state_info,diatom_flag,nsurf)
      write(6,*) filename,' generated, and will be used ...'
    else
      write(6,*) filename,' does exist, and will be used ...'
      open(unit=201,file=filename,status='old',action='read')

      ! read the first line
      do i=1,5
        read(201,*)
      enddo
      read(201,'(i10)') xjmax
      do i=1,xjmax+9
        read(201,*)
      enddo

      nstates=1
      do
        read(201,iostat=stat,fmt='(3(1x,i6),6(1x,es23.16))') &
                        dum0,dum1,dum2,state_info(3:8,nstates)
        state_info(1,nstates)=dble(dum1)
        state_info(2,nstates)=dble(dum2)
        if (stat.ne.0) exit
        nstates = nstates+1
      enddo
      totstates = nstates-1
      close(201)
    endif

    call diatom_jvprobs(jvtemp, totstates, state_info)

    if (israndomjv) then
      write(6,*) 'Statistical ensembles using one internal temperature mode ...'
      cumprob(:)=state_info(8,:)
      call random_number(ran1)
      index= 0
      if (ran1.le.cumprob(1)) then
      ! Trivial case
        index= 1
      else
        ! Set initial values for the index of the lower bound 'indexl'
        ! and the upper bound 'indexu'.
        indexl= 1
        indexu= totstates
        do while (.true.)
          if (abs(indexu-indexl).le.1)then
            ! This will occur if,cumprob(indexu-1)< ran< cumprob(indexu),
            ! or ran= cumprob(indexu).  Then, set 'index' to be 'indexu'.
            index= indexu
            exit
          else
            ! Tighten the lower and upper bounds.
            indexm= floor(dble(indexl+indexu)/2d0)
            probm= cumprob(indexm)
            if (ran1.gt.probm) then
              ! indexl is too low.
              indexl= indexm
            else
            ! ran.le.probm
            ! indexu is too high.
            indexu= indexm
            endif
          endif
        enddo
      endif
    else
      ! find fix j,v information
      write(6,*) 'Using user provides j, v ...'
      do indexf=1,maxstates
        if (state_info(1,indexf).eq.state_select(1).and. &
          state_info(2,indexf).eq.state_select(2)) then
          index=indexf
          exit
        elseif (indexf.eq.maxstates) then
          write(6,*) 'ERROR: cannot find j=',int(state_select(1)),&
                     ',v=',int(state_select(2)),' state, check files or input!'
          stop
        endif
      enddo
    endif

    state_select(:) = state_info(:,index)

end subroutine diatom_getjvstate
