subroutine diatomdiatom(xx,pp,nsurf)
! Precompute some information for diatom-diatom initial conditions (INITx = 6).
!
! This subroutine assumes three atoms
! INPUT
! escat = total energy
! jdia(2) = initial rot state of diatom
! vdia(2) = initial vib state of the diatom
! ri = initial atom-diatom separation
! mm = masses of the atoms
! OUTPUT
! ecoldd = energy of collision
! bcal = impact parameter

    use param, only: autofs, autoang, autoev
    use c_struct, only: mm0,nat
    use c_sys, only: nsurft
    use c_output, only: lwrite
    use diatom_param, only: vdia,jdia,arrdd,isetotdd,isecoldd, &
                            isbfix,israndomjv,etotdd,ecoldd, &
                            bfix,bmin,bmax,r0dd,jvtemp, &
                            diatomics_rmin, diatomics_emin, &
                            diatomics_de, diatom_cutoff
    implicit none
    integer ::  nsurf,diatom_flag(2),i, istate, ir
    double precision :: xx(3,4),pp(3,4),mdia(2),state_select(8),ran1
    double precision :: rin,rout,tau,xj,initsep,bcal,rr_c,edia
    character (len=30) :: filename,a1,a2
    integer :: jr, jstate
    logical :: res

    diatom_flag=arrdd
    do i=1,2
      write(a1,'(I5)') i
      write(a2,'(I5)') nsurf
      filename='jvstates'//'_diatom_'//trim(adjustl(a1))//'_surf_'//trim(adjustl(a2))

      if (israndomjv) then
        continue
      else
        jvtemp=100
        state_select(1)=dble(jdia(i))
        state_select(2)=dble(vdia(i))
      endif
      call diatom_getm(nat,mm0(1:4),diatom_flag(i),mdia)
      call diatom_getjvstate(filename,jvtemp,mdia,israndomjv,state_select,diatom_flag(i),nsurf)
      xj=state_select(1)
      edia=state_select(3)
      rin=state_select(4)
      rout=state_select(5)
      tau=state_select(6)
      if (i.eq.1) then
        call diatom_init(rin,rout,tau,xj,mdia,diatom_flag(i),nsurf,xx(:,1:2),pp(:,1:2))
        rr_c=sqrt(dot_product((xx(:,1)-xx(:,2)),(xx(:,1)-xx(:,2))))*autoang
      elseif (i.eq.2) then
        call diatom_init(rin,rout,tau,xj,mdia,diatom_flag(i),nsurf,xx(:,3:4),pp(:,3:4))
        rr_c=sqrt(dot_product((xx(:,3)-xx(:,4)),(xx(:,3)-xx(:,4))))*autoang
      endif
      write(6,*) 'Selected state information:'
      write(6,'(A27,i5)') 'Rotational number j:',int(state_select(1))
      write(6,'(A27,i5)') 'Vibrational number v:',int(state_select(2))
      write(6,'(A27,es22.13,A4)') 'Energy for this state:',state_select(3)*autoev,'eV'
      write(6,'(A27,es22.13,A4)') 'Inner turning point:',state_select(4)*autoang,'A'
      write(6,'(A27,es22.13,A4)') 'Initial separation:',rr_c,'A'
      write(6,'(A27,es22.13,A4)') 'Outer turning point:',state_select(5)*autoang,'A'
      write(6,'(A27,es22.13,A4)') 'Vibration period:',state_select(6)*autofs,'fs'
      write(6,'(A27,es22.13)') 'Probabilitiy of the state:',state_select(7)
    enddo

    if (isetotdd) then
      ecoldd = etotdd - edia
    else
      etotdd = ecoldd + edia
    endif


    if (isbfix) then
      bcal=bfix
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Fix impact parameters = ',bfix*autoang,' A'
    else
      call random_number(ran1)
      bcal = sqrt((bmin**2 + ran1*(bmax**2-bmin**2)))
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Impact parameter randomly selet in range ',bmin*autoang, ' to ',bmax*autoang,' A'
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Random impact parameter = ',bcal*autoang,' A'
    endif

    initsep = r0dd

    call diatom_place(xx,pp,mm0(1:4),bcal,ecoldd,initsep)

    inquire(file=trim("fort.12"), exist=res)
    if (.not.res) then
      write(6,*) 'Diatomic bond dissociation energy will be computed.'
      diatomics_rmin=0.d0
      diatomics_emin=0.d0
      diatomics_de=0.d0
      write(6,'(A70)') 'diatomics pair index,  state,  minimum bond length, e_min,      de'
      do istate=1,nsurft
        do ir=1,6
          call diamin_max(diatomics_rmin(ir,istate), diatomics_emin(ir,istate), &
                &0.d0, ir, mm0, istate, 1)
          call diapot(100.d0,ir,diatomics_de(ir,istate),0.0,mm0,istate)
          diatomics_de(ir,istate)=diatomics_de(ir,istate)-diatomics_emin(ir,istate)
          write(6,'(A9,I3,A11,I3,A7,F9.4,A10,F9.4,A4,F9.4)') ' ',ir,' ', &
            &istate, ' ',diatomics_rmin(ir,istate), ' ',&
            &diatomics_emin(ir,istate), ' ', diatomics_de(ir,istate)
          if (lwrite(12)) write(12,'(I3,3X,I3,3X,F9.4,3X,F9.4,3X,F9.4)') &
            &ir, istate, diatomics_rmin(ir,istate), diatomics_emin(ir,istate), diatomics_de(ir,istate)
        enddo
      enddo 
    else !if (.not.res) then
      write(6,*) 'fort.12 exist, read diatomic bond dissociation energy from file.'
      open(unit=201,file="fort.12",status='old',action='read')
      do istate=1,nsurft
        do ir=1,6
          read(201,'(A9,I3,A11,I3,A7,F9.4,A10,F9.4,A4,F9.4)') &
            &jr,jstate,diatomics_rmin(ir,istate), diatomics_emin(ir,istate),diatomics_de(ir,istate)
        enddo
      enddo
    endif

end subroutine diatomdiatom
