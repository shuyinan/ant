subroutine preatomdiatom(escat,ji,vi,arri,ri,mm,rin,rout,tau,ppreli,ecoli,nsurf, &
                         nsurft,easym,rasym,bparam,admode,ademod,bmin0,bmax0,b_min,b_max)
! Precompute some information for atom-diatom initial conditions (INITx = 4).
!
! This subroutine assumes three atoms
! INPUT
! escat = total energy
! ji = initial rot state of diatom
! vi = initial vib state of the diatom
! arri = initial arrangement
! ri = initial atom-diatom separation
! mm = masses of the atoms
! OUTPUT
! ecol = energy of collision
! b = impact parameter

    use param, only: mnat, mnsurf, autofs, autoang, autoev
    use c_output, only: maxprint

    implicit none
    integer :: ji, vi, arri,nsurf,nsurft,ia,ib, admode,ademod
    double precision :: xx(3,mnat),pp(3,mnat),mm(mnat),escat,ri, &
                        einti,eroti,evibi,eelec,rmin,rin,rout,ecoli,rmass,term,  &
                        mdum,ppreli,bmin0,bmax0,tau,easym(mnsurf,3),etmp,rasym(mnsurf,3), &
                        bparam, b_min, b_max

    double precision :: ys_v(301), ys_e(301), ys_in(301), ys_out(301)
    integer :: ys_i

    write(6,*)'Asymptotic analysis'
    write(6,*)' surf  arr      Emin (eV)      Rmin (A)'
    do ib=1,3
      do ia=1,nsurft
        !ZLY 11/02/2018 ??????
        call diamin_max(rmin, etmp, 0.d0, ib, mm, ia, 1)
        easym(ia,ib) = etmp
        rasym(ia,ib) = rmin
        !write(6,'(2i5,es15.5,f15.5)')ia,ib,etmp*autoev,rmin*autoang
        if (ia.eq.nsurf.and.ib.eq.arri) rasym(ia,ib) = rmin
      enddo
    enddo

    write(6,'(1x,a,i5,a,i5,a,i5,a,i5)')'Preparing the diatom in arrangement ',arri,  &
      ' with v = ',vi,' j = ',ji,' surface = ',nsurf
    write(6,*)
    eelec = easym(nsurf,arri)
    write(6,*)'Energetics (relative to zero of E)'
    write(6,*)'At the classical minimum in this arrangement:'
    write(6,'(1x,a,20x,f13.5,a)')'Re    = ',rasym(nsurf,arri)*autoang,' A'
    write(6,'(1x,a,20x,es13.5,a)')'Eelec = ',eelec*autoev,' eV'

    if (maxprint) then
      do ys_i=1,301
        ys_v(ys_i)=(ys_i-1)*0.1
        call ewkb2(0,ys_v(ys_i),arri,mm,ys_e(ys_i),ys_in(ys_i),ys_out(ys_i),nsurf)
      enddo
      write(6,*) 'Semiclassical vibrational level'
      write(6,'(A19,A9,A22,A19)') 'vibrationa level', 'energy', 'inner turning point', 'outer turning point'
      do ys_i=1,301
        write(6,'(F14.9,X,F14.9,X,F14.9,X,F14.9)') ys_v(ys_i), ys_e(ys_i), ys_in(ys_i), ys_out(ys_i)
      enddo
    endif 

    call ewkb(0,vi,arri,mm,evibi,rin,rout,nsurf)
    call ewkb(ji,vi,arri,mm,einti,rin,rout,nsurf)
    eroti = einti-evibi
! RMP14
    if (ademod.eq.1) then
      ecoli = escat - einti
    else if (ademod.eq.2) then
      escat = ecoli + einti
    endif

    write(6,'(1x,a,20x,f13.5,a)')'Escat = ',escat*autoev,' eV'
    write(6,'(1x,a,i3,a,i3,a,4x,f13.5,a)')'Eint  = E(v=',vi,',j=',ji,') =',einti*autoev,' eV'
    write(6,'(1x,a,i3,a,i3,a,4x,f13.5,a)')'Evib  = E(v=',vi,',j=',0,') =',evibi*autoev,' eV'
    write(6,'(1x,a,3x,f13.5,a)')'Erot  = Eint  - Evib   = ',eroti*autoev,' eV'
    write(6,'(1x,a,3x,f13.5,a)')'Ecol  = Escat - Eint   = ',ecoli*autoev,' eV'
    write(6,'(1x,a,f13.5,a,f13.5,a)')'Turning points = ',rin*autoang,' and ', rout*autoang,' A'

    if (escat.le.einti) then
      write(6,'(1x,a,e16.8,2a,e16.8)')'Total energy ',escat*autoev,' <  energy of ', &
           ' initial diatomic state ',einti*autoev
      stop
    endif

    call period(einti,ji,arri,mm,rin,rout,tau,nsurf)
    write(6,'(1x,a,3x,f13.5,a)')'Period for the vibration = ',tau*autofs,' fs'

! RMP14
! the next 4 lines were shifted above if block, previously admode=2 failed (slm)
    mdum = mm(1)+mm(2)+mm(3)
    if (arri.eq.1) rmass = mm(3)*(mm(1)+mm(2))/mdum
    if (arri.eq.2) rmass = mm(1)*(mm(2)+mm(3))/mdum
    if (arri.eq.3) rmass = mm(2)*(mm(3)+mm(1))/mdum
!
! mode=1: Zero angular momentum
!     for J=0, l=j, so the range of impact parameters is
!
    if  (admode.eq.1) then
      term = 1.d0/sqrt(2.d0*rmass*ecoli)
      bmax0=dble(ji+1)*term
      bmin0=dble(ji)*term
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Range of impact parameters = ',bmin0*autoang, ' to ',bmax0*autoang,' A'
    else if (admode.eq.2) then ! Mode=2: general impact parameter range specified
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Minimum impact parameter = ',b_min*autoang, ' A'
      write(6,'(1x,a,f13.5,a,f13.5,a)')'Maximum impact parameter = ',b_max*autoang, ' A'
    endif

!   Initial relative momentum
    ppreli = sqrt(2.d0*ecoli*rmass)
    write(6,'(1x,a,3x,f13.5,a,/)')'Initial relative momentum = ',ppreli,' au'

end subroutine preatomdiatom
