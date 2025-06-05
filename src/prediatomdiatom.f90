subroutine prediatomdiatom(etotdd,ecoldd,jdia,vdia,bcal,bmin,bmax,ri,mm,rin,rout,tau, &
                           nsurf,nsurft,)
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

    use param, only: mnat, mnsurf, autofs, autoang, autoev
    use c_diatom

    implicit none
    integer ::  nsurf,nsurft,ia,ib,i
    double precision :: xx(3,mnat),pp(3,mnat),mm(mnat),escat,ri, &
                        einti,eroti,evibi,eelec,rmin,rin,rout,ecoli,rmass,term, &
                        mdum,ppreli,bmin0,bmax0,tau,easym(mnsurf,3),etmp,rasym(mnsurf,3), &
                        bcal, bmin, bmax


    do i=1,2
      !information store in file (unit in au)
      if (israndomjv) then
        !call getjvfromladder()
        jdia(i)=1
        vdia(i)=1
      else
        !call getjvfromfile()
        jdia(i)=0
        vdia(i)=0
      endif

      write(6,'(1x,a,i5,a,i5,a,i5,a,i5)')'Preparing diatom ',i,  &
            ' with v = ',vdia(i),' j = ',jdia(i),' surface = ',nsurf

      write(6,'(1x,a,f13.5,a,f13.5,a)')'Turning points = ',rin*autoang,' and ', rout*autoang,' A'
      write(6,'(1x,a,20x,f13.5,a)')'R@Emin = ',rmin*autoang,' A'
      write(6,'(1x,a,20x,f13.5,a)')'R@Emax = ',rmax*autoang,' A'

      write(6,'(1x,a,i3,a,i3,a,4x,f13.5,a)')'Eint  = E(v=',vdia(i),',j=',jdia(i),') =',eint*autoev,' eV'
      write(6,'(1x,a,i3,a,i3,a,4x,f13.5,a)')'Evib  = E(v=',vdia(i),',j=',0,') =',evib*autoev,' eV'
      write(6,'(1x,a,3x,f13.5,a)')'Erot  = Eint  - Evib   = ',erot*autoev,' eV'
      write(6,'(1x,a,20x,f13.5,a)')'Etot   = ',etotdd*autoev,' eV'
      write(6,'(1x,a,3x,f13.5,a)')'Ecol  = Etot - Eint   = ',ecoldd*autoev,' eV'

      if (i.eq.1) mmd(1:2)=mm(1:2)
      if (i.eq.2) mmd(1:2)=mm(3:4)

      call diatom_init(rin,rout,tau,jdia(i),mmd,xx,pp,rr,tdrift)
    enddo

    if (isbfix) then
        bcal = bfix/autoang
        write(6,'(1x,a,f13.5,a,f13.5,a)')'Fix impact parameters = ',bfix,' A'
    else
        !Set a random impact factor. The displacement (of only the second
        !molecule) will be in the x-direction.
        call random_number(ran1)
        bcal = (bmin**2 + ran1*(bmax**2-bmin**2))/autoang
        write(6,'(1x,a,f13.5,a,f13.5,a)')'Impact parameter randomly selet in range ',bmin, ' to ',bmax,' A'
        write(6,'(1x,a,f13.5,a,f13.5,a)')'Random impact parameter = ',bcal*autoang,' A'
    end if

    call diatom_place(ecoldd,xx,pp,bcal,tdrift,mm)

end subroutine prediatomdiatom
