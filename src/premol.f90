      subroutine premol(im)

! Precompute information for each atom group.
! xxm, ppm, mmm: temporary storage of xx, pp, mm
! comxxm:        temporary storage of CoM

      use c_struct, only: mmm, xxm, xx0, indatom, symbol0, mm0, natoms, &
                          natom, symbolm, iatom, indmm
      use c_sys, only: nsurft
      use c_initial, only: ewell, vibsel, initx, escatad, jjad, vvad, arrad,  &
                           rrad0, rinad, routad, tauad, pprelad,&
                           ecolad, nsurf0, easym, rasym, bparam, admode, ademod, &
                           bmin0, bmax0, b_min, b_max
      use c_traj, only: zpe


      implicit none
      integer im
      integer i,j,ii,itmp
      double precision mtotal,com(3)

      !zly@start

      !zly@end

      natoms=natom(im)
      write(6,*) 'Precomputing info for AG ',im
      write(6,*) '------------------------------'

! Initialize
      mtotal = 0d0
      do i=1,natoms
        ii=iatom(im)+i-1
        mmm(i)     = mm0(ii)
        mtotal = mtotal + mmm(i)
        symbolm(i) = symbol0(ii)
        indmm(i)   = indatom(ii)
        do j=1,3
          xxm(j,i)=xx0(j,ii)
        enddo
      enddo
!
      call comgen(xxm,mmm,natoms,com,mtotal)
!
! NORMAL MODE METHOD
      zpe(im)=0.d0
      ewell(im)=0.d0

!xxx     if (vibsel(im).ne.0.or.(vibsel(im).eq.0.and.ltunn)) then

      if (vibsel(im).ne.0 .and. initx(im).ne.6) then
        write(6,*) 'Normal mode analysis'
        if (natoms.eq.1) then
          write(6,*) 'Nothing to do for just one atom'
        else
          call normod(im)
        endif

      elseif (initx(im).eq.4) then

! ATOM-DIATOM METHOD RMP14
!     Always: nmol=1, natoms=3, im=1
        write(6,*) 'INITx = 4:  Atom-diatom initial conditions'
        call preatomdiatom(escatad,jjad,vvad,arrad, &
                           rrad0,mmm,rinad,routad,tauad, &
                           pprelad,ecolad,nsurf0,nsurft,easym,rasym, &
                           bparam,admode,ademod, bmin0, bmax0, b_min, b_max)
    !zly@start
    elseif (initx(im).eq.6) then
      write(6,*) 'INITx = 6:  Diatom-diatom initial conditions will read from files!'
    !zly@end

      else
        write(6,*) 'Nothing to do...'
        write(6,*)
      endif

      end subroutine premol

