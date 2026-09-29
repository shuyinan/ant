      subroutine finalstate

! Computes some quantities after each trajectory finishes.
! Writes some output files.
! comxxfr:   CoM coord. of a fragment
! comvvfr:   CoM velocity of a fragment
! compfr:   CoM velocity of a fragment
! kefrag:    Kinetic energy of a fragment
! relmu:     Reduced mass of two fragments
! relmuag:     Reduced mass of two AGs in a reaction collision run
! kerefr:    Relative kinetic energy between two fragments
! iflin:     0: an atom; 1: linear; 2: non-linear
! bigjtfr(mnfrag):    Overall angular momentum
! bigjfr(3,mnfrag):   Angular momentum vector
! bigj(3):            Temp. Storage of angular momentum
! evibm:              Temp. Storage of vib energy
! evibrot:            Temp. Storage of vib energy
!
      use param, only: mnsurf, mnfrag, mnmol, autoev, autofs, autoang, amutoau
      use c_output, only: lwrite, maxprint
      use c_struct, only: xxf, mm0, mmm, xxm, iflinear, rijco, symbol0, &
                          mmoffr, momiprin, rotaxis, natoms, fragind,&
                          compfr, nfrag, compfr, natinfrag
      use c_sys, only: methflag, nsurft, trajlist, tflag
      use c_initial, only: rasym, easym, arrad, initx, nsurf0
      use c_traj, only: t0react, trxover, ireact, bigj, ppm, weight,  &
                        indtor, nflip, istep, time, ppf, pe, tei, te,  &
                        itrapz, itraj, nsurf, bigjtoti, bigjtot, crei, &
                        cimi, cim, cre, nhop
      use c_term, only: trmax, dihfin, dihd, indfm, outform, indbr, &
                        outbreak, trmax, termflag
      use diatom_param, only: arrdd, diatom_cutoff, diatomics_rmin,&
                              diatomics_emin, diatomics_de

      implicit none
      integer :: i,j,k,arr,index1,festate, pes_ri
      double precision :: pes_r, pes_e, pes_e2
      double precision :: rhor(mnsurf,mnsurf),rhoi(mnsurf,mnsurf),tmp,tmpi, &
                          rr(3),jp(9),jq(9),jm(9),xv,xj,rin,rout,&
                          erotm,evibm,evibrot,erottot,ediatot,kerel,kedia, &
                          xjx,xjy,xjz,eint, edisslimit
!     used for initial condition recompute for non atom-diatom,
!     diatom-diatom systems
      integer :: ia, ib
      double precision :: rmin, etmp 
!     for unit 32, diatom-diatom final state analysis
      double precision :: rr_dd(6), jp_dd(12), jq_dd(12), jm_dd(12)
      double precision :: pe_dia1, pe_dia2
      double precision :: ediatot_12, ediatot_34
      double precision :: eint_12, eint_34
      double precision :: xjx_12, xjy_12, xjz_12, xj_12
      double precision :: xjx_34, xjy_34, xjz_34, xj_34
      double precision :: kedia_AB, kedia_CD
      double precision :: rmin_12, rmin_34
      integer :: r_index1, r_index2
      integer :: istate, ir
      double precision :: atom_kinetic,triatomic_energy
      integer :: a_index, survival_index(3)
      double precision :: pe_survival(3)
      ! center of mass
      double precision :: compp(3), mall, comk
      ! atom - triatom relative
      double precision :: com_t(3), m_t, rel(3), m_a
      double precision :: norm_rel, p1, p2, p_rel, r_m
      double precision :: pp_t(3), pp_a(3)
      double precision :: ke_at

      double precision :: emin_12, emin_34
      double precision :: erotm_12, erotm_34, evibm_12, evibm_34
      double precision :: edisslimit_12, edisslimit_34
      double precision :: rin_12, rout_12, rin_34, rout_34
      double precision :: xv_12, xv_34
      integer :: arr_init, arr_final

!     for unit 31
      integer :: ifrag,iflin(mnfrag), insurf
      double precision :: rr1,rr2,comxxfr(3,mnfrag),comvvfr(3,mnfrag),&
                          relmu(mnfrag,mnfrag),kefrag(mnfrag),&
                          kerefr(mnfrag,mnfrag),comxxm(3), &
                          bigjfr(3,mnfrag),bigjtfr(mnfrag)

! Print of itrapz, the number of times TRAPZ-like methods were used
      write(6,*) 'Number of entry in TRAPZ-like methods = ',itrapz
      write(6,*)

!     get trajectory index1
      if (tflag(2).eq.1) then
        index1 = trajlist(itraj)
      else
        index1 = itraj
      endif

!     check integration
      write(6,*)'Energy conservation'
      write(6,100)'Initial total energy = ',tei*autoev,' eV'
      write(6,100)'Final total energy   = ',te*autoev,' eV'
      write(6,'(1x,a40,es18.8,a)')'Converged to       = ',(te-tei)*autoev,' eV'
      write(6,*)

      write(6,*)   'Angular momentum conservation'
      write(6,100) 'Initial angular mom. = ',bigjtoti(mnmol+1),' au'
      write(6,100) 'Final angular mom.   = ',bigjtot,' au'
      write(6,'(1x,a40,es18.8,a)') 'Converged to      = ',(bigjtot-bigjtoti(mnmol+1)),' au'
      write(6,*)

      write(6,*)'Electronic state population conservation'
      call getrho(crei,cimi,rhor,rhoi,nsurft)
      tmpi = 0.d0
      do i=1,nsurft
       tmpi = tmpi + rhor(i,i)
      enddo
      write(6,102)'                       ','total',(i,i=1,nsurft)
      write(6,103)'Initial populations  = ',tmpi,(rhor(i,i),i=1,nsurft)
      call getrho(cre,cim,rhor,rhoi,nsurft)
      tmp = 0.d0
      do i=1,nsurft
        tmp = tmp + rhor(i,i)
      enddo
      write(6,103)'Final populations    = ',tmp,(rhor(i,i),i=1,nsurft)
      write(6,104)'Converged to         = ',(tmp-tmpi)
      write(6,*)

!     dump final state info
!  correct the final electronic state for mean-field method
!  Note that nsurf is not always the current state for mean-field method
      festate = 1
      if(methflag.eq.2.or.methflag.eq.3.or.methflag.eq.4.or.(methflag.ge.6.and.methflag.le.13)) then
        do i = 2, nsurft
          if(rhor(i,i).gt.rhor(festate,festate)) festate = i
        enddo
      else
        festate = nsurf
      endif
      write(6,*)'Initial electronic state  =',nsurf0
!     write(6,*)'Final electronic state    =',nsurf
      write(6,*)'Final electronic state    =',festate
      if (methflag.eq.1.or.methflag.eq.5) then
      write(6,*)
      write(6,111)'Final stats on hopping events: Total number of hops', &
                ', number of Energetically Allowed hops', &
                ', number of Frustrated and Reflected hops',   &
                ', and number of Frustrated and Ignored hops',  &
                (nhop(i),i=1,4)
      endif
      write(6,*)

      call frag
!     for atom-diatom initial conditions, perform the following analyses, which follow NAT

      if ((initx(1).eq.4) .or. (nfrag.eq.2 .and. natoms.eq.3)) then
        write(6,*)'Perform atom-diatom final state analysis'
        ! if initx(1).ne.4 then the initial condition is not
        ! atom-diatom, so rasym and easym was not computed, so we compute it here 
        if (initx(1).ne.4) then
          write(6,*)'Asymptotic analysis'
          write(6,*)' surf  arr      Emin (eV)      Rmin (A)'
          do ib=1,3
            do ia=1,nsurft
              call diamin_max(rmin, etmp, 0.d0, ib, mmm, ia, 1)
              easym(ia,ib) = etmp
              rasym(ia,ib) = rmin
            enddo
          enddo
        endif
        call rtox(xxf,rr,1)
        ! compute the arrangement that is used to compute other  quantities
        if (rr(1).lt.rr(2).and.rr(1).lt.rr(3)) arr=1
        if (rr(2).lt.rr(1).and.rr(2).lt.rr(3)) arr=2
        if (rr(3).lt.rr(1).and.rr(3).lt.rr(2)) arr=3

        write(6,*)'Initial arrangement       =',arrad
        write(6,*)'Final arrangement         =',arr
        write(6,*)
        call carttojac(xxf,ppf,mm0,jq,jp,jm,0,arr)
        kerel = 0.d0
        kedia = 0.d0
        do i=1,3
          kedia = kedia + jp(i)**2/(2.d0*jm(i)) ! this quantity oscillates as the diatom vibrates and rotates
          kerel = kerel + jp(i+3)**2/(2.d0*jm(i+3)) ! this quantity converges as the fragments separate
        enddo
        write(6,*)'Final diatomic kinetic energy  =', kedia
        write(6,*)'Final relative kinetic energy  =', kerel
        write(6,*)'Final potential energy  =', pe
        erottot = te - kedia - kerel - pe ! should be near zero for total angular momentum zero
        ediatot = pe + kedia ! total diatomic energy
        eint = ediatot - easym(nsurf,arr) ! set zero of energy at the classical equilibrium
        write(6,*)'Final diatomic rotational energy  =', erottot
        write(6,*)'Final diatomic energy  =', ediatot
        write(6,*)'Final diatomic internal energy =', eint
        write(6,*)'Final surface =', nsurf
        write(6,*)'Classical equilibrium energy =', easym(nsurf,arr)
        xjx = jq(2)*jp(3)-jq(3)*jp(2)
        xjy = jq(3)*jp(1)-jq(1)*jp(3)
        xjz = jq(1)*jp(2)-jq(2)*jp(1)
        xj = sqrt(xjx*xjx+xjy*xjy+xjz*xjz) ! rotational quantum number is magnitude of RxP
        xj = xj-0.5d0 ! Bohr-Sommerfeld conditions
        xj = max(0.d0,xj)
        erotm = (xj+0.5d0)**2/(2.d0*rasym(nsurf,arr)**2*jm(1)) ! assume separability
        evibm = eint - erotm
        write(6,*)'Final diatomic rotational quantum number  =', xj
        write(6,*)'Final diatomic vibrational energy  =', evibm
!      compute vibrational action using WKB

!     get asymptotic energy
        call diapot(100.d0,arr,edisslimit,0.d0,mm0,nsurf)
        write(6,*)'Final diatomic potential at dissociation limit =', edisslimit
!     compute diatomic potential energy surface 
        if (maxprint) then
          write(6,*)'Ground state diatomic potential with and without rotational &
          &contribution, j set to 201'
          do pes_ri=1,54
            pes_r=0.6+pes_ri*0.1
            call diapot(pes_r,arr,pes_e2,0.d0,mm0,1)
            call diapot(pes_r,arr,pes_e,201.d0,mm0,1)
            write(6,*) pes_r, pes_e, pes_e2
          enddo 
        endif  
        if (ediatot.lt.edisslimit) then
          !ZLY 11/02/2018
          !call vwkb(arr,mmm,eint,xj,xv,rin,rout,nsurf)
          call vwkb(arr,mmm,ediatot,xj,xv,rin,rout,nsurf)
        else
          write(6,*)'Above the dissociation limit'
          xv=999d0 ! a placeholder value so we are not using an uninitialized variable below  !debugging
        endif

        eint = eint*autoev
        kerel = kerel*autoev
        erotm = erotm*autoev
        evibm = evibm*autoev
!        if (lwrite(30)) write(30,115)index1,nsurf,arr,time*autofs,istep, &
!                   rhor(1,1),rhor(2,2),te*autoev,easym(nsurf,arr)*autoev, &
!                   kerel,eint,evibm,erotm,xv,xj
        if (lwrite(30)) write(30,115)index1,nsurf,arr,time*autofs,istep, &
                   (rhor(i,i),i=1,nsurft),te*autoev,easym(nsurf,arr)*autoev, &
                   kerel,eint,evibm,erotm,xv,xj
! NOTE:  XV is not accurate for SE method, because a pure state is used
!        instead of the mixed state in VWKB!
      endif

! diatom-diatom final state analysis
      if (initx(1).eq.6 .or. (nfrag.eq.2 .and. natoms.eq.4)) then
        write(6,*)'Perform diatom-diatom final state analysis'
        ! if initx(1).ne.6 then the initial condition is not
        ! diatom-diatom, so rasym and easym was not computed, so we compute it here 
        if (initx(1).ne.6) then
          write(6,*)'Asymptotic analysis'
          write(6,*)' surf  arr      Emin (eV)      Rmin (A)'
          do ib=1,3
            do ia=1,nsurft
              call diamin_max(rmin, etmp, 0.d0, ib, mmm, ia, 1)
              easym(ia,ib) = etmp
              rasym(ia,ib) = rmin
            enddo
          enddo
        endif
        call rtox_dd(xxf,rr_dd,1)
        write(6,*)'arrdd', arrdd
        if (arrdd(1)==1 .and. arrdd(2)==6) then 
          arr_init=1
        else if (arrdd(1)==2 .and. arrdd(2)==5) then 
          arr_init=2
        else if (arrdd(1)==3 .and. arrdd(2)==4) then
          arr_init=3
        endif
        write(6,*)'rr_dd', rr_dd(1), rr_dd(2), rr_dd(3)
        write(6,*)'rr_dd', rr_dd(4), rr_dd(5), rr_dd(6)
        if (rr_dd(1)<rr_dd(2) .and. rr_dd(1)<rr_dd(3) .and. &
          &rr_dd(1)<rr_dd(4) .and. rr_dd(1)<rr_dd(5)) then
          arr_final=1 ! AB + CD
        else if (rr_dd(2)<rr_dd(1) .and. rr_dd(2)<rr_dd(3) .and. &
          &rr_dd(2)<rr_dd(4) .and. rr_dd(2)<rr_dd(6)) then
          arr_final=2 ! AC + BD
        else if (rr_dd(3)<rr_dd(1) .and. rr_dd(3)<rr_dd(2) .and. &
          &rr_dd(3)<rr_dd(5) .and. rr_dd(3)<rr_dd(6)) then
          arr_final=3 ! AD + BC
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(2)>diatom_cutoff .and. rr_dd(3)>diatom_cutoff) then 
          arr_final=4 ! A + BCD
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff) then
          arr_final=5 ! B + ACD
        else if (rr_dd(2)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=6 ! C + ABD
        else if (rr_dd(3)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=7 ! D + ABC
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(2)>diatom_cutoff .and. rr_dd(3)>diatom_cutoff &
          & .and. rr_dd(4)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff) then
          arr_final=8 ! A + B + CD
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(2)>diatom_cutoff .and. rr_dd(3)>diatom_cutoff &
          & .and. rr_dd(4)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=9 ! A + C + BD
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(2)>diatom_cutoff .and. rr_dd(3)>diatom_cutoff &
          & .and. rr_dd(5)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=10 ! A + D + BC
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff &
          & .and. rr_dd(2)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=11 ! B + C + AD
        else if (rr_dd(1)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff &
          & .and. rr_dd(3)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff) then
          arr_final=12 ! B + D + AC
        else if (rr_dd(2)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff &
          & .and. rr_dd(3)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff) then
          arr_final=13 ! C + D + AB
        else if (rr_dd(2)>diatom_cutoff .and. rr_dd(4)>diatom_cutoff .and. rr_dd(6)>diatom_cutoff &
          & .and. rr_dd(1)>diatom_cutoff .and. rr_dd(3)>diatom_cutoff .and. rr_dd(5)>diatom_cutoff) then
          arr_final=14 ! A + B + C + D
        endif
        write(6,*)'Initial arrangement       =',arr_init
        write(6,*)'Pre-Final arrangement     =',arr_final
        write(6,*)'Diatom + diatom cutoff    =',diatom_cutoff
        write(6,*)'Arrangement list:'
        write(6,*)'1: AB + CD'
        write(6,*)'2: AC + BD'
        write(6,*)'3: AD + BC'
        write(6,*)'4: A  + BCD'
        write(6,*)'5: B  + ACD'
        write(6,*)'6: C  + ABD'
        write(6,*)'7: D  + ABC'
        write(6,*)'8: A + B + CD'
        write(6,*)'9: A + C + BD'
        write(6,*)'10: A + D + BC'
        write(6,*)'11: B + C + AD'
        write(6,*)'12: B + D + AC'
        write(6,*)'13: C + D + AB'
        write(6,*)'14: A + B + C + D'
        write(6,*)'15: AB* + CD'
        write(6,*)'16: AB + CD*'
        write(6,*)'17: AB* + CD*'
        write(6,*)'18: AC* + BD'
        write(6,*)'19: AC + BD*'
        write(6,*)'20: AC* + BD*'
        write(6,*)'21: AD* + BC'
        write(6,*)'22: AD + BC*'
        write(6,*)'23: AD* + BC*'
        write(6,*)'24: A  + BCD*'
        write(6,*)'25: B  + ACD*'
        write(6,*)'26: C  + ABD*'
        write(6,*)'27: D  + ABC*'
        write(6,*)'28: A + B + CD*'
        write(6,*)'29: A + C + BD*'
        write(6,*)'30: A + D + BC*'
        write(6,*)'31: B + C + AD*'
        write(6,*)'32: B + D + AC*'
        write(6,*)'33: C + D + AB*'

      if (arr_final<4) then ! perform final diatom, diatom analysis
        write(6,*)'Pre-Final arrangement is diatom + diatom'
        !compute center of mass kinetic energy
        compp(:)=0.d0
        mall=0.d0
        do i=1,natoms
          compp(:)=compp(:)+ppm(:,i)
          mall=mall+mmm(i)
        enddo
        comk=0.d0
        do i=1,3
          comk=comk+0.5*compp(i)**2/mall
        enddo
        write(6,*) "Center of mass kinetic energy  = ", comk
        te=te-comk
        call carttojac_dd(xxf,ppf,mm0,jq_dd,jp_dd,jm_dd,0,arr_final)
        kedia_AB = 0.d0
        kedia_CD = 0.d0
        kerel = 0.d0
        do i=1,3
          kedia_AB = kedia_AB + jp_dd(i)**2/(2.d0*jm_dd(i)) 
          kedia_CD = kedia_CD + jp_dd(i+3)**2/(2.d0*jm_dd(i+3))
          kerel = kerel + jp_dd(i+6)**2/(2.d0*jm_dd(i+6))
        enddo
        write(6,*)'Final diatomic 1 kinetic energy =', kedia_AB
        write(6,*)'Final diatomic 2 kinetic energy =', kedia_CD
        write(6,*)'Final relative kinetic energy  =', kerel
        write(6,*)'Final total potential energy  =', pe 
        erottot = te - kedia_AB - kedia_CD - kerel - pe ! should be near zero for total angular momentum zero
        if (arr_final==1) then
          r_index1=1
          r_index2=6
        else if (arr_final==2) then
          r_index1=2
          r_index2=5
        else if (arr_final==3) then
          r_index1=3
          r_index2=4
        endif
        call diamin_max(rmin_12, emin_12, 0.d0, r_index1, mm0, nsurf, 1)
        call diamin_max(rmin_34, emin_34, 0.d0, r_index2, mm0, nsurf, 1)
        write(6,*)'Minimum distance of diatom 1 on final surface', rmin_12
        write(6,*)'Minimum distance of diatom 2 on final surface', rmin_34
        write(6,*)'two indicies', r_index1, r_index2
        write(6,*)'two bonds', rr_dd(r_index1), rr_dd(r_index2)
        call diapot(rr_dd(r_index1),r_index1,pe_dia1,0.d0,mm0,nsurf)
        call diapot(rr_dd(r_index2),r_index2,pe_dia2,0.d0,mm0,nsurf)
        write(6,*)'Final diatomic 1 potential energy =', pe_dia1
        write(6,*)'Final diatomic 2 potential energy =', pe_dia2
        ediatot_12 = pe_dia1 + kedia_AB
        ediatot_34 = pe_dia2 + kedia_CD
        eint_12 = ediatot_12 - emin_12
        eint_34 = ediatot_34 - emin_34
        write(6,*)'Final diatomic 1 total energy =', ediatot_12
        write(6,*)'Final diatomic 2 total energy =', ediatot_34
        write(6,*)'Final diatomic 1 relative total energy =', eint_12
        write(6,*)'Final diatomic 2 relative total energy =', eint_34
        !refine arr_final
        if (eint_12>diatomics_de(r_index1,nsurf) .and. eint_34.le.diatomics_de(r_index2,nsurf)) then 
          if (arr_final==1) arr_final=15
          if (arr_final==2) arr_final=18
          if (arr_final==3) arr_final=21
        else if (eint_12.le.diatomics_de(r_index1,nsurf) .and. eint_34>diatomics_de(r_index2,nsurf)) then
           if (arr_final==1) arr_final=16
          if (arr_final==2) arr_final=19
          if (arr_final==3) arr_final=22
        else if (eint_12>diatomics_de(r_index1,nsurf) .and. eint_34>diatomics_de(r_index2,nsurf)) then
           if (arr_final==1) arr_final=17
          if (arr_final==2) arr_final=20
          if (arr_final==3) arr_final=23
        endif
        xjx_12 = jq_dd(2)*jp_dd(3)-jq_dd(3)*jp_dd(2)
        xjy_12 = jq_dd(3)*jp_dd(1)-jq_dd(1)*jp_dd(3)
        xjz_12 = jq_dd(1)*jp_dd(2)-jq_dd(2)*jp_dd(1)
        xj_12 = sqrt(xjx_12*xjx_12+xjy_12*xjy_12+xjz_12*xjz_12) ! rotational quantum number is magnitude of RxP
        xj_12 = xj_12-0.5d0 ! Bohr-Sommerfeld conditions
        xj_12 = max(0.d0,xj_12)
        xjx_34 = jq_dd(5)*jp_dd(6)-jq_dd(6)*jp_dd(5)
        xjy_34 = jq_dd(6)*jp_dd(4)-jq_dd(4)*jp_dd(6)
        xjz_34 = jq_dd(4)*jp_dd(5)-jq_dd(5)*jp_dd(4)
        xj_34 = sqrt(xjx_34*xjx_34+xjy_34*xjy_34+xjz_34*xjz_34) ! rotational quantum number is magnitude of RxP
        xj_34 = xj_34-0.5d0 ! Bohr-Sommerfeld conditions
        xj_34 = max(0.d0,xj_34)
        write(6,*)'Final diatomic 1 rotational quantum number  =', xj_12
        write(6,*)'Final diatomic 2 rotational quantum number  =', xj_34
        erotm_12 = (xj_12+0.5d0)**2/(2.d0*rmin_12**2*jm_dd(1))
        erotm_34 = (xj_34+0.5d0)**2/(2.d0*rmin_34**2*jm_dd(2))
        evibm_12 = eint_12 - erotm_12
        evibm_34 = eint_34 - erotm_34
        write(6,*)'Final diatomic 1 rotational energy  =', erotm_12
        write(6,*)'Final diatomic 2 rotational energy  =', erotm_34
        write(6,*)'Final diatomic 1 vibrational energy =', evibm_12
        write(6,*)'Final diatomic 2 vibrational energy =', evibm_34
!     get asymptotic energy
        call diapot(100.d0,r_index1,edisslimit_12,0.d0,mm0,nsurf)
        write(6,*)'Final diatomic 1 potential at dissociation limit =', edisslimit_12
        call diapot(100.d0,r_index2,edisslimit_34,0.d0,mm0,nsurf)
        write(6,*)'Final diatomic 2 potential at dissociation limit =', edisslimit_34
!     compute diatomic potential energy surface 
        if (maxprint) then
          write(6,*)'diatomic 1 ground sate potential with and without rotational &
          &contribution, j set to 201'
          do pes_ri=1,54
            pes_r=0.6+pes_ri*0.1
            call diapot(pes_r,r_index1,pes_e2,0.d0,mm0,1)
            call diapot(pes_r,r_index1,pes_e,201.d0,mm0,1)
            write(6,*) pes_r, pes_e, pes_e2
          enddo
          write(6,*)'diatomic 2 ground state potential with and without rotational &
          &contribution, j set to 201'
          do pes_ri=1,54
            pes_r=0.6+pes_ri*0.1
            call diapot(pes_r,r_index2,pes_e2,0.d0,mm0,1)
            call diapot(pes_r,r_index2,pes_e,201.d0,mm0,1)
            write(6,*) pes_r, pes_e, pes_e2
          enddo
        endif
        if (ediatot_12.lt.edisslimit_12) then
          call vwkb(r_index1,mmm,ediatot_12,xj_12,xv_12,rin_12,rout_12,nsurf)
        else
          write(6,*)'Diatomic 1 above the dissociation limit'
          xv_12=999d0 ! a placeholder value so we are not using an uninitialized variable below  !debugging
        endif        
        if (ediatot_34.lt.edisslimit_34) then
          call vwkb(r_index2,mmm,ediatot_34,xj_34,xv_34,rin_34,rout_34,nsurf)
        else
          write(6,*)'Diatomic 2 above the dissociation limit'
          xv_34=999d0
        endif
        write(6,*)'Final diatomic 1 vibrational quantum number  =',xv_12
        write(6,*)'Final diatomic 2 vibrational quantum number  =',xv_34
        kerel = kerel*autoev
        eint_12 = eint_12*autoev
        erotm_12 = erotm_12*autoev
        evibm_12 = evibm_12*autoev
        eint_34 = eint_34*autoev
        erotm_34 = erotm_34*autoev
        evibm_34 = evibm_34*autoev
        if (lwrite(32)) write(32,116)index1,nsurf,arr_final,time*autofs,istep, &
                   &(rhor(i,i),i=1,nsurft),te*autoev,emin_12*autoev, emin_34*autoev,&
                   &kerel,eint_12,evibm_12,erotm_12,xv_12,xj_12, &
                   &eint_34,evibm_34,erotm_34,xv_34,xj_34
      else if (arr_final>3 .and. arr_final<8) then ! if (arr_final<4) then
        write(6,*)'Pre-Final arrangement is atom + triatom'
        ! compute kinetic energy of the atom 
        if (arr_final==4) then !A + BCD
          a_index=1
          survival_index(1)=4 !BC
          survival_index(2)=5 !BD
          survival_index(3)=6 !CD
          m_t=mmm(2)+mmm(3)+mmm(4)
          com_t(:)=(mmm(2)*xxm(:,2)+mmm(3)*xxm(:,3)+mmm(4)*xxm(:,4))/m_t
          pp_t(:)=ppm(:,2)+ppm(:,3)+ppm(:,4)
          pp_a(:)=ppm(:,1)
          rel(:)=xxm(:,1)-com_t(:)
          m_a=mmm(1)
        else if (arr_final==5) then !B + ACD
          a_index=2
          survival_index(1)=2 !AC
          survival_index(2)=3 !AD
          survival_index(3)=6 !CD
          m_t=mmm(1)+mmm(3)+mmm(4)
          com_t(:)=(mmm(1)*xxm(:,1)+mmm(3)*xxm(:,3)+mmm(4)*xxm(:,4))/m_t
          pp_t(:)=ppm(:,1)+ppm(:,3)+ppm(:,4)
          pp_a(:)=ppm(:,2)
          rel(:)=xxm(:,2)-com_t(:)
          m_a=mmm(2)
        else if (arr_final==6) then !C + ABD
          a_index=3
          survival_index(1)=1 !AB
          survival_index(2)=3 !AD
          survival_index(3)=5 !BD
          m_t=mmm(1)+mmm(2)+mmm(4)
          com_t(:)=(mmm(1)*xxm(:,1)+mmm(2)*xxm(:,2)+mmm(4)*xxm(:,4))/m_t
          pp_t(:)=ppm(:,1)+ppm(:,2)+ppm(:,4)
          pp_a(:)=ppm(:,3)
          rel(:)=xxm(:,3)-com_t(:)
          m_a=mmm(3)
        else if (arr_final==7) then !D + ABC
          a_index=4
          survival_index(1)=1 !AB
          survival_index(2)=2 !AC
          survival_index(3)=4 !BC
          m_t=mmm(1)+mmm(2)+mmm(3)
          com_t(:)=(mmm(1)*xxm(:,1)+mmm(2)*xxm(:,2)+mmm(3)*xxm(:,3))/m_t
          pp_t(:)=ppm(:,1)+ppm(:,2)+ppm(:,3)
          pp_a(:)=ppm(:,4)
          rel(:)=xxm(:,4)-com_t(:)
          m_a=mmm(4)
        endif
        !compute center of mass kinetic energy
        compp(:)=0.d0
        mall=0.d0
        do i=1,natoms
          compp(:)=compp(:)+ppm(:,i)
          mall=mall+mmm(i)
        enddo 
        comk=0.d0
        do i=1,3
          comk=comk+0.5*compp(i)**2/mall
        enddo 
        norm_rel=0.d0
        do i=1,3
          norm_rel=norm_rel+rel(i)*rel(i)
        enddo
        norm_rel=sqrt(norm_rel)
        rel(:)=rel(:)/norm_rel
        r_m=m_a*m_t/(m_a+m_t)
        p1=0.d0
        p2=0.d0
        do i=1,3
          p1=p1+pp_a(i)*rel(i)
          p2=p2+pp_t(i)*rel(i)
        enddo
        p_rel=p1-p2
        ke_at=0.5*p_rel*p_rel/r_m
        write(6,*) "Center of mass kinetic energy  = ", comk
        write(6,*) "atom-triatom relative translation kinetic energy = ", ke_at
        atom_kinetic=0.d0
        do i=1,3
          atom_kinetic=atom_kinetic+0.5*ppf(1,a_index)**2/mm0(a_index)
        enddo
        !triatomic internal energy + atom potential energy
        !triatomic_energy=te-atom_kinetic 
        triatomic_energy=te-comk-ke_at
        !compute the total potential energy of atom + atom + diatom
        do i=1,3
          call diapot(rr_dd(survival_index(i)),survival_index(i),pe_survival(i),0.d0,mm0,nsurf) 
          !atom + triatom - atom + atom + diatom potential 
          pe_survival(i)=triatomic_energy-pe_survival(i)
        enddo      
        !refine arr_final
        if (pe_survival(1)>0.d0 .or. pe_survival(2)>0.d0 .or. pe_survival(3)>0.d0) then
          if (arr_final==4) arr_final=24
          if (arr_final==5) arr_final=25
          if (arr_final==6) arr_final=26
          if (arr_final==7) arr_final=27
        endif
        if (lwrite(32)) write(32,116)index1,nsurf,arr_final,time*autofs,istep, &
                &(rhor(i,i),i=1,nsurft),te*autoev
      else if (arr_final>7 .and. arr_final<14) then ! if (arr_final<4) then
        write(6,*)'Pre-Final arrangement is atom + atom + diatom'
        if (arr_final==8) r_index1=6
        if (arr_final==9) r_index1=5
        if (arr_final==10) r_index1=4
        if (arr_final==11) r_index1=3
        if (arr_final==12) r_index1=2
        if (arr_final==13) r_index1=1
        !compute center of mass kinetic energy
        compp(:)=0.d0
        mall=0.d0
        do i=1,natoms
          compp(:)=compp(:)+ppm(:,i)
          mall=mall+mmm(i)
        enddo
        comk=0.d0
        do i=1,3
          comk=comk+0.5*compp(i)**2/mall
        enddo
        write(6,*) "Center of mass kinetic energy  = ", comk
        call carttojac_dd(xxf,ppf,mm0,jq_dd,jp_dd,jm_dd,0,arr_final)
        kedia_AB = 0.d0
        do i=1,3
          kedia_AB = kedia_AB + jp_dd(i)**2/(2.d0*jm_dd(i))
        enddo
        write(6,*)'Final diatomic 1 kinetic energy =', kedia_AB 
        call diamin_max(rmin_12, emin_12, 0.d0, r_index1, mm0, nsurf, 1)
        write(6,*)'Minimum distance of diatom 1 on final surface', rmin_12
        call diapot(rr_dd(r_index1),r_index1,pe_dia1,0.d0,mm0,nsurf)
        write(6,*)'Final diatomic 1 potential energy =', pe_dia1
        ediatot_12 = pe_dia1 + kedia_AB
        eint_12 = ediatot_12 - emin_12
        write(6,*)'Final diatomic 1 total energy =', ediatot_12
        write(6,*)'Final diatomic 1 relative total energy =', eint_12
        !refine arr_final
        if (eint_12>diatomics_de(r_index1,nsurf)) then
          if (arr_final==8) arr_final=28
          if (arr_final==9) arr_final=29
          if (arr_final==10) arr_final=30
          if (arr_final==11) arr_final=31
          if (arr_final==12) arr_final=32
          if (arr_final==13) arr_final=33
        endif
        if (lwrite(32)) write(32,116)index1,nsurf,arr_final,time*autofs,istep, &
                   &(rhor(i,i),i=1,nsurft),te*autoev
      endif ! if (arr_final<4) then
      endif

!
!     for dissociation termination conditions, compute some quantities
!   Termflag = 3 and termflag = 5
      if (termflag.eq.3 .or. termflag.eq.5) then
        write(6,*) 'Final state analysis for TERMFLAG = ',termflag
        if (outbreak.ne.0) then
          write(6,*) 'Broke a ',symbol0(indbr(outbreak,1)),'-',  &
           symbol0(indbr(outbreak,2)),  &
           ' bond with atoms indices',indbr(outbreak,1), &
           ' and ',indbr(outbreak,2)
!   RVM & DAB
        else
          write(6,*) 'No dissociation for this trajectory'
        endif
        if (outform.ne.0) then
          write(6,*) 'Formed a ',symbol0(indfm(outform,1)),'-',  &
           symbol0(indfm(outform,2)),  &
           ' bond with atoms indices',indfm(outform,1),  &
           ' and ',indfm(outform,2)
!   RVM & DAB
        else
          write(6,*) 'No bond formation for this trajectory'
        endif
        write(6,*) 'Assigning fragment # based on bonding formation'
      endif
!   Termflag = 8
      if(termflag.eq.8) then
         write(6,*) 'Final state analysis for TERMFLAG = ',termflag
         if(nflip.gt.0) then
            do i = 1, nflip
              write(6,'(2X,a,4(i2,a),f9.2,a,es14.6)') 'Torsion angle ', &
              dihd(1,indtor(i)),'-',dihd(2,indtor(i)),'-',      &
              dihd(3,indtor(i)),'-',dihd(4,indtor(i)),' rotate to ',  &
              dihfin(i), '  with weight = ', weight
            enddo
         else
            write(6,*) 'No internal rotation occurs '
         endif

      endif
!
!  Print out fragment information for termflag = 3,4,5
!      if (termflag.ge.3 .and. termflag.le.5) then
      if (maxprint) then
       call rijmatr
       ! Yinan moved this to top
       !call frag
       write(6,*) 'Fragment analysis information'
       write(6,*) 'Number of fragments found: ',nfrag
       do ifrag=1,nfrag
!        Initialize
         do j=1,3
           compfr(j,ifrag) = 0.d0
         enddo
         write(6,*) 'Analyzing fragment ',ifrag
         write(6,*) 'Coordinates: '
         write(6,'(1x,74a1)') ('-',i=1,74)
         write(6,2000) '#','Index','Symbol','x','y','z'
         write(6,'(1x,74a1)') ('-',i=1,74)
         do k=1,natinfrag(ifrag)
!          put this frag's info into a single array
           mmm(k) = mm0(fragind(k,ifrag))
           do j=1,3
             xxm(j,k)  = xxf(j,fragind(k,ifrag))
             ppm(j,k)  = ppf(j,fragind(k,ifrag))
             compfr(j,ifrag) = compfr(j,ifrag)+ppm(j,k)
           enddo
           write(6,2050) k,fragind(k,ifrag),symbol0(fragind(k,ifrag)), &
              (xxm(j,k)*autoang,j=1,3)
         enddo
         write(6,'(1x,74a1)') ('-',i=1,74)
!        Move this fragment to its own CoM
         natoms=natinfrag(ifrag)
         call comgen(xxm,mmm,natoms,comxxm,mmoffr(ifrag))
!        Get comxx of this fragment from comxxm
         do j=1,3
           comxxfr(j,ifrag) = comxxm(j)
         enddo
!        Call rotprin to see if this frag is an atom, linear or
!        non-linear poly-atom
         call rotprin(xxm,mmm,natoms,momiprin,rotaxis,iflin(ifrag))
!        Angular momentum of this fragment
         iflinear=iflin(ifrag)
         call angmom(iflinear,bigj,ppm,xxm,natoms,bigjtfr(ifrag))
!        Get angular moment of this fragment from bigjm
         do j=1,3
           bigjfr(j,ifrag) = bigj(j)
         enddo
!        Translation energy of this fragment
         kefrag(ifrag) = 0.d0
         do j=1,3
           comvvfr(j,ifrag)=compfr(j,ifrag)/mmoffr(ifrag)
           kefrag(ifrag) = kefrag(ifrag) + compfr(j,ifrag)**2
         enddo
         kefrag(ifrag) = kefrag(ifrag)/(2.d0*mmoffr(ifrag))
       enddo ! do ifrag=1,nfrag
!      Relative translation energy
       do i=1,nfrag
         do j=i+1,nfrag
           kerefr(i,j) = 0.d0
           relmu(i,j) = mmoffr(i)*mmoffr(j)/(mmoffr(i)+mmoffr(j))
           do k=1,3
             kerefr(i,j) = kerefr(i,j) + ( compfr(k,j) - compfr(k,i) )**2
           enddo
           kerefr(i,j) = kerefr(i,j)/(2.d0*relmu(i,j))
         enddo
       enddo
!      CoM
       write(6,*) 'Center of mass coordinate (A)'
       write(6,'(1x,74a1)') ('-',i=1,74)
       write(6,2060) 'Fragment','Mass','x','y','z'
       write(6,'(1x,74a1)') ('-',i=1,74)
       do ifrag=1,nfrag
         write(6,2070) ifrag,mmoffr(ifrag)/amutoau,  &
                  (comxxfr(j,ifrag)*autoang,j=1,3)
       enddo
       write(6,'(1x,74a1)') ('-',i=1,74)
!      CoM Velocity
       write(6,*) 'Center of mass velocity (au)'
       write(6,'(1x,74a1)') ('-',i=1,74)
       write(6,2060) 'Fragment','KE(eV)','x','y','z'
       write(6,'(1x,74a1)') ('-',i=1,74)
       do ifrag=1,nfrag
         write(6,2070) ifrag,kefrag(ifrag)*autoev,  &
                       (comvvfr(j,ifrag),j=1,3)
       enddo
       write(6,'(1x,74a1)') ('-',i=1,74)
!      Angular momentum around its CoM
       write(6,*) 'Angular momentum (au) around the CoM of a fragment'
       write(6,*) 'Single atoms are not shown'
       write(6,'(1x,74a1)') ('-',i=1,74)
       write(6,2060) 'Frag','Tot(au)','x','y','z'
       write(6,'(1x,74a1)') ('-',i=1,74)
       do ifrag=1,nfrag
         if (natinfrag(ifrag).ge.2) write(6,2070) ifrag,bigjtfr(ifrag), &
                       (bigjfr(j,ifrag),j=1,3)
       enddo
       write(6,'(1x,74a1)') ('-',i=1,74)
! Relative translation speed, its vector, distance between CoM
       if (nfrag.gt.1) then
         write(6,*) 'Relative translation speed and its vector'
         write(6,'(1x,80a1)') ('-',i=1,80)
         write(6,2080) 'Frag','Frag','R (A)','Vrel (A/fs)','x','y','z'
         write(6,'(1x,80a1)') ('-',i=1,80)
         do i=1,nfrag
           do j=i+1,nfrag
             tmp=0.d0
             tmpi=0.d0
             do k=1,3
               tmp=tmp+(comvvfr(k,j)-comvvfr(k,i))**2
               tmpi=tmpi+(comxxfr(k,j)-comxxfr(k,i))**2
             enddo
             tmp=sqrt(tmp)
             tmpi=sqrt(tmpi)
             write(6,2090) i,j,tmpi*autoang,tmp*autoang/autofs,  &
               ( ((comvvfr(k,j)-comvvfr(k,i))*autoang/autofs ), k=1,3 )
           enddo
         enddo
         write(6,'(1x,80a1)') ('-',i=1,80)
       endif
      endif
      if (termflag.eq.6 .and. ireact.eq.1) then
        write(6,2100) 'Sticking time for trajectory ',itraj,' is ',  &
           (trxover-t0react)*autofs,' fs'
        write(6,*) 'trxover,t0react,bndbr,ind1,ind2',trxover*autofs, &
          t0react*autofs,trmax(1)*autoang,indbr(1,1),indbr(1,2),     &
          rijco(indbr(1,1),indbr(1,2))*autoang
      endif
!
!  Weight of each trajectory
!
      write(6,'(1x,a,es14.6e3)') 'Weight of this trajectory is ',weight
!
! All formats
 100  format(1x,a40,f18.8,a)
 102  format(1x,a,10x,a,100i15)
 103  format(1x,a,100f15.5)
 104  format(1x,a,e18.8)
 115  format(1x,3i7,f25.10,i15,100f25.10)
 116  format(1x,3i7,f25.10,i15,100f25.10)
 1031 format(1x,3i5,100f15.5)
 2000 format(1x,3a10,3a14)
 2050 format(1x,2i10,a10,3f14.8)
 2060 format(1x,a8,4a14)
 2070 format(1x,i8,f14.6,3f14.8)
 2080 format(1x,2a5,5a14)
 2090 format(1x,2i5,5f14.8)
 2100 format(1x,a,i5,a,f14.2,a)
 111  format(1x,4a,4i7)

      end subroutine finalstate
