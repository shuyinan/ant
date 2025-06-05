      subroutine takestep(xp,gvp,y,yo,rhor,rhoro)

! Take a step with the integrator.
! nv:
! nsurf:  current surface
!
      use param, only: mnat, mnsurf,  mnyarray, mnmol
      use c_struct, only: natoms, mm0, indmm, symbolm, cell
      use c_sys, only: eps, hstep, intflag, methflag, nsurft, &
                      &repflag, dtmin
      use c_traj, only: inh, cim, cre, nsurf, time, te, tei

      implicit none
      integer, parameter :: mnmol1=mnmol+1
      integer :: i,j,k,l,nv
      double precision :: y(mnyarray),yo(mnyarray)
      double precision :: dydx(mnyarray),yscal(mnyarray)
      double precision :: hnext,hdid
! xp:     Coordinates at previous step (time - hstep)
! gvp:    Gradients at previous step (time - hstep)
      double precision :: xp(3,mnat),gvp(3,mnat)
!  RVM
      integer :: kels,imin,imax
      double precision :: rhor(mnsurf,mnsurf),rhoro(mnsurf,mnsurf)
      double precision :: rhoi(mnsurf,mnsurf)

! Used to compute energy in adaptive time step 
      double precision :: tmp_y(mnyarray)
      double precision :: tmp_cim(mnsurf), tmp_cre(mnsurf)
      double precision :: tmp_rhor(mnsurf,mnsurf)
      double precision :: tmp_rhoi(mnsurf,mnsurf)
      double precision :: tmp_phase(mnsurf)
      double precision :: tmp, tmp_rho
      double precision :: tmp_ke, tmp_pe, tmp_te
      double precision :: tmp_x(3,natoms), tmp_p(3,natoms)
      double precision :: tmp_pema(mnsurf)
      double precision :: tmp_pemd(mnsurf,mnsurf)
      double precision :: tmp_gpema(3,mnat,mnsurf) 
      double precision :: tmp_gpemd(3,mnat,mnsurf,mnsurf)
      double precision :: tmp_dvec(3,mnat,mnsurf,mnsurf)
      integer :: converged

      integer :: i3, i4

      save hnext
!
!  RVM define option for single-surface calculation
      if(nsurft.gt.1) then
        nv = 6*natoms+3*nsurft
      elseif(nsurft.eq.1) then
        nv = 6*natoms
      endif
!  RVM define kels
      kels = nsurft*(nsurft-1)/2
!  RVM
      if (methflag.eq.4.or.methflag.eq.6.or.methflag.eq.7.or.methflag.eq.8.or.methflag.eq.9) nv = nv + 2*nsurft
! RVM   Add 3*kels variables for integration of bjk, bjk+ and bjk-
      if (intflag.eq.6) then
        if(methflag.ne.4) then
          nv = nv + 2*nsurft + 3*kels
        elseif(methflag.eq.4.or.methflag.eq.6.or.methflag.eq.7.or.methflag.eq.8.or.methflag.eq.9) then
          nv = nv + 3*kels
        endif
      endif
! RVM
      if (inh) nv=nv+2
! put xx and pp and their derivs into a 1-D array for integration
      if (intflag.eq.0.or.intflag.eq.1.or.intflag.eq.6.or.intflag.eq.7) then
        call xptoy(y,dydx,nv,0)
      endif
! Debug information
!      if (idebug) then
!        write(6,*) 'Coord. before calling takestep'
!        do i=1,natoms
!          do j=1,3
!            xtmp(j,i) = xxm(j,i)
!          enddo
!          write(6,'(1x,3f15.6)') ( xxm(j,i)*autoang,j=1,3 )
!        enddo
!      endif


! Bulirsch-Stoer
      if (intflag.eq.0 .or. intflag.eq.8) then
        do i=1,mnyarray
          yscal(i)=1.d0
        enddo


        call bsstep(y,dydx,nv,time,hstep,eps,yscal,hdid,hnext,nsurf)
        hstep=hnext

! RVM Bulirsch-Stoer with Mike Hack's integration method
      elseif (intflag.eq.6) then

        do i=1,mnyarray
          yscal(i)=1.d0
        enddo

!    Store y and rhor at previous step for calculation of hopping probs
        do i=1,mnyarray
          yo(i)=y(i)
        enddo

!  RVM
        if(methflag.ne.4) then
          call getrho(cre,cim,rhor,rhoi,nsurft)

          do i=1,nsurft
            rhoro(i,i) = rhor(i,i)
          enddo
        elseif(methflag.eq.4.or.methflag.eq.6.or.methflag.eq.7.or.methflag.eq.8.or.methflag.eq.9) then
          call getrhocsdm(cre,cim,rhor,rhoi,nsurft)

          do i=1,nsurft
            rhoro(i,i) = rhor(i,i)
          enddo
        endif
!  RVM

        call bsstep(y,dydx,nv,time,hstep,eps,yscal,hdid,hnext,nsurf)
        hstep=hnext

! Runge-Kutta 4th order
       elseif (intflag.eq.1) then
         call rk4(y,dydx,nv,0)
         time=time+hstep

! Verlet type: Simple-, Velocity-, and Beeman
       elseif (intflag.ge.2.and.intflag.le.4) then
         call verlet(xp,gvp,0)
         time=time+hstep

! Liouville approach to Velocity Verlet algorithm
       elseif (intflag.eq.5) then
         call liouv(0)
         time=time+hstep
!
! Adaptive Runge-Kutta 4th order
       elseif (intflag.eq.7) then
         ! save 
         converged=0
         do while (converged==0 .and. hstep > dtmin)
         tmp_y(:)=y(:)
         call rk4(tmp_y,dydx,nv,0)
         !=====the following part is used to compute total energy
         ! assign integrated values to tmp values
         do i=1,natoms
           do j=1,3
             i3=(j-1)*natoms+i
             i4=i3+3*natoms
             tmp_x(j,i)=tmp_y(i3)
             tmp_p(j,i)=tmp_y(i4)
           enddo
         enddo
         do i=1,nsurft
           tmp_phase(i)=tmp_y(6*natoms+i) 
           tmp_cre(i)=tmp_y(6*natoms+nsurft+i)
           tmp_cim(i)=tmp_y(6*natoms+2*nsurft+i)
         enddo
         ! compute kinetic energy
         tmp_ke=0.d0
         do i=1,natoms
           tmp_ke=tmp_ke+( tmp_p(1,i)*tmp_p(1,i) + tmp_p(2,i)*tmp_p(2,i) + &
             &tmp_p(3,i)*tmp_p(3,i) ) /mm0(i)
         enddo
         tmp_ke=0.5*tmp_ke
         ! compute potential energy 
         call getpem(tmp_x,indmm,symbolm,cell,natoms,tmp_pema,tmp_pemd,&
           &tmp_gpema,tmp_gpemd,tmp_dvec,mm0,0,nsurf,999,999)
         call getrho(tmp_cre,tmp_cim,tmp_rhor,tmp_rhoi,nsurft) 
         if (methflag==0 .or. methflag==1 .or. methflag==5) then
           if (repflag==0) then
             tmp_pe = tmp_pema(nsurf)
           else if (repflag==1) then 
             tmp_pe = tmp_pemd(nsurf,nsurf)
           endif
         else if (methflag==2 .or. methflag==3 .or. methflag==4 .or. &
           &methflag==6 .or. methflag==7) then
           if (repflag==0) then
             tmp_pe = 0.d0
             do k=1,nsurft
               tmp_pe = tmp_pe + tmp_rhor(k,k)*tmp_pema(k)
             enddo
           else if (repflag==1) then
             tmp_pe = 0.d0
             do k=1,nsurft
             do l=1,nsurft
               tmp=tmp_phase(l)-tmp_phase(k)
               tmp_rho=(tmp_rhor(k,l)*cos(tmp)+tmp_rhoi(k,l)*sin(tmp))
               tmp_pe = tmp_pe + tmp_rho*tmp_pemd(k,l)
             enddo
             enddo
           endif
         endif ! if (methflag==0 .or. methflag==1 .or. methflag==5) then
         tmp_te = tmp_pe + tmp_ke
         !=====computing total energy finished

         if ( (tmp_te-te) .gt. eps) then
           converged=0
           hstep=hstep*0.5
         else ! converged
           converged=1
           if ( (tmp_te-te) .gt. eps/10) then
             hstep=hstep*2
           endif
         endif 

         if (hstep.lt.dtmin) then
           hstep=dtmin
         endif
         enddo !do while
         call rk4(y,dydx,nv,0)
         time=time+hstep
! Other
       else
         write(6,*)'Dont know intflag = ',intflag
         stop
      endif
!
! transform 1-D array into xx and pp, no need to transfer for Verlet
! RVM
      if (intflag.eq.0.or.intflag.eq.1.or.intflag.eq.6.or.intflag.eq.7) then
        call xptoy(y,dydx,nv,1)
      endif
! Obtain new rhor
      if(intflag.eq.6) then
        call getrho(cre,cim,rhor,rhoi,nsurft)
      endif
! RVM
! Debug information
!      if (idebug) then
!C       write(6,*) 'Difference in xx after calling takestep'
!       write(6,*) 'New xx after calling takestep'
!       do i=1,natoms
!         write(6,'(1x,3f15.6)') ( (xxm(j,i)-xtmp(j,i))*autoang,j=1,3 )
!          write(6,'(1x,3f15.6)') ( xxm(j,i)*autoang,j=1,3 )
!       enddo
!       write(6,*) 'ppm after calling takestep'
!       do i=1,natoms
!         write(6,'(1x,3f15.6)') ( ppm(j,i),j=1,3 )
!       enddo
!      endif
!
      end subroutine takestep
