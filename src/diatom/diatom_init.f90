!**********************************************************************
! Generates initial coordinates and momenta for two atoms in a diatom,
! in the diatom's center of mass coordinate system.
! These are based on inputs describing the energy state of the diatom.
!
! Inputs:
!  - 'edia' is the diatomic internal energy.
!  - 'rin' and 'rout' are the separation distances at the inner
!    and outer turning points, respectively.
!    [Note: edia, rin, and rout are all returned by the subroutine
!    'calcedia'; see that subroutine for more information.]
!  - 'tau' is the diatomic vibrational period.  See the subroutine
!    'calctau' for more information.
!  - 'xj' is the continuous rotational quantum number.
!  - 'mdia', 'diatom_flag', and 'nsurf', (along with 'xj'),
!    specify the effective diatomic potential energy curve.
! outputs:
!  - 'xx(3,2)' are the Cartesian coordinates of current diatom
!  - 'pp(3,2)' are the Cartesian momenta of current diatom
!
! Intergration for tdrift before start trajectory, to get random
! vibrational phase
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************

subroutine diatom_init(rin,rout,tau,xj,mdia,diatom_flag,nsurf,xx,pp)
    use diatom_param, only: pi,evecxflag,autoev
    implicit none
    ! inputs and outputs
    integer, intent(in) :: diatom_flag,nsurf
    double precision, intent(in) :: xj,rin,rout,mdia(2)
    double precision, intent(inout) :: xx(3,2),pp(3,2)
    !internal variables
    integer :: i
    double precision :: tau,evecx(3),mfac(2),edia,rr,theta, &
                        phi,snt,cst,snp,csp,ssum,ssumroot, &
                        eta,sne,cse,jrdotjr,evecp(3),pmag, &
                        ranv(2),tdrift,mass_center(3)
    ! for propagation
    double precision :: t,dt,dvdr1,dvdr2,dvdx1(3,2),dvdx2(3,2)
    double precision :: e1,e2

    ! Set the separation distance between the two atoms of the
    ! diatom. This is set to be either the minimum separation
    ! distance 'rin' or the maximum separation distance 'rout',
    ! corresponding to the inner and outer turning points,
    ! respectively.  In this way, there is no component of momentum
    ! along the separation distance axis.
    ! We also set the "drift time" 'tdrift' as explained above.

11  call random_number(ranv(1))
    ranv(1)=ranv(1)*2d0*pi

    if (ranv(1).ge.pi) then
      rr=rout
      tdrift=0.5d0*(ranv(1)-pi)/pi*tau
    else
      rr=rin
      tdrift=0.5d0*ranv(1)/pi*tau
    end if

    ! Define a random unit vector in three-dimensional space. The
    ! diatom will be aligned along it, such that its center of mass
    ! is at the origin.
    evecx=0d0
    if (evecxflag.eq.1) then
      ! First method of selecting a random unit vector:
      ! Choose two angles, theta and phi, which define a unit vector
      ! in spherical coordinates. theta will range from 0 to pi; phi
      ! will range from 0 to 2*pi.  Note that theta is NOT uniformly
      ! distributed from 0 to pi.
      ! This is an implementation of the method discussed in:
      ! D. G.Truhlar and J. T. Muckerman, in Atom-Molecule Collision
      ! Theory: A Guide for the Experimentalist, edited by R. B.
      ! Bernstein (Plenum Press, New York, 1979).
      do i=1,2
        call random_number(ranv(i))
      end do
      theta=acos(2d0*ranv(1)-1d0)
      phi=2d0*pi*ranv(2)
      ! Use the two angles to define the unit vector
      snt=sin(theta)
      cst=cos(theta)
      snp=sin(phi)
      csp=cos(phi)
      evecx(1)=snt*csp
      evecx(2)=snt*snp
      evecx(3)=cst
    else if (evecxflag.eq.2) then
      ! Second method of selecting a random unit vector:
      ! Choose two random numbers (between 0 and 1) such that the sum
      ! of their squares is less than 1. Then, form a unit vector
      ! from those two numbers.
      ! This is an implementation of the method discussed in:
      ! F. J. Vesely, J. Comp. Phys. 47, 291 (1982).
      ssum=10d0
      do while (ssum.ge.1d0)
        do i=1,2
          call random_number(ranv(i))
        end do
       ssum=(ranv(1)**2d0)+ (ranv(2)**2d0)
      end do
      ssumroot=sqrt(1d0-ssum)
      evecx(1)=2d0*ranv(1)*ssumroot
      evecx(2)=2d0*ranv(2)*ssumroot
      evecx(3)=1d0- 2d0*ssum
    end if

    ! Next place the diatom along the unit vector evecx. Place the
    ! first atom of the diatom in the positive direction (relative
    ! to evecx), and place the second atom in the negative direction.
    ! Arrange them so that the center of mass of the diatom is
    ! exactly at the origin.
    !
    ! First get the masses of the two atoms in the diatom.
    mfac(1)=mdia(2)/(mdia(1)+mdia(2))
    mfac(2)=mdia(1)/(mdia(1)+mdia(2))
    do i=1,3
      xx(i,1)=-rr*mfac(1)*evecx(i)
      xx(i,2)= rr*mfac(2)*evecx(i)
    end do

    ! Orient the internal angular momentum vector, using a random angle
    ! 'eta' uniformly distributed from 0 to 2*pi. The internal angular
    ! momentum vector will lie in the plane that is perpendicular
    ! to the random orientation vector 'evecx' defined above.
    call random_number(ranv(1))
    eta=2d0*pi*ranv(1)
    sne=sin(eta)
    cse=cos(eta)
    evecp(1)=-snp*cse-csp*cst*sne
    evecp(2)= csp*cse-snp*cst*sne
    evecp(3)= snt*sne
    ! Get the square of the magnitude of the internal angular
    ! momentum, jrdotjr.
    jrdotjr= (xj+0.5d0)**2d0 - 0.25d0
    pmag=sqrt(jrdotjr)/rr
    ! Now set the values of the momenta. In the center of mass frame,
    ! the momenta of each atom are equal and opposite. See Eq. 7.13
    ! in T. W. B. Kibble and F. H. Berkshire, Classical Mechanics,
    ! 6th ed. (Imperial College Press, London, 2004).
    do i=1,3
      pp(i,1)=-pmag*evecp(i)
      pp(i,2)= pmag*evecp(i)
    end do

    !#######################################################
    ! Integrate for tdrift to get a random vibrational phase
    ! Velocity Verlet Algorithm
    ! r(t+dt) = r(t) + p(t)*dt/m + F(t)*dt^2/2/m
    ! p(t+dt) = p(t) + [F(t) + F(t+dt)]*dt/2
    !#######################################################
    t=0d0
    dt=0.1d0
    call diatom_pot(rr,xj,edia,mdia,diatom_flag,nsurf,dvdr1,1)

    !e1=0d0
    !do i=1,3
    !  e1=e1+0.5d0*pp(i,1)**2/mdia(1)+0.5d0*pp(i,2)**2/mdia(2)
    !enddo
    !e1=e1+edia

    !##################### dvdr to dvdx #####################
    do i=1,3
      dvdx1(i,1)= dvdr1*(xx(i,1)-xx(i,2))/rr
      dvdx1(i,2)=-dvdr1*(xx(i,1)-xx(i,2))/rr
    enddo

    do while (.true.)
      if (t.eq.0d0) then
      !if (t.ge.tdrift) then
        exit
      else
        do i=1,2
          xx(:,i)=xx(:,i)+pp(:,i)*dt/mdia(i)-dvdx1(:,i)*dt**2/mdia(i)/2d0
        enddo

        rr=sqrt(dot_product((xx(:,1)-xx(:,2)),(xx(:,1)-xx(:,2))))
        call diatom_pot(rr,xj,edia,mdia,diatom_flag,nsurf,dvdr2,1)

        !##################### dvdr to dvdx #####################
        do i=1,3
          dvdx2(i,1)= dvdr2*(xx(i,1)-xx(i,2))/rr
          dvdx2(i,2)=-dvdr2*(xx(i,1)-xx(i,2))/rr
        enddo

        do i=1,2
          pp(:,i)=pp(:,i)-(dvdx1(:,i)+dvdx2(:,i))*dt/2d0
        enddo

        dvdx1=dvdx2
        t=t+dt
      endif
    enddo

    !e2=0d0
    !do i=1,3
    !  e2=e2+0.5d0*pp(i,1)**2/mdia(1)+0.5d0*pp(i,2)**2/mdia(2)
    !enddo
    !print*,'Kinetic energy before displace: ',e2*autoev
    !e2=e2+edia

    if (rr.gt.rout.or.rr.lt.rin) then
      write(6,*) 'WARNING: The initial r of the diatom is not within [rin,rou]!'
      write(6,'(3F12.8)') rin,rr,rout
      write(6,*) 'Recalculating...'
      !stop
      goto 11
    endif

    mass_center=(xx(:,1)*mdia(1)+xx(:,2)*mdia(2))/(mdia(1)+mdia(2))
    do i=1,2
      xx(:,i)=xx(:,i)-mass_center
    enddo
    !#######################################################
end subroutine

