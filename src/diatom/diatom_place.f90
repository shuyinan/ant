!**********************************************************************
! Displaced two diatom pairs according to a impact parameter (either
! randomly selectedfrom bmin to bmax, or fix b parameter), initsep
! then sets their relative velocity according to be ecoldd.
! The subroutine is used after the two diatoms have been initialized in
! ro-vibrational states, with coordinates and momenta set in each
! diatom's center-of-mass coordinate system.
! After this subroutine is callled, the atoms' coordinates and
! velocities will be ready for integration of the trajectory.
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_place(xx,pp,mm0,bval,ecoldd,initsep)
    use diatom_param, only: autoev
    implicit none
    double precision, intent(in) :: ecoldd,initsep,bval,mm0(4)
    double precision, intent(inout) :: xx(3,4),pp(3,4)
    double precision :: xdisp(3),vrel,mm12_34,e2
    integer :: i,j

    if (bval.gt.initsep) Then
      write(6,*) 'b paramter cannot larger than initsep!'
      stop
    endif

    !Compute relative velocity
    mm12_34=((mm0(1)+mm0(2))*(mm0(3)+mm0(4)))/(mm0(1)+mm0(2)+mm0(3)+mm0(4))
    !mm12_34=(mm0(1)+mm0(2)+mm0(3)+mm0(4))
    vrel=sqrt(2d0*ecoldd/mm12_34)

    !Compute the displacement of the second molecule, relative to the first.
    !Then displace the second molecule.
    xdisp(1)= bval
    xdisp(2)= 0d0
    xdisp(3)= sqrt((initsep**2d0)- (bval**2d0))
    do j=3,4
        xx(:,j)= xx(:,j) + xdisp
    end do

    !Add half of the relative velocity to each molecule.
    !Set them moving toward each other in the z direction.
    do j=1,2
      pp(3,j)  = pp(3,j)  + 0.5d0*vrel*mm0(j)
      pp(3,j+2)= pp(3,j+2)- 0.5d0*vrel*mm0(j+2)
    end do

    !e2=0d0
    !do i=1,3
    !  e2=e2+2d0*(pp(i,1)**2/mm0(1)+pp(i,2)**2/mm0(2)+pp(i,3)**2/mm0(3)+pp(i,4)**2/mm0(4))
    !enddo
    !print*,'ecol:', ecoldd*autoev
    !print*,'Kinetic energy after displace: ',e2*autoev

end subroutine diatom_place
