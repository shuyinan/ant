!######################################################################
! The user must provide potential subroutine for any diatom AG that use
! wkb method to initialize.
!
! initx=6: method for initialize coordinate only work for diatom
!
! One can compute diatomic energy by putting other atoms far away.
!######################################################################
subroutine diatom_pot(r,xj,edia,mdia,diatom_flag,nsurf,dvdr,igrad)
    use c_sys, only: potflag
    implicit none

    integer, intent(in) :: nsurf,diatom_flag,igrad
    double precision, intent(in) :: r, xj, mdia(2)
    double precision, intent(out) :: edia, dvdr

    double precision :: rmass,e_centrifugal

    ! parameter for potential function
    double precision, parameter :: re_H2=1.4078d0 !au
    double precision, parameter :: re_OH=1.8368d0 !au
    integer :: repflag
    double precision :: xx(3,4), uu(3,3), vv(3) &
                      , guu(3,4,3,3), gvv(3,4,3) &
                      , dvec(3,4,3,3), cc(3,3)

    double precision :: grad(3,4,1)

    rmass=mdia(1)*mdia(2)/(mdia(1)+mdia(2))
!**********************************************************************
!================== This part defined by user =========================

    !=======OH3
    if(potflag .eq. 14) then !OH3 surface
    xx(:,:)=0d0
    if (diatom_flag.eq.1) then
      !for H2 ground state
      xx(:,1)=0d0
      xx(1,2)=r
      xx(3,3)=100d0
      xx(3,4)=100d0+re_OH

      call pot(igrad,xx,uu,guu,vv,gvv,dvec,cc,repflag)
      dvdr=gvv(1,2,nsurf)

    elseif (diatom_flag.eq.6) then
      !for OH first excited state
      xx(3,1)=100d0
      xx(3,2)=100d0+re_H2
      xx(:,3)=0d0
      xx(1,4)=r

      call pot(igrad,xx,uu,guu,vv,gvv,dvec,cc,repflag)
      dvdr=gvv(1,4,nsurf)

    endif
    
    !=======N4
    else if (potflag.eq.11) then !N4 surface 
    
    if (nsurf==1) then 
    xx(:,:)=0d0
    if (diatom_flag.eq.1) then
      !for N2 ground state
      xx(1,2)=r
      xx(2,3)=100d0
      xx(3,4)=100d0
      call pot(xx(1,:),xx(2,:),xx(3,:),vv(1),grad(1,:,:),grad(2,:,:),grad(3,:,:))
      dvdr=grad(1,2,1)
    else if (diatom_flag.eq.6) then
      xx(2,1)=100d0
      xx(3,2)=100d0
      xx(1,4)=r
      call pot(xx(1,:),xx(2,:),xx(3,:),vv(1),grad(1,:,:),grad(2,:,:),grad(3,:,:))
      dvdr=grad(1,4,1)
    endif
    else 
      write(6,*) "N4 surface only has 1 state"
    endif

    end if ! big if of PES
!**********************************************************************

    ! add rotation if j > 0
    !edia=uu(1,1)
    edia=vv(nsurf)
    if (xj.ge.0) then
      e_centrifugal =0.5d0*xj*(xj+1d0)/(rmass*r**2)
      edia = edia + e_centrifugal
    endif

    dvdr=dvdr-xj*(xj+1d0)/(rmass*r**3)

end subroutine diatom_pot

