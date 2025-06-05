      subroutine atomdiatom(arr,rho,ecol,bmin0, bmax0, jj,  &
                            rin,rout,tau,ppreli,mm,xx,  &
                            pp,bparam,admode, b_min, b_max)

!     monte carlo selection of initial conditions for 
!     the atom-diatom initial conditions (INITx = 4)
!     Some of these routines were borrowed (with modifications)
!     from NAT8.1.
!   INPUT
! jj              : rotational quantum number
! rho             : Initial separation
! rin             : Inner turning point of initial diatom
! rout            : Outer turning point of initial diatom
! tau             : Period in au of initial diatom
! bmax0           : Maximum impact parameter in au, if modeling J=0 scattering (admode=1)
! bmin0           : Minimum impact parameter in au, if modeling J=0 scattering (admode=1)
! b_min           : the minimum impact parameter, used if admode=2 
! b_max           : the maximum impact parameter, used if admode=2 
! bparam          : not used 
! ppreli          : Initial relative momenta in au
! ecol            : Initial energy in au
!   OUTPUT
! xx,pp

      use param, only: mnat, pi, autoang

      implicit none
! input
      integer :: arr, jj, admode
      double precision :: rho,ecol,rin,rout,tau,ppreli
      double precision :: mi,mj,mm(mnat),xx(3,mnat),pp(3,mnat), bparam, b_min, b_max   

! local
      integer :: i,irel,ii,ij
      double precision :: tin,tout,dist,rr,eta,cmom,thetap,phip,cosn
      double precision :: thetar,t,arg,xvec(5),tmp(12),r(3),r1(3),r2(3), &
                          r3(3),rd(3), ran(5)
     
      double precision :: phi,snt,cst,snp,csp,sne,cse,bmax0,bmin0,bsq
      double precision :: theta,mdum,rmass,xji,ppo,xxo

      do i=1,5
        call random_number(ran(i))
        xvec(i) = ran(i)
      enddo

      xji = dble(jj)+0.5d0

      xxo=2.0d0*xvec(1)-1.0d0
      theta=acos(xxo)
      phi=2.0d0*pi*xvec(2)
      eta=2.0d0*pi*xvec(3)

      if (admode.eq.1) then ! modeling J = 0 scattering
        bsq = bmin0**2 + xvec(4)*(bmax0**2-bmin0**2)
        write(6,*) "Impact parameter (in Angstrom):",sqrt(bsq)*autoang
      else if (admode.eq.2) then ! general impact parameter range
        bsq = b_min**2 + xvec(4)*(b_max**2-b_min**2)
        write(6,*) "Impact parameter (in Angstrom):",sqrt(bsq)*autoang
      endif

      t = tau*xvec(5)

      mdum=(mm(1)+mm(2)+mm(3))
      if (arr.eq.1) rmass = mm(3)*(mm(1)+mm(2))/mdum
      if (arr.eq.2) rmass = mm(1)*(mm(2)+mm(3))/mdum
      if (arr.eq.3) rmass = mm(2)*(mm(3)+mm(1))/mdum

      tin = t
      tout = t-tau/2.0d0   

      if (tout.ge.0.0d0) then
        rr = rout
        dist = ppreli*tout/rmass
      else
        rr = rin
        dist = ppreli*tin/rmass
      endif

      snt=sin(theta)
      cst=cos(theta)
      snp=sin(phi)
      csp=cos(phi)
      sne=sin(eta)
      cse=cos(eta)

! ...   initialize coordinates

      tmp(1)=rr*snt*csp
      tmp(2)=rr*snt*snp
      tmp(3)=rr*cst
      tmp(4)=0.0d0 
      tmp(5) = sqrt(bsq)
      tmp(6) = -sqrt(rho**2-bsq)-dist
! ...   initialize momenta
      ppo=xji/rr

! RMP14
!        tmp(7)=ppo*(snp*cse-csp*cst*sne)
!        tmp(8)=-ppo*(csp*cse+snp*cst*sne)
!        tmp(9)=ppo*snt*sne

      tmp(7)=-ppo*(snp*cse+csp*cst*sne)
      tmp(8)=ppo*(csp*cse-snp*cst*sne)
      tmp(9)=ppo*snt*sne

      tmp(10)=0.0d0 
      tmp(11)=0.0d0
      tmp(12) = sqrt(2.d0*rmass*ecol)

! transform Jacobis to x,y,z
! tmp(4-6) and tmp(10-12) correspond to the atom-diatom relative motion
! in the new coordinates we place the center of mass of the diatom
! at the origin, so tmp(4-6) and tmp(10-12) do not need to be changed
      if (arr.eq.1) then
        irel = 3
        ii = 1
        ij = 2
      elseif (arr.eq.2) then
        irel = 1
        ii = 2
        ij = 3
      elseif (arr.eq.3) then
        irel = 2
        ii = 3
        ij = 1
      endif

      xx(1,irel) = tmp(4)
      xx(2,irel) = tmp(5)
      xx(3,irel) = tmp(6)
      pp(1,irel) = tmp(10)
      pp(2,irel) = tmp(11)
      pp(3,irel) = tmp(12)

      mi = mm(ij)/(mm(ii)+mm(ij))
      mj = mm(ii)/(mm(ii)+mm(ij))
      xx(1,ii) = -tmp(1)*mi
      xx(2,ii) = -tmp(2)*mi
      xx(3,ii) = -tmp(3)*mi
      xx(1,ij) = tmp(1)*mj
      xx(2,ij) = tmp(2)*mj
      xx(3,ij) = tmp(3)*mj

      pp(1,ii) = -tmp(7)-mj*tmp(10)
      pp(2,ii) = -tmp(8)-mj*tmp(11)
      pp(3,ii) = -tmp(9)-mj*tmp(12)
      pp(1,ij) = tmp(7)-mi*tmp(10)
      pp(2,ij) = tmp(8)-mi*tmp(11)
      pp(3,ij) = tmp(9)-mi*tmp(12)

      call rtox(xx,r,1) ! transform cartesians to internals

      end subroutine atomdiatom
