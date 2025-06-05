!**********************************************************************
! Calculates the period of vibration 'tau' for a diatom.
! Inputs:
! - 'edia' is the total diatomic internal energy.
! - 'rin' and 'rout' are the diatomic separation distances at the
!   inner and outer turning points, respectively. These must
!   be computed in advance, using, for example, the subroutine
!   'turn'.
! - 'xj', 'arr', 'mm', and 'nsurf' specify the effective diatomic
!   potential energy curve.  See the subroutine 'diapoteff' for
!   further details.
! Output:
! - 'tau' is the period of vibration for the diatom.
! See Eq. (13) in D. G Truhlar and J. T. Muckerman, in
! Atom-Molecule Collision Theory: A Guide for the
! Experimentalist, edited by R. B. Bernstein (Plenum
! Press, New York, 1979).
!
! The subroutine requires numerical evaluation of an integral
! involving the effective diatomic potential energy. To do
! this, we use a Gauss-Chebyshev quadrature method, which
! is a standard approach for evaluating integrals of this type,
! (with a square root of the entire integrand).  See pp.
! 514-515 of the reference cited above.  Also see pp. 1007-1009
! in K. F. Riley, M. P. Hobson, and S. J. Bence, Mathematical
! Methods for Physics and Engineering, 3rd. ed. (Cambridge
! University Press, Cambridge, 2006).
! Also compare the calculation in 'calcxv'.  Both use Guass-
! Chebyshev quadrature methods, though the details are slightly
! different.

! The integral we need to evaluate, transformed to atomic units,
! is, (with a= rin and b= rout, the inner and outer turning
! points, respectively):
!   tau/2= ((m/2)^0.5) *
!            integral_{a}^{b} [edia- V_{D,eff}(r)]^-0.5 dr.
! With the variable transformation,
!   r= r(x)= ((b-a)/2)*x + ((b+a)/2)*x,
! we arrive at the numerical approximation for tau/2,
!   tau/2= ((m/2)^0.5)*(pi/n)*
!            sum_{i=1}^{n} [h(r(x_i))].
! where,
!   h(r)= (((r-a)(b-r))/(edia= V_{D_eff}(r)))^0.5= h(r(x)), and,
!   x_i= cos((2i-1)*pi/(2n)).
! The x_i are called the integration points. n is the number of
! integration points.
!
! Originally called 'period.f'. A related older subroutine
! by Sriram Doraiswamy, 2013 was named 'bimolperiod'.
!
!                     By Jason D. Bender 2014-08-20.
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_tau(tau,edia,rin,rout,xj,mdia,diatom_flag,nsurf)
    use diatom_param, only: pi, ncheb
    implicit none
    ! inputs and outputs
    integer :: arr,nsurf,diatom_flag
    double precision :: edia,rin,rout,tau,mdia(2),xj
    ! internal variables
    integer :: i,da1,da2
    ! Set the number of integration points 'ncheb'.
    ! Note: Convergance is very fast with this numerical integration
    ! method. See the brief discussion in the comments of 'calcxv'.
    double precision :: sum0,arg,x(ncheb),v,dvdr,rmass,rxi, &
                        hrxi2,rmid,rdif,tauhalf

    ! Evaluate the integration points x(i).
    do i= 1,ncheb
      arg= dble(2*i-1)*pi/dble(2*ncheb)
      x(i)= dcos(arg)
    enddo
    rdif= 0.5d0*(rout-rin)
    rmid= 0.5d0*(rout+rin)
    sum0= 0d0
    ! Get the reduced mass.
    rmass=mdia(1)*mdia(2)/(mdia(1)+mdia(2))
    do i= 1,ncheb
      ! Sum over the integration points.
      rxi= rmid+rdif*x(i)
      call diatom_pot(rxi,xj,v,mdia,diatom_flag,nsurf,dvdr,0)
      hrxi2= ((rxi-rin)*(rout-rxi))/(edia-v)
      if (hrxi2.lt.0d0)then
        write(6,*) 'ERROR (diatom_tau): Attempting'// &
        ' to take a sqrt of a negative number, ',hrxi2
        write(6,*) ' The value of edia'// &
        ' may not be physical.'
        stop
      else
        sum0= sum0+ sqrt(hrxi2)
      endif
    enddo
    ! Compute the final value for the half-period tauhalf.
    tauhalf= sqrt(rmass/2d0)*(pi/dble(ncheb))*sum0
    ! Compute the period tau.
    tau= 2d0* tauhalf

end subroutine
