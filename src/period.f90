      subroutine period(edia,jj,arr,mm,rin,rout,peri,nsurf)

! used by the atom-diatom initial conditions method
! computes the period in au of the diatomic vibration.

      use param, only: mnat, pi
      implicit none

! input
      integer :: arr,nsurf,jj
      double precision :: rin,rout,mm(mnat),edia,xj

! output
      double precision :: peri

! local
      integer :: ncheb,i
      double precision :: arg,x(12),rmid,rdif,r,term,v,sum,rmass

      xj = dble(jj)

      ncheb = 12
      do i = 1,ncheb
        arg = dble(2*i-1)/dble(2*ncheb)*pi
        x(i) = dcos(arg)
      enddo   

      rdif = (rout-rin)/2.d0
      rmid = (rout+rin)/2.d0
      sum = 0.d0
      do i = 1,ncheb
        r = rmid+rdif*x(i)
        call diapot(r,arr,v,xj,mm,nsurf)
        term = sqrt((r-rin)*(rout-r)/(edia-v))
        sum = sum+term
      enddo     
      if (arr.eq.1) rmass = mm(1)*mm(2)/(mm(1)+mm(2))
      if (arr.eq.2) rmass = mm(2)*mm(3)/(mm(2)+mm(3))
      if (arr.eq.3) rmass = mm(3)*mm(1)/(mm(3)+mm(1))
      peri = sqrt(2.d0*rmass)*sum*pi/dble(ncheb)

      end subroutine period
