      subroutine rtox_dd(xx,r,ido)

! Compute six atom-atom distances from Cartesian coordinates and
! vice-versa.  For four atom systems only.

      use param, only: mnat
      implicit none

      integer :: i,j,ido
      double precision :: r(6),xx(3,mnat),costh,sinth

      if (ido.eq.1) then  !  transform xx to internals
        r(:)=0.d0
        do i=1,3
          r(1)=r(1)+(xx(i,1)-xx(i,2))**2
          r(2)=r(2)+(xx(i,1)-xx(i,3))**2
          r(3)=r(3)+(xx(i,1)-xx(i,4))**2
          r(4)=r(4)+(xx(i,2)-xx(i,3))**2
          r(5)=r(5)+(xx(i,2)-xx(i,4))**2
          r(6)=r(6)+(xx(i,3)-xx(i,4))**2
        enddo
        do i=1,6
          r(i)=sqrt(r(i))
        enddo

      else !     transform r to xx 

        costh = ( -r(3)**2+r(1)**2+r(2)**2 )/(2.d0*r(1)*r(2))
        costh = max(-1.d0,costh)
        costh = min(1.d0,costh)
        sinth = sqrt(1.d0-costh**2)
! coordinate system:  B at origin, A on x-axis x > 0, C in xy plane y > 0
! r(1) = rAB
! r(2) = rAC
! r(3) = rAD
! r(4) = rBC
! r(5) = rBD
! r(6) = rCD
! A at origin, B on x-axis x > 0, C in xy plane y > 0
        costh = ( -r(4)**2+r(1)**2+r(2)**2 )/(2.d0*r(1)*r(2))
        costh = max(-1.d0,costh)
        costh = min(1.d0,costh)
        sinth = sqrt(1.d0-costh**2)

        xx(1,1) = 0.d0
        xx(2,1) = 0.d0
        xx(3,1) = 0.d0
        xx(1,2) = r(1)
        xx(2,2) = 0.d0
        xx(3,2) = 0.d0
        xx(1,3) = r(4)*costh
        xx(2,3) = r(2)*sinth
        xx(3,3) = 0.d0
        xx(1,4) = -(r(5)**2-r(3)**2-r(1)**2)/2/r(1)
        xx(2,4) = -(r(6)**2-r(3)**2-(r(4)*costh)**2-(r(2)*sinth)**2+&
         &2*xx(1,4)*r(4)*costh)/(2*r(2)*sinth)
        xx(3,4) = sqrt(r(3)**2-xx(1,4)**2-xx(2,4)**2)

      endif

      end subroutine rtox_dd
