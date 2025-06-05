      subroutine carttojac_dd(xx,pp,mm,jq,jp,jm,ido,arr)

! if IDO = 0, transform Cartesian XX and PP to Jacobi coordinates JQ and JP
! if IDO = 1, transform Jacobi JQ and JP to Cartesian coordinates XX and PP

      use param, only: mnat

      implicit none
! input
      integer :: ido
      double precision :: xx(3,mnat),pp(3,mnat),mm(mnat)

! output
      double precision :: jq(12),jp(12),jm(12)

! local
      integer :: i1, i2, i3, i4
      integer :: arr,i,j,irel,ii,ij
      double precision :: m12,m34,m_all

! jq(1-3) are xyz for diatom
! jq(4-6) are xyz for relative translation
! jq(7-9) are xyz for overall translation
! jp are conjugate momenta

      if (arr.eq.1 .or. arr.eq.8 .or. arr.eq.13) then
!       AB + CD
        i1 = 1
        i2 = 2
        i3 = 3
        i4 = 4
      endif
      if (arr.eq.2 .or. arr.eq.9 .or. arr.eq.12) then
!       AC + BD
        i1 = 1
        i2 = 3
        i3 = 2
        i4 = 4
      endif
      if (arr.eq.3 .or. arr.eq.10 .or. arr.eq.11) then
!       AD + BC
        i1 = 1
        i2 = 4
        i3 = 2
        i4 = 3
      endif


      m12 = mm(i1) + mm(i2)
      m34 = mm(i3) + mm(i4)
      m_all = m12 + m34
 

      !if (ido.eq.0) then
!     get Jac from XX and PP
      do i=1,3

       ! relative coordinates of AB
       jq(i) = xx(i,i1) - xx(i,i2)
       ! relative coordinates of CD
       jq(i+3) = xx(i,i3) - xx(i,i4)
       ! relative coordinates between AB and CD
       jq(i+6) = (mm(i1)*xx(i,i1)+mm(i2)*xx(i,i2))/m12 - &
         &(mm(i3)*xx(i,i3)+mm(i4)*xx(i,i4))/m34
       ! center of mass motion
       jq(i+9) = (mm(i1)*xx(i,i1)+mm(i2)*xx(i,i2)+mm(i3)*xx(i,i3)+&
         &mm(i4)*xx(i,i4))/m_all

     
       ! relative momentum of AB
       jp(i) = -mm(i2)/m12*pp(i,i1) + mm(i1)/m12*pp(i,i2)
       ! relative momentum of CD
       jp(i+3) = -mm(i4)/m34*pp(i,i3) + mm(i3)/m34*pp(i,i4)
       ! relative momentum of AB and CD
       jp(i+6) = m12/m_all*(pp(i,i1)+pp(i,i2)) - &
         &m34/m_all*(pp(i,i3)+pp(i,i4)) 
       ! center of mass motion
       jp(i+9) = pp(i,i1) + pp(i,i2) + pp(i,i3) + pp(i,i4)


       ! reduced mass of AB
       jm(i) = mm(i1)*mm(i2)/m12
       ! reduced mass of CD
       jm(i+3) = mm(i3)*mm(i4)/m34
       ! reduced mass of AB and CD
       jm(i+6) = m12*m34/m_all
       ! mass of center
       jm(i+9) = m_all

      enddo
      !endif

      end subroutine carttojac_dd
