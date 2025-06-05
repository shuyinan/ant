! used to compute projection operator 
  subroutine projection(geomin, n, P)
  use c_output, only: nprint
  implicit none
  integer, intent(in) :: n
  real*8, intent(in) :: geomin(3,n)
  real*8, intent(out) :: P(3*n,3*n)

  integer :: iatom, jatom, idir, jdir
  integer :: ia, ib, ic, ja, jb, jc, jend
  integer :: i, j, ii, jj
  real*8 :: geom(n,3)
  real*8 :: sym(3,3,3)
  real*8 :: mgeom(n,3),x,y,z
  real*8 :: centroid(3), momi(3,3), invmomi(3,3), detinv
  real*8 :: prodmomi,det,tmp
  real*8 :: sumall

! change geom 
  do iatom=1,n
    do idir=1,3
      geom(iatom,idir)=geomin(idir,iatom)
    enddo
  enddo

! initialize Levi-Civita 3X3X3 pseudo tensor
  sym=0.d0
  sym(1,2,3)=1.0d0
  sym(1,3,2)=-1.0d0
  sym(2,1,3)=-1.0d0
  sym(2,3,1)=1.0d0
  sym(3,1,2)=1.0d0
  sym(3,2,1)=-1.0d0

! compute the centroid
  centroid=0.d0
  do iatom=1,n
    do idir=1,3
      centroid(idir)=centroid(idir)+geom(iatom,idir)
    enddo
  enddo
  centroid=centroid/n

! compute deltaR
  do iatom=1,n
    do idir=1,3
      mgeom(iatom,idir)=geom(iatom,idir)-centroid(idir)
    enddo
  enddo

! compute moment of inertia
  momi=0.d0
  do iatom=1,n
    x=mgeom(iatom,1)
    y=mgeom(iatom,2)
    z=mgeom(iatom,3)
    momi(1,1)=momi(1,1)+y*y+z*z
    momi(2,2)=momi(2,2)+x*x+z*z
    momi(3,3)=momi(3,3)+x*x+y*y
    momi(1,2)=momi(1,2)-x*y
    momi(1,3)=momi(1,3)-x*z
    momi(2,3)=momi(2,3)-y*z
  enddo
  momi(2,1)=momi(1,2)
  momi(3,1)=momi(1,3)
  momi(3,2)=momi(2,3)


! Invert the moment of inertia matrix
! check moment of inertia with zeros
  prodmomi=abs(momi(1,1)*momi(2,2)*momi(3,3))
  if (prodmomi .gt. 1.d-8) goto 10
  if(abs(momi(1,1)) .gt. 1.d-8) goto 1
! else, X=0
  if(abs(momi(2,2)) .gt. 1.d-8) goto 2
! else, X,Y=0
  if(abs(momi(3,3)) .gt. 1.d-8) goto 3
    if (nprint==1) then
      write(6, *) ' Warning: all digaonal elements of moment of inertia equals zero!'
      write(6, '(3(F20.10))')  momi(1,1), momi(2,2), momi(3,3)
    endif
  return
!* 1. X,Y=0 BUT Z.NE.0                                                  
   3 momi(3,3)=1.d0/momi(3,3)
     goto 11
! Y.NE.0                                                                
   2 if(abs(momi(3,3)) .gt. 1.d-8) goto 5
!* 2. X,Z=0 BUT Y.NE.0                                                  
     momi(2,2)=1.d0/momi(2,2)
     goto 11
! X.NE.0                                                                
   1 if(abs(momi(2,2)) .gt. 1.d-8) goto 6
      if(abs(momi(3,3)) .gt. 1.d-8) goto 7
!* 3. Y,Z=0 BUT X.NE.0                                                  
      momi(1,1)=1.d0/momi(1,1)
      goto 11
!* 4. X,Y.NE.0 BUT Z=0                                                  
   6 det=momi(1,1)*momi(2,2)-momi(1,2)*momi(2,1)
     tmp=momi(1,1)
     momi(1,1)=momi(2,2)/det
     momi(2,2)=tmp/det
     momi(1,2)=-momi(1,2)/det
     momi(2,1)=-momi(2,1)/det
     goto 11
!* 5. X,Z.NE.0 BUT Y=0                                                  
   7 det=momi(1,1)*momi(3,3)-momi(1,3)*momi(3,1)
     tmp=momi(1,1)
     momi(1,1)=momi(3,3)/det
     momi(3,3)=tmp/det
     momi(1,3)=-momi(1,3)/det
     momi(3,1)=-momi(3,1)/det
     goto 11
!* 6. Y,Z.NE.0 BUT X=0                                                  
   5 det=momi(3,3)*momi(2,2)-momi(3,2)*momi(2,3)
     tmp=momi(3,3)
     momi(3,3)=momi(2,2)/det
     momi(2,2)=tmp/det
     momi(3,2)=-momi(3,2)/det
     momi(2,3)=-momi(2,3)/det
     goto 11
10 continue

 invmomi=0.d0
 call mat3invert(momi, invmomi)
11 continue
! Done with inverting of moment of inertia

! now compute P matrix
!    ----------------                                                   
      do 100 iatom=1,n
       i=3*(iatom-1)
       do 100 jatom=1,iatom
         j=3*(jatom-1)
         do 70 ic=1,3
           jend=3
           if(jatom.eq.iatom) jend=ic
           do 70 jc=1,jend
             sumall=0.d0
             do 50 ia=1,3
               do 50 ib=1,3
                 if(sym(ia,ib,ic).eq.0) goto 50
                 do 30 ja=1,3
                   do 30 jb=1,3
                     if(sym(ja,jb,jc).eq.0) goto 30
                     sumall=sumall+sym(ia,ib,ic)*sym(ja,jb,jc)*invmomi(ia,ja)* &
                     mgeom(iatom,ib)*mgeom(jatom,jb)
   30            continue
   50       continue
          ii=i+ic
          jj=j+jc
          P(ii,jj)=sumall
          if(ic.eq.jc) P(ii,jj)=P(ii,jj)+1.d0/n
   70     continue
  100   continue

! compute I-P
  do i=1,3*n
    do j=1,i
      P(i,j)=-P(i,j)
      if (i.eq.j) P(i,j)=1+P(i,j)
    enddo
  enddo

! remove small values less than 1.0d-08 and assign the lower triangle of
! P
  do i=1,3*n
    do j=1,i
      if (abs(P(i,j)) .lt. 1.d-8) P(i,j)=0.d0
      P(j,i)=P(i,j)
    enddo
  enddo

  endsubroutine

subroutine mat3invert(a,b)
 ! Performs a direct calculation of the inverse of a 3×3 matrix.
 real*8, intent(in) :: a(3,3) !! Matrix
 real*8, intent(out) :: b(3,3) !! Inverse matrix
 real*8 :: detinv

 ! Calculate the inverse determinant of the matrix
 detinv = 1/(a(1,1)*a(2,2)*a(3,3) - a(1,1)*a(2,3)*a(3,2)&
          - a(1,2)*a(2,1)*a(3,3) + a(1,2)*a(2,3)*a(3,1)&
          + a(1,3)*a(2,1)*a(3,2) - a(1,3)*a(2,2)*a(3,1))

 ! Calculate the inverse of the matrix
 b(1,1) = +detinv * (a(2,2)*a(3,3) - a(2,3)*a(3,2))
 b(2,1) = -detinv * (a(2,1)*a(3,3) - a(2,3)*a(3,1))
 b(3,1) = +detinv * (a(2,1)*a(3,2) - a(2,2)*a(3,1))
 b(1,2) = -detinv * (a(1,2)*a(3,3) - a(1,3)*a(3,2))
 b(2,2) = +detinv * (a(1,1)*a(3,3) - a(1,3)*a(3,1))
 b(3,2) = -detinv * (a(1,1)*a(3,2) - a(1,2)*a(3,1))
 b(1,3) = +detinv * (a(1,2)*a(2,3) - a(1,3)*a(2,2))
 b(2,3) = -detinv * (a(1,1)*a(2,3) - a(1,3)*a(2,1))
 b(3,3) = +detinv * (a(1,1)*a(2,2) - a(1,2)*a(2,1))

endsubroutine
