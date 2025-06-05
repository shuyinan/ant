!**********************************************************************
! Get mass of a diatom pair
! diatom_flag for 3 atoms
! -1- A-B, 1-2
! -2- A-C, 1-3
! -3- B-C, 2-3
! diatom_flag for 4 atoms
! -1- A-B, 1-2
! -2- A-C, 1-3
! -3- A-D, 1-4
! -4- B-C, 2-3
! -5- B-D, 2-4
! -6- C-D, 3-4
!
!                     By Linyao Zhang 2019-01-07
!**********************************************************************
subroutine diatom_getm(nat,mm0,diatom_flag,mdia)
    implicit none
    integer, intent(in) :: diatom_flag, nat
    double precision, intent(in) :: mm0(1:4)
    double precision, intent(out) :: mdia(2)

    if (nat.eq.3) then
      if (diatom_flag.eq.1) then
        mdia(1)=mm0(1); mdia(2)=mm0(2)
      elseif (diatom_flag.eq.2) then
        mdia(1)=mm0(1); mdia(2)=mm0(3)
      elseif (diatom_flag.eq.3) then
        mdia(1)=mm0(2); mdia(2)=mm0(3)
      endif
    elseif (nat.eq.4) then
      if (diatom_flag.eq.1) then
        mdia(1)=mm0(1); mdia(2)=mm0(2)
      elseif (diatom_flag.eq.2) then
        mdia(1)=mm0(1); mdia(2)=mm0(3)
      elseif (diatom_flag.eq.3) then
        mdia(1)=mm0(1); mdia(2)=mm0(4)
      elseif (diatom_flag.eq.4) then
        mdia(1)=mm0(2); mdia(2)=mm0(3)
      elseif (diatom_flag.eq.5) then
        mdia(1)=mm0(2); mdia(2)=mm0(4)
      elseif (diatom_flag.eq.6) then
        mdia(1)=mm0(3); mdia(2)=mm0(4)
      endif
    else
      write(6,*) 'ERROR: Total number of atoms can only be 3 or 4!'
      stop
    endif
end subroutine diatom_getm
