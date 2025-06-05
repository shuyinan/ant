!**********************************************************************
! Brent's method root finding method.
! Finding the root of a function func known to lie between x1 and x2.
! The root, returned as brent, will be refined until its accuracy is tol.
! (Adapted from f90 version of numerical recipes, without using goto)
! Using a fortran 90 intrinsic to determine the machine precision.
!
! Modified by Linyao Zhang 2018-11-04
!
! We have added two arguments so that if the function values at the end
! points are already known they won't be recalculated. If these are set
! to 0d0 initially they will be calculated within the routine.
!**********************************************************************
double precision function brent(x1,x2,func,tol,fa0,fb0)
    integer :: iter
    integer, parameter :: itmax=100
    double precision :: a,b,c,d,e,fa,fb,fc,p,q,r,s,tol1,xm
    double precision, intent(in) :: x1,x2,tol,fa0,fb0
    double precision, external :: func
    double precision, parameter :: eps=epsilon(x1)

    a=x1
    b=x2

    if(fa0.ne.0d0)then
        fa=fa0
    else
        fa=func(a)
    endif
    if(fb0.ne.0d0)then
        fb=fb0
    else
        fb=func(b)
    endif

    if ((fa > 0.0 .and. fb > 0.0) .or. (fa < 0.0 .and. fb < 0.0)) &
        write(6,*) 'root must be bracketed for brent'
    c=b
    fc=fb
    do iter=1,itmax
        if ((fb > 0.0 .and. fc > 0.0) .or. (fb < 0.0 .and. fc < 0.0)) then
            c=a
            fc=fa
            d=b-a
            e=d
        end if
        if (abs(fc) < abs(fb)) then
            a=b
            b=c
            c=a
            fa=fb
            fb=fc
            fc=fa
        end if
        tol1=2.0d0*eps*abs(b)+0.5d0*tol
        xm=0.5d0*(c-b)
        if (abs(xm) <= tol1 .or. fb == 0.0) then
            brent=b
            return
        end if
        if (abs(e) >= tol1 .and. abs(fa) > abs(fb)) then
            s=fb/fa
            if (a == c) then
                p=2.0d0*xm*s
                q=1.0d0-s
            else
                q=fa/fc
                r=fb/fc
                p=s*(2.0d0*xm*q*(q-r)-(b-a)*(r-1.0d0))
                q=(q-1.0d0)*(r-1.0d0)*(s-1.0d0)
            end if
            if (p > 0.0) q=-q
            p=abs(p)
            if (2.0d0*p  <  min(3.0d0*xm*q-abs(tol1*q),abs(e*q))) then
                e=d
                d=p/q
            else
                d=xm
                e=d
            end if
        else
            d=xm
            e=d
        end if
        a=b
        fa=fb
        b=b+merge(d,sign(tol1,xm), abs(d) > tol1 )
        fb=func(b)
    end do
    write(6,*) 'brent: exceeded maximum iterations'
    brent=b
end function brent
