module diatom_param
    use param, only: mnsurf
    implicit none
    double precision, parameter :: kb=3.1668114d-6
    double precision, parameter :: autoev=27.2113845d0
    double precision, parameter :: autoang=0.529177100d0
    double precision, parameter :: pi=3.1415926536d0
    integer, parameter :: maxstates=15000
    integer, parameter :: maxjstate=2000
    integer, parameter :: ncheb=20
    ! Method to define a random unit vector in three-dimensional space.
    ! To align the diatom along it. See diatom_init.f90
    integer, parameter :: evecxflag=1
    integer :: totstates
    double precision :: xjarray(maxstates), xvarray(maxstates), &
                        ediaarray(maxstates), rinarray(maxstates), &
                        routarray(maxstates), tauarray(maxstates), &
                        stateprob(maxstates), cumprob(maxstates)

    ! for trajectory
    integer :: vdia(2),jdia(2),arrdd(2)
    logical :: diatomdiatom,isetotdd,isecoldd,isbfix,israndomjv
    double precision :: etotdd,ecoldd,bfix,bmin,bmax,r0dd,jvtemp
    ! for output
    double precision :: diatom_cutoff
    ! minimum, e_min for all possible diatomics
      double precision :: diatomics_rmin(6,mnsurf)
      double precision :: diatomics_emin(6,mnsurf)
      double precision :: diatomics_de(6,mnsurf)

end module diatom_param
