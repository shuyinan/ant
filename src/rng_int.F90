! Random number generator SPRNG interface: These routines 
! handles all the calls to the SPRNG random number library.
! RMP14
!
! randseedi  Input random number seed
!     Module for common variables
      module rngvars
      implicit none
#include "sprng_f.h"
      SPRNG_POINTER :: rng_stream
      integer :: ranseed
      end module rngvars
!
! Gets a random number by using the SPRNG library.
      subroutine get_rng(rand)
      use rngvars
      implicit none
      real*8, intent(out) :: rand
      rand= sprng(rng_stream)
      return
      end subroutine get_rng

! Generates the random number seed
      subroutine seed(ranseedi)
      use rngvars
      implicit none
      integer, intent(in) :: ranseedi 
      if (ranseedi.eq.0) then
       ranseed= make_sprng_seed()
      else if (ranseedi.gt.0) then
       ranseed= ranseedi
      elseif (ranseedi.lt.0) then
       write(6,'(a)') 'ERROR (rng_initrandom):', &
       'The random number seed must be non-negative.'
       stop
      endif
      write(6,*) 'Random number seed is ',ranseed
      write(6,*)
      return
      end subroutine seed


! Initializes a stream by the SPRNG library.
!     Inputs:
!     - 'id' is the random stream number. 
!     - 'nmax' is the total number of random streams to initialize,
      subroutine rng_initrandom(id,nmax)
      use rngvars
      implicit none
      integer, intent(in) :: id,nmax
      integer :: gentype
! SPRNG2.0 (only)
!     Available options are:
!       SPRNG_LFG   !(modified) lagged fibonacci generator
!       SPRNG_LCG   !(48 bit) linear congruential generator (with prime addend)
!       SPRNG_LCG64 !64 bit linear congruential generator (with prime addend)
!       SPRNG_CMRG  !combined multiple recursive generator
!       SPRNG_MLFG  !multiplicative lagged fibonnaci generator
!      gentype= SPRNG_MLFG
! SPRNG1.0
        rng_stream= init_sprng(id,nmax,ranseed,SPRNG_DEFAULT)
! SPRNG2.0
!       rng_stream= init_sprng(gentype,id,nmax,ranseed,SPRNG_DEFAULT)
      end subroutine rng_initrandom

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!     Report properties of an (already-initialized) random
!     number stream created by the SPRNG2.0 library.
      subroutine rng_getsprngprops(ranseedval,rng_streamval)
      use rngvars
      implicit none
      integer, intent(out) :: ranseedval,rng_streamval
      ranseedval= ranseed
      rng_streamval= int(rng_stream)
      end subroutine rng_getsprngprops

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!     Clears resources for a random number stream created by the SPRNG library.
      subroutine rng_clearrandom
      use rngvars
      implicit none
      integer :: dummy
      dummy= free_sprng(rng_stream)
      end subroutine rng_clearrandom
