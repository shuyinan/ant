module c_initial
  use param, only: mnat, mnmol, mnsurf 
! **********************************************************************
! INITIAL CONDITIONS
! **********************************************************************
! nsurf0     Initial electronic surf for all trajectories
! nsurfi     Initial electronic surf, which may not be the same as
!            nsurf0, so that it is possible to prepare an initial 
!            state coming from the distribution of nsurfi state
! repflgi    Initial representation, used in combination with nsurfi
! initx(i)   Initial conditions flag for AG i
! initp(i)   Initial conditions flag for AG i
! vibsel(i)  Normal mode analysis flag for AG i
! rotsel(i)  Rotational state flag for AG i
! rran(3,mnmol) INITx=1: Cluster radius used to generate randum clusters
!               INITx=3: a,b,c of a cuboid
!               (input in angstroms, converted immediately to bohr)
! temp0im(i)    Target temperature of AG i when INITp = 0 (Kelvin)
!
! The following are used for atom-diatom scattering conditions (INITx = 4)
! vvad        Initial vibrational quantum number of the diatom
! jjad        Initial rotational quantum number of the diatom
! arrad      Initial molecular arrangement
! escatad    Fixed total energy (input in eV, converted immediately to au)
! rrad0        Initial atom-diatom distance (input in A, converted 
!            immediately to bohr)
! rinad      Inner turning point of initial diatom
! routad     Outer turning point of initial diatom
! tauad      Period in au of initial diatom
! bparam     Impact parameter in au; this parameter is no longer valid
! bmin0      the minimum impact parameter consistent with J = 0
! bmax0      the maximum impact parameter consistent with J = 0
! b_min      the maximum impact parameter as specified in input, in angstroms
! b_max      the maximum impact parameter as specified in input, in angstroms
!
! pprelad    Initial relative momenta in au
! ecolad     Initial energy in au
! easym(k,m) Minimum energy for the diatom in arragement m
! rasym(k,m) Minimum energy distance for the diatom in arragement m
! 
! --------- Normal Mode Analysis Related -----
! nmvec(3,j,m,mnmol) Normal mode vectors for the m^th normal mode
! freq(m,mnmol)    Normal mode frequencies for the m^th normal mode
! qnmrot0(j,im) initial rotational quantum number for AG im, j=1,3
! qnmvib0(n,im) initial vibrational quantum number for AG im,
!               n=1,3*natom(im)-5 (or 6)
! ivibtype(im)    Initial geometry is a well (0) or a saddle point (1).
! ewell(mnmol)     Energy of the initial structure when using normal 
!                  mode method for initial conditions.  Should 
!                  correspond to the energy of the bottom of some well.
! e0(mnmol)        Ee (ewell) + ZPE
! etrans(mnmol)    Translational energy of an AG
! eroti(mnmol)     Three components of rotational energies of an AG
! The following pertain to orienting the AGs with respect to each other
! icompp           Provide initial compp or not
! icomxx           Provide initial comxx or not
! comxx(j,mnmol)   Initial CoM coords for AG im (input in A, converted
!                  immediately to bohr)
! compp(j,mnmol)   Initial CoM velocity for AG im (input in au)
! ifnoang        .T. remove CoM angular momentum before entering DRIVE
! ifeqwithrot    If equilibrated with angularmomentum on. Default: .F.
! ifreinitrot    If reset Ang. Mom. after equilibrium on. Default: .T.
! lfixte         Every trajectory begin with same initial total energy
! te0fixed       Total energy to be fixed at the beginning of traj.
! vibene(3*mnat,im)     Energy for each vibrational mode

      integer :: nsurf0,nsurfi,initx(mnmol),initp(mnmol),vibsel(mnmol), &
                 repflgi,ivibdist(mnmol),vibdistn(3*mnat,mnmol), &
                 ivibtype(mnmol)
      logical :: rotsel(mnmol),icompp,icomxx,ifnoang,ifeqwithrot,ifreinitrot,lfixte
      double precision :: rran(3,mnmol),temp0im(mnmol),eroti(3,mnmol), &
                          etrans(mnmol),te0fixed,deltate,vibene(3*mnat,mnmol),verte(mnmol), &
                          bandwd(mnmol)
! Atom-diatom related
      integer :: vvad, jjad, arrad
      integer :: admode, ademod
      integer :: qnmrot0(3,mnmol)
      double precision :: escatad,rrad0,rinad,routad,  &
                          tauad,bparam,pprelad,ecolad, &
                          easym(mnsurf,3),rasym(mnsurf,3), bmin0, bmax0, b_min, b_max
      double precision :: qnmvib0(3*mnat,mnmol)
      double precision :: nmvec(3,mnat,3*mnat,mnmol),freq(3*mnat,mnmol), &
                          ewell(mnmol+1),e0(mnmol+1),nvinit(3*mnat,mnmol), &
                          comxx(3,mnmol),compp(3,mnmol), xnmref(3,mnat)
!
! **********************************************************************
! Reaction collision
! **********************************************************************
! stateselect if reactcol, select if to do state select collision 
!             or (default): run a MD to equilibrium each AG before 
!             collision with time "teqcol0" 
! r0collision   Initial distance between AGs
! transelect    1: Initial translation energy provided by the user
! b_fix         Fix initial impact parameter b
! itosave       Save initial conditions from this step
! nsave         Save initial conditions every nsave steps
! b0impact      Impact parameter
! equilibrium   Impact parameter
! ipicktrj      0: Descard saved points if equilibrium run failed
!               1: Keep saved points if equilibrium run failed
! pickthr       Probability of picking trajectories
! demin         energy >= demin will be picked. Default: e0(ewell+zpe)
! demax         energy < demax will be picked. Default: e0(ewell+zpe)
! r0effect      Collion cross-section between two reactants
! ifr0eff       .T. Provide r0effect

      integer :: itosave,nsave,ipicktrj
      logical :: b_fix,stateselect,transelect,equilibrium,ifr0eff
      real :: pickthr
      double precision :: r0collision,b0impact,demin,demax,r0effect
! **********************************************************************
! internal coordinates
!**********************************************************************
      integer :: nstr,nbend,ntor,nimptor,ntunn,istr(2,3*mnat),  &
                 ibend(3,3*mnat),itor(4,3*mnat),imptor(4,3*mnat), &
                 itunn(3*mnat),nlinben,ilinben(3,3*mnat)
      double precision :: drr(3*mnat)

end module c_initial
