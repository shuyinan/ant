#Makefile for ANT

#set POT here
 POT=oh3_pes

HOSTTYPE := $(shell arch)
EXEDIR = ../exe
TARG = $(EXEDIR)/ANT-$(POT).x$(EXESUFFIX)
OBJDIR = obj
OBJDIR_OPT = obj_opt

# Default seting for compilers etc.
  #FC = gfortran  -fbacktrace -fbounds-check -fno-sign-zero -Waliasing -Wampersand -Wconversion -Wsurprising -Wintrinsics-std  -Wintrinsic-shadow -g
  #FC = gfortran
  FC = ifort #-gen-interfaces -warn interfaces -check -traceback
  LD = $(FC)
  OMP = -fopenmp # -fautomatic
  AR = ar

  INCLUDEPATH = -I../../src/ -I.. -I../diatom

# Preprocessing
  OPT_FFLAGS = -O3
  FFLAGS = -c
# Link option
#  LDFLAGS =  -mkl $(OMP)
  LDFLAGS =  $(OMP)

# LIBS
  LIBS = $(SURFLIB) $(COMPLIB)

# Directories source code
VPATH = ..:../../pot:../../mopac_src:../diatom

SRC = 	atomdata.f90 \
        param.f90 \
        diatom_param.f90 \
        c_traj.f90 \
        c_struct.f90 \
        c_term.f90 \
        c_initial.f90 \
        c_sys.f90  \
        c_output.f90 \
        c_dd.f90 \
        c_diatom.f90 \
        angmom.f90 \
	ant.f90 \
        actionint.f90 \
        actionint_nt.f90 \
	adjtemp.f90 \
	adjpress.f90 \
        adtod.f90 \
	arcom.f90 \
	atomdiatom.f90 \
        bmat.f90 \
        brent.f90 \
	bsstep.f90 \
	carttojac.f90 \
        carttojac_dd.f90 \
	checkfrus.f90 \
	checkhop.f90 \
        cnsvangmom.f90 \
	comgen.f90 \
	decocheck.f90 \
	derivs.f90 \
	diamin_max.f90 \
	diapot.f90 \
	driver.f90 \
	driverim.f90 \
	detmtbt.f90 \
        elecdeco.f90 \
	erotc.f90 \
	ewkb.f90 \
        ewkb2.f90 \
	fileopen.f90 \
	finalstate.f90 \
	frag.f90 \
	fragcom.f90 \
	func.f90 \
        gaussq.f \
	geom_opt.f90 \
	getdvec2.f90 \
	getdvec.f90 \
	getgrad.f90 \
	getgrad2.f90 \
	getpem.f90 \
	getrho.f90 \
        getrhocsdm.f90 \
	gettemp.f90 \
	getpress.f90 \
	gepol_mod.f\
	gepol_unmod.f90\
	setupvolume.f90\
	volume_interface.f90\
	hardwall.f90 \
	header.f90 \
	hop.f90 \
	honey.f90 \
	ifsame.f90 \
	ifsame2.f90 \
	initelec.f90 \
	initmol.f90 \
	initrot.f90 \
	inittrans.f90 \
        intcart.f90 \
        intcoord.f90 \
        integhop.f90 \
	invmtbt.f90 \
	lindemann.f90 \
	liouville.f90 \
        matprint.f90 \
	matrix.f \
	mmid.f90 \
	momigen.f90 \
	noang.f90 \
	nocompp.f90 \
	normod.f90 \
        normod-trapz.f90 \
	period.f90 \
	periodimage.f90 \
        pjctmomen.f90 \
	pjsplit.f90 \
        popmod.f90 \
	popnorm.f90 \
	preatomdiatom.f90 \
	premol.f90 \
	pzextr.f90 \
	radialdist.f90 \
	ranclucub.f90 \
	ranclusp.f90 \
	rancluns.f90 \
	ranmolcub.f90 \
	ranrot.f90 \
	rantherm.f90 \
	readin.f90 \
        relenerg.f90 \
	rijmatr.f90 \
	rminfrag.f90 \
	rk4.f90 \
	rotprin.f90 \
	rottran.f90 \
	rtox.f90 \
        rtox_dd.f90 \
        stodeco.f90 \
	takestep.f90 \
        takestep2.f90 \
        trapz.f90 \
	turn.f90 \
        turnpt.f90 \
	utility.f \
	verlet.f90 \
	vwkb.f90 \
	xptoy.f90 \
        gen_prt.f90 \
        projection.f90 \
    diatom_brent.f90 \
    diatom_ewkb.f90 \
    diatom_genjvstate.f90 \
    diatom_getjvstate.f90 \
    diatom_getm.f90 \
    diatom_init.f90 \
    diatom_jvprobs.f90 \
    diatom_minmax.f90 \
    diatom_place.f90 \
    diatom_pot.f90 \
    diatom_tau.f90 \
    diatom_turn.f90 \
    diatom_vwkb.f90 \
    diatomdiatom.f90 \
	$(POT).for

OBJ = $(patsubst %.f,%.o,$(SRC))
OBJ := $(patsubst %.F,%.o,$(OBJ))
OBJ := $(patsubst %.F90,%.o,$(OBJ))
OBJ := $(patsubst %.for,%.o,$(OBJ))
OBJ := $(patsubst %.f90,%.o,$(OBJ))

EXEDIR:=../$(EXEDIR)
MAKEOPT = -f ../Makefile

all: yes_opt

no_opt:
	$(MAKE) $(MAKEOPT) -C obj targ
yes_opt:
	$(MAKE) $(MAKEOPT) -C obj_opt EXESUFFIX=.opt OPT="$(OPT_FFLAGS)" targ

targ: $(TARG)

# Dependencies
actionint.o:	 param.f90 c_struct.f90  c_traj.f90
actionint_nt.o:	 param.f90 c_struct.f90  c_traj.f90
angmom.o:
ant.o:           param.f90 c_sys.f90 c_traj.f90  c_struct.f90 \
	         c_initial.f90 c_term.f90
atomdiatom.o:    param.f90
adjtemp.o:       c_sys.f90 c_output.f90 c_struct.f90 c_traj.f90
adjpress.o:      param.f90 c_sys.f90 c_traj.f90 c_struct.f90 c_output.f90
arcom.o:         param.f90 c_struct.f90
atomdata.o:
brent.o:
bsstep.o:        param.f90 c_sys.f90
c_dd.o:
c_initial.o:     param.f90
c_output.o:
c_sys.o:         param.f90
c_struct.o:      param.f90
c_term.o:        param.f90
c_traj.o:        param.f90
carttojac.o:     param.f90
carttojac_dd.o:  param.f90
checkfrus.o:     param.f90 c_sys.f90
checkhop.o:      param.f90 c_sys.f90
cnsvangmom.o:    param.f90 matrix.f
comgen.o:        param.f90 c_output.f90
decocheck.o:     param.f90 c_sys.f90
derivs.o:        param.f90
detmtbt.o:
diamin_max.o:        param.f90
diapot.o:        param.f90 c_sys.f90
driver.o:        param.f90 c_sys.f90 c_traj.f90  c_struct.f90 \
                 c_initial.f90 c_term.f90 c_output.f90
driverim.o:      param.f90 c_sys.f90 c_traj.f90  c_struct.f90 \
                 c_initial.f90 c_term.f90 c_output.f90
elecdeco.o:      param.f90 c_sys.f90
erotc.o:         param.f90 c_traj.f90 c_struct.f90 c_output.f90
ewkb.o:          param.f90
ewkb2.o:         param.f90
fileopen.o:      param.f90 c_output.f90
finalstate.o:    param.f90 c_sys.f90 c_traj.f90 c_output.f90 c_struct.f90 \
	         c_term.f90 c_initial.f90 diatom_param.f90
frag.o:          param.f90 c_output.f90
fragcom.o:       param.f90 c_traj.f90 c_struct.f90
func.o:          c_struct.f90 c_sys.f90
geom_opt.o:
getdvec5.o:      param.f90 c_sys.f90
getdvec4.o:      param.f90 c_sys.f90
getdvec3.o:      param.f90 c_sys.f90
getdvec2.o:      param.f90 c_sys.f90
getdvec.o:       param.f90 c_sys.f90
getgrad.o:       param.f90 c_sys.f90 c_traj.f90 c_struct.f90 matrix.f
getpem.o:        param.f90 c_sys.f90
getpress.o:      param.f90 c_traj.f90 c_output.f90 c_struct.f90
getrho.o:        param.f90
getrhocsdm.o:    param.f90
gettemp.o:       param.f90 c_traj.f90 c_struct.f90
gepol_mod.o:     amsol.h
gepol_unmod.o:
setupvolume.o:
volume_interface.o:
hardwall.o:      param.f90 c_sys.f90 c_traj.f90 c_struct.f90 c_output.f90
header.o:
honey.o:         param.f90 c_output.f90
hop.o:           param.f90 c_traj.f90 c_struct.f90
ifsame.o:        c_struct.f90
ifsame2.o:       c_struct.f90
initelec.o:      c_sys.f90 c_traj.f90
initmol.o:       param.f90 c_sys.f90 c_traj.f90  c_struct.f90 \
                 c_initial.f90 c_output.f90 diatom_param.f90
initrot.o:       param.f90 c_traj.f90  c_struct.f90 \
                 c_initial.f90 c_output.f90
inittrans.o:     param.f90 c_struct.f90 c_initial.f90
intcart.o:       param.f90
integhop.o:      param.f90 c_sys.f90 c_traj.f90 c_struct.f90
invmtbt.o:       matrix.f
lindemann.o:     param.f90
liouville.o:     c_sys.f90 c_traj.f90 c_struct.f90
mmid.o:          param.f90
momigen.o:       param.f90
noang.o:         param.f90 c_traj.f90 c_struct.f90 c_output.f90
nocompp.o:       param.f90 c_output.f90
normod.o:        param.f90 c_sys.f90  c_traj.f90 c_initial.f90 c_struct.f90 c_output.f90 matrix.f
normod-trapz.o : param.f90 c_initial.f90 c_struct.f90 c_sys.f90 c_traj.f90 c_output.f90 matrix.f
param.o:
period.o:        param.f90
periodimage.o:
pjctmomen.o:     param.f90 c_initial.f90 matrix.f
pjsplit.o:       param.f90
popmod.o:        param.f90 c_initial.f90
popnorm.o:       param.f90 c_sys.f90 c_traj.f90  c_initial.f90 \
                 c_struct.f90 c_output.f90
preatomdiatom.o: param.f90 c_sys.f90
premol.o:        c_sys.f90 c_initial.f90 c_struct.f90 c_traj.f90
pzextr.o:
radialdist.o:    param.f90
ranclucub.o:     param.f90 c_struct.f90
ranclusp.o:      param.f90 c_struct.f90
rancluns.o:      param.f90 c_struct.f90
ranmolcub.o:     param.f90 c_struct.f90
ranrot.o:        param.f90
rantherm.o:      param.f90
readin.o:        param.f90 c_sys.f90 c_traj.f90 c_struct.f90 \
                 c_initial.f90 c_term.f90 c_output.f90 \
                 atomdata.f90  c_dd.f90
relenerg.o:      param.f90 c_traj.f90 c_struct.f90
rijmatr.o:       c_term.f90 c_struct.f90
rminfrag.o:      param.f90 c_output.f90 c_struct.f90
rotprin.o:       param.f90 c_output.f90 matrix.f
rottran.o:       param.f90 c_output.f90
rk4.o:           param.f90 c_sys.f90
rtox.o:          param.f90
rtox_dd.o:       param.f90
stodeco.o:       param.f90 c_sys.f90
takestep.o:      param.f90 c_sys.f90 c_traj.f90  c_struct.f90
takestep2.o:     param.f90 c_sys.f90 c_traj.f90  c_struct.f90
trapz.o:         param.f90 c_struct.f90 c_traj.f90 c_output.f90
turn.o:          param.f90
utility.o:       param.f90
verlet.o:        param.f90 c_sys.f90 c_traj.f90 c_struct.f90
vwkb.o:          param.f90
xptoy.o:         param.f90
diatom_brent.o:
diatom_ewkb.o:
diatom_genjvstate.o: diatom_param.f90
diatom_getjvstate.o: diatom_param.f90
diatom_getm.o:
diatom_init.o:       diatom_param.f90
diatom_jvprobs.o:    diatom_param.f90
diatom_minmax.o:
diatom_param.o:
diatom_place.o:      diatom_param.f90
diatom_pot.o:
diatom_tau.o:        diatom_param.f90
diatom_turn.o:
diatom_vwkb.o:       diatom_param.f90
diatomdiatom.o:      param.f90 c_struct.f90 diatom_param.f90

#ifeq ($(POT),potmopac)
######################  START MOPAC part ###################################
#	Main MOPAC program files
MOPAC = mopac.o analyt.o bonds.o chrge.o cnvg.o compfg.o dcart.o delri.o depvar.o dfpsav.o dipole.o drcout.o extpar.o fock1.o getgeo.o getsym.o gmetry.o h1elec.o hcore.o interp.o meci.o moldat.o readmo.o solrot.o ss.o wrtkey.o aababc.o aabacd.o aabbcd.o anavib.o axis.o babbbc.o babbcd.o bangle.o bfn.o calpar.o capcor.o coe.o dang.o delmol.o denrot.o densit.o deriv.o ders.o dhc.o diagi.o diat2.o diat.o digit.o dihed.o dipind.o enpart.o ffhpol.o fock2.o fock2d.o forsav.o frame.o freqcy.o geout.o gover.o grid.o haddon.o helect.o hqrii.o ijkl.o iter.o jab.o kab.o linmin.o local.o mamult.o matout.o molval.o nuchar.o osinv.o parsav.o paths.o perm.o polar.o quadr.o reada.o refer.o repp.o rotat.o rotate.o rsp.o schmib.o schmit.o set.o setupg.o spcg.o spline.o swap.o symtry.o thermo.o timout.o update.o vecprt.o word.o xyzgeo.o xyzint.o getbet.o inibet.o setbet.o chgmp2.o pmsix.o pm6pyr.o pm6der.o pm6dpy.o pm6de2.o debug.o setntx.o nextwd.o delml2.o anad3.o setd3.o

#       Interface files between MOPAC and outer program
INTERF = doinit.o resetc.o resetd.o

#	MOPAC machine-dependent routines
MMD = dgedi.o dgefa.o diag.o drc.o flepo.o fmat.o force.o locmin.o mullik.o nllsq.o powsav.o powsq.o prtdrc.o pulay.o react1.o search.o tql2.o tqlrat.o trbak3.o tred3.o writmo.o ef.o efovlp.o efsav.o efstr.o formd.o gethes.o prjfc.o prthes.o updhes.o

#	Testing routines
MTEST =

#	General machine-dependent routines
GMD = date_sgi.o second_sgi.o

#	Routines from BLAS
BLAS = daxpy.o ddot.o dgemm.o dscal.o dswap.o idamax.o lsame.o scopy.o xerbla.o

#	Common block declaration files
CMNBLK = pmodsb.f corgen.f method.f

#	List all dependencies here:
$(MOPAC) $(MOPAC_MAIN) $(MMD) :  SIZES.i
analyt.o compfg.o debug.o delri.o ders.o diat2.o diat.o extpar.o gover.o moldat.o repp.o resetc.o resetd.o rotate.o set.o setupg.o wrtkey.o : pmodsb.f
debug.o extpar.o h1elec.o resetd.o rotate.o : corgen.f
debug.o getgeo.o hcore.o moldat.o pm6der.o pmsix.o refer.o resetd.o rotate.o : method.f
deriv.o ffhpol.o ga170.o getang.o getdist.o mstart.o newpar.o run_molecule.o writmo.o: result.f
#endif
#########  END of MOPAC part ##################

#COMPILE = $(FC) $(FFLAGS) $(OPT)
COMPILE = $(FFLAGS) $(OPT) $(INCLUDEPATH)


ifeq ($(POT),potmopac)
OBJ  := $(OBJ) $(MOPAC) $(INTERF) $(MMD) $(GMD) $(BLAS)
#$(TARG): $(OBJ) $(MOPAC) $(INTERF) $(MMD) $(GMD) $(BLAS)
#	$(LD) $(OBJ) $(MOPAC) $(INTERF) $(MMD) $(GMD) $(BLAS) $(LDFLAGS) $(LIBS) -o $(TARG)
$(TARG): $(OBJ)
	$(LD) $(OBJ) $(LDFLAGS) $(LIBS) -o $(TARG)
else
$(TARG): $(OBJ)
	$(LD) $(OBJ) $(LDFLAGS) $(LIBS) -o $(TARG)
endif

%.o : %.f
	$(FC) $(COMPILE) $< -o $@
%.o : %.f90
	$(FC) $(COMPILE) $< -o $@

%.o : %.F
	$(FC) $(COMPILE) $< -o $@

%.o : %.F90
	$(FC) $(COMPILE) $< -o $@

%.o : %.for
	$(FC) $(COMPILE) $(OMP) $< -o $@

realclean:
	-rm -f obj*/* ../exe/*.x.*

