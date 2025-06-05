#!/bin/bash

#set up the parent folder where you want to run your calculation.
parent=/FOLDER_RUNNING_EXAMPLE

#we considered three dynamics methods here, namely: CSDM, kappa CSDM, and ekappaCSDM
for i in CSDM kCSDM6 kCSDM7
do
mkdir ${i}
cd ${i}
#we are considering initial collision energy equals 4.0, 4.5, 5.0 5.5, 6.0, 6.5, 7.0 eV
for c in 4.0 4.5 5.0 5.5 6.0 6.5 7.0
do
mkdir collision_${c}
cd collision_${c}
#we are considering initial vibrational quantum number equals 0, 5, 10, 15, 20
for v in 0 5 10 15 20
do 
mkdir vibration_${v}
cd vibration_${v}
#we are considering initial rotational quantum number equals 1, 7, 13, 19
for j in 1 7 13 19
do
mkdir rotation_${j}
cd rotation_${j}
#we are considering minimal and maximal impact parameters equals 0-1, 1-2, 2-3, 3-4, 4-5
for b in 1 2 3 4 5
do
mkdir impact_parameter_${b}
cd impact_parameter_${b}
bmin=`echo \(\${b} \- 1.00 \)|bc -l`
bmax=`echo \(\${b} \+ 0.00\)|bc -l`
#we are considering initial electronic state equals 1 or 2
for s in 1 2
do
mkdir electronic_state_${s}
cd electronic_state_${s}

  #for each of the input, we compute 1000 trajectories, and we running calculations with the same
  #initial condition parameters for 11 times. This said, we are running 11000 trajectories for each
  #of the initial condition parameters. We did 11000 instead of 10000 because we always want to have 
  #additional trajecotris in case some of them are bad, i.e. not conserving energy. Such that we 
  #can discard those bad ones in final state analysis.
  for k in {1..11}
  do
    mkdir $k
    cd $k
    now=`pwd`
    cp ${parent}/*.tmp $now
    #set up an initial random seed 
    add=`echo \( $RANDOM \+ $RANDOM \+ $RANDOM \+ $RANDOM \+ $RANDOM \+$RANDOM \+ $RANDOM \+$RANDOM \+ $RANDOM \+$RANDOM \)|bc -l`
    echo "  ranseed=$add " > ran.tmp 
    #if method equals CSDM, we use methflag=4 
    if [ $i == "CSDM" ] 
    then
      echo "  nsurfi=$s nsurf0=$s nsurft=6 methflag=4 couplingdecay=4.0" > meth.tmp
      echo "\$end" >> meth.tmp
      echo "\$atomdiatom" >> meth.tmp
      echo " ecol=$c vvad=$v jjad=$j rrad0=10.0 arrad=1 b_min=$bmin b_max=$bmax" >> meth.tmp
    #if method equals kappa CSDM, we use methflag=6 
    elif [ $i == "kCSDM6" ] 
    then 
      echo "  nsurfi=$s nsurf0=$s nsurft=6 methflag=6" > meth.tmp
      echo "\$end" >> meth.tmp
      echo "\$atomdiatom" >> meth.tmp
      echo " ecol=$c vvad=$v jjad=$j rrad0=10.0 arrad=1 b_min=$bmin b_max=$bmax" >> meth.tmp
    #if method equals e kappa CSDM, we use methflag=7
    elif [ $i == "kCSDM7" ]
    then    
      echo "  nsurfi=$s nsurf0=$s nsurft=6 methflag=7" > meth.tmp
      echo "\$end" >> meth.tmp
      echo "\$atomdiatom" >> meth.tmp
      echo " ecol=$c vvad=$v jjad=$j rrad0=10.0 arrad=1 b_min=$bmin b_max=$bmax" >> meth.tmp
    fi
    #put all files together to form the complete input
    #Note that head.tmp, mid.tmp, and tail.tmp are part of the input that is the same 
    #for all different initial condition parameters. 
    cat head.tmp ran.tmp mid.tmp meth.tmp tail.tmp > o3_${i}_${c}_${v}_${j}_${b}_${s}_${k}.in
    rm *.tmp
    cd ..
  done

cd ..
done
cd ..
done
cd ..
done
cd ..
done
cd ..
done
cd ..
done

