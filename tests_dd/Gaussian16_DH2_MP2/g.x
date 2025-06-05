#!/bin/csh
module load /panfs/roc/soft/modulefiles.mesabi/gaussian/g16.b01
if (-e Test.FChk) then
mv -f Test.FChk Test.FChk_1
endif
/usr/bin/time g16 < qc.in > qc.out
