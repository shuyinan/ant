#!/bin/csh
if (-e Test.FChk) then
mv -f Test.FChk Test.FChk_1
endif
g09 < qc.in > qc.out
