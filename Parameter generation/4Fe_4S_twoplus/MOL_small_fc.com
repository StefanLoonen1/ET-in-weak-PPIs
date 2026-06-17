%Chk=MOL_small_opt.chk
%Mem=32GB
%NProcShared=64
#P UB3LYP/GenECP Freq 
 SCF=(XQC,NoIncFock,Damp,MaxCycle=512) 
 Geom=AllCheckpoint 
 noSym 
 Guess=Mix
 Integral=(Grid=UltraFine) 
 IOp(7/33=1)
 
S C H 0
6-31G*
****
Fe 0
LANL2DZ
****

Fe 0
FE-ECP 2 10
d potential
  3
1    392.6149787            -10.0000000
2     71.1756979            -63.2667518
2     17.7320281            -10.9613338
s-d potential
  5
0    126.0571895              3.0000000
1    138.1264251             18.1729137
2     54.2098858            339.1231164
2      9.2837966            317.1068012
2      8.6289082           -207.3421649
p-d potential
  5
0     83.1759490              5.0000000
1    106.0559938              5.9535930
2     42.8284937            294.2665527
2      8.7701805            154.4244635
2      8.0397818            -95.3164249
