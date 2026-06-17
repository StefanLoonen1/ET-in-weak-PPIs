The MEcPP substrate geometry was optimized using the B3LYP functional and 6-31 G* basis set. From this geometry the charges where derived using Merz kollman population analysis using Hartree-Fock and the 6-31 G* basis set, which was then used to do RESP partial charge fitting in antechamber. 

antechamber -i MEcPP_MK_pop.log -fi gout \
  -o MEcPP_MK_pop.mol2 -fo mol2 \
  -c resp -nc -2 -at gaff2


Parmchk2 was used to generate missing parameters:

parmchk2 -i MEcPP_MK_pop.mol2 -f mol2 -o MEcPP.frcmod

The atom names of the output mol2 were adapted to match what is in the pdb: MEcPP_MK_pop.mol2 > MEcPP.mol2  