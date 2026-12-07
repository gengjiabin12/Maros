#!/bin/bash

array_AssocParticles=("K0Short")
# "Lambda" "AntiLambda")
# array_AssocParticles=("Pion")
# array_AssocParticles=( "XiMinus" "XiPlus" "OmegaMinus" "OmegaPlus")
array_Regions=("Near" "Away" "UE")
# array_InvMassRegions=("p" )
for i in ${!array_Regions[@]};
do
  for j in {0..0}
  do
    for k in {0..3}
    do
      for imult in {0..0}
      do
        for itype in {12..12}
        do
        root.exe "CalculateSystematics.C(\"${array_Regions[$i]}\",$j,$k,$imult,$itype)" -q -b
        done
      done
    done
  done
done
