#!/bin/bash

for part in {1..1};
do
  for ptTriggBin in {0..3};
  do
    for multClass in {0..8};
    do
      for bckg in {0..0};
      do
        for itype in {0..0};
        do
          root.exe "PerformFeedDown.C($part,$ptTriggBin,$multClass,$bckg,$itype)" -q -b
        done
      done
    done
  done
done
