#!/bin/bash

a=1.0
b=2.0
path=baba
c=`python - ${a} ${b} << "END"
import sys
a = float(sys.argv[1])
b = float(sys.argv[2])
c = a + b
print c
END`
echo ${c}
echo ${path}baba
#mkdir ${c}
