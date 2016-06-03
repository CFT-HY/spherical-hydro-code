
Instructions for (re) generating spherical hydro runs for prace parameters (giving ideal predictions for mean square fluid velocities).

0. Make the spherical hydro code

1. Run script doprace.sh (in run/dimensionless/prace/):
	./doprace.sh <PATTERN> <interval>
e.g.	./doprace.sh weak-scaled_etatilde0.19_v0.92_dx2 20

2. Run matlab script getAllKappa (in matlab/), ideally in run/dimensionless/prace/ [assumes that there is the standard prace-results directory to copy to]

