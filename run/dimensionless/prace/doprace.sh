#!/usr/bin/env bash

if [ ! -d "./intermediate/" ]; then
    (>&2 echo Should be run from run/dimensionless/prace/ subdirectory!)
    exit 1;
fi

# Where the hydro executable really is!
hydroexec=$(greadlink -m ../../hydro)
# And extract...
extractexec=$(greadlink -m ../../extract.py)

if [[ ! -x "$hydroexec" ]] || [[ ! -x "$extractexec" ]]; then
    (>&2 echo check that $hydroexec and $extractexec exist and are executable)
    exit 1;
fi

# This shuld be a pattern that matches the input files to run
# I've just set it to a single file to test just now...
#which_to_run=input
#which_to_run=input-weak-scaled_etatilde0.19_v0.92_dx2
which_to_run=$1
interval=$2

echo "Working on $which_to_run, interval $interval"

find ./intermediate ./strong ./weak | grep $which_to_run \
    | while read inputfile; do

    # NB if Ctrl-C pressed in here, we do not check! The next iteration
    # will still run!!!

    dirname=$(dirname $inputfile)
    basename=$(basename $inputfile)

    # details about the run come after "input-" in the filename
    specs=${basename##input-}

    # result directory
    resultname=results-$specs

    # don't complain if it already exists
    mkdir -p $dirname/$resultname/

    # do stuff in subdir
    pushd $dirname/$resultname/  > /dev/null

    echo ==============================================================
    echo running hydro in dir:
    echo $dirname/$resultname/
    echo with input:
    echo $basename
    echo ==============================================================

    # noisy way to do it:
    #$hydroexec ../$basename  > >(tee stdout.log) 2> >(tee stderr.log >&2)
    # quieter:
    $hydroexec ../$basename  > hydro-stdout.log 2> hydro-stderr.log

    echo now running extract.py
    $extractexec field.dat $interval > extract-stdout.log 2> extract-stderr.log

    echo done!

    # back to original dir
    popd > /dev/null

done
