#!/usr/bin/env bash
# Called in the decomposed case directory by scripts/run.sh.
echo "Starting MTCFD on $np MPI ranks"
mpirun --bind-to core --map-by core -np "$np" "${solver:-$root/bin/MTCFD}" -parallel > log.solve 2>&1
grep -q '^End' log.solve
if [[ -z ${solver:-} ]]; then
    test -s postProcessing/MTCFD.csv
    test "$(wc -l < postProcessing/MTCFD.csv)" -eq "$(( $(grep -c '^Time = ' log.solve) + 1 ))"
fi
if [[ $1 == test ]]; then
    test "$(grep -c '^Time = ' log.solve)" = "$steps"
    if grep -Ei '(^|[[:space:]])[+-]?(nan|inf)([[:space:]]|$)|FOAM FATAL' log.solve; then exit 1; fi
fi
tail -8 log.solve
