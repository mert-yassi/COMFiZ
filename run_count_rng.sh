#!/bin/sh
# Counts the random words of one call of each sampler and gadget, excluding the
# masking of the inputs:
#     ./run_count_rng.sh                  (1000 calls per routine)
#     ORDERS="1 3" ./run_count_rng.sh 500
cd "$(dirname "$0")" || exit 1
calls=${1:-1000}
out=build_count_rng
rm -rf $out
mkdir -p $out

echo "Random words per call"
echo
for d in ${ORDERS:-1 2 3 4 5}; do
    for s in comfiz bptbc24 bptbc24_nr; do
        case $s in
            comfiz)     src=COMFiZ;  def="-DSAMPLER_COMFIZ" ;;
            bptbc24)    src=BPTBC24; def="-DSAMPLER_BPTBC24" ;;
            bptbc24_nr) src=BPTBC24; def="-DSAMPLER_BPTBC24 -DBPTBC24_NR" ;;
        esac
        gcc -std=c99 -O3 -ftrapv -fstack-protector-strong -Wno-stringop-overflow \
            -DCOUNT_RNG -DMASKORDER=$d $def -I$src $src/*.c apps/count_rng.c \
            -lm -o $out/${s}_d$d || exit 1
        ./$out/${s}_d$d $calls
    done
    echo
done
