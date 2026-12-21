#!/bin/sh
# Times COMFiZ with and without U_sigma and W_0 precomputed, at every order built:
#     ./run_precomputed.sh
#     ORDERS="1 2" ./run_precomputed.sh
cd "$(dirname "$0")/build" || exit 1
LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH

orders=${ORDERS:-$(ls comfiz_pre_d* 2>/dev/null | sed 's/.*_d//' | sort -n)}

time_of() {
    ./"$1" | awk '{ sub("us", "", $2); print $2 }'
}

printf "%3s %14s %18s %10s\n" d "COMFiZ (us)" "precomputed (us)" reduction
for d in $orders; do
    t=$(time_of comfiz_d"$d")
    p=$(time_of comfiz_pre_d"$d")
    awk -v d="$d" -v t="$t" -v p="$p" \
        'BEGIN { printf "%3d %14.2f %18.2f %9.1f%%\n", d, t, p, 100 * (t - p) / t }'
done
