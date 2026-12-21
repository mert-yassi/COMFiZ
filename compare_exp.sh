#!/bin/sh
# Times SecFxpExp against Falcon's fixed-point ApproxExp masked with the B2A of
# TCHES 2018 (2^d) and of CHES 2014 (d^2), at the orders of COMPARE_ORDERS.
#     ./compare_exp.sh
#     ORDERS="1 2" ./compare_exp.sh
cd "$(dirname "$0")/build" || exit 1
LD_LIBRARY_PATH=$PWD:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH

orders=${ORDERS:-$(ls compare_secfxppolyexp_d* 2>/dev/null | sed 's/.*_d//' | sort -n)}

time_of() {
    ./"$1" | awk '{ sub("us", "", $2); print $2 }'
}

printf "%3s %14s %16s %16s\n" d "CORDIC (us)" "poly 2^d (us)" "poly d^2 (us)"
for d in $orders; do
    printf "%3d %14s %16s %16s\n" "$d" "$(time_of compare_secfxpexp_d"$d")" \
        "$(time_of compare_secfxppolyexp_d"$d")" "$(time_of compare_secfxppolyexpq_d"$d")"
done
