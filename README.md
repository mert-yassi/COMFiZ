# COMFiZ

Artifact for **COMFiZ: CORDIC-based Masked Fixed-point SamplerZ**. It contains the C implementation of COMFiZ, the baseline implementation of Berthet et al. (BPTBC24), the benchmark drivers, and the script verifying the error analysis.

## Disclaimer

This is research code for reproducing the results of the paper. It has not been audited or hardened for production use, and its security holds only in the t-probing model. It is provided "as is", without warranty of any kind; see `LICENSE`.

The code in `BPTBC24/` is taken from [masked_FALCON](https://github.com/burak231708/masked_FALCON), the implementation of Berthet et al., *Masked Computation of the Floor Function and Its Application to the FALCON Signature* (IACR CiC 2025), and is used here only for the comparison experiments. We replaced its random number generator with ChaCha20 and added the Newton–Raphson reciprocal of Berthet et al., *Improving the Masked Division for the FALCON Signature* (ePrint 2025/628), used in BPTBC24+NR.

## Layout

| Path | Contents |
| --- | --- |
| `COMFiZ/COMFiZ.c`, `.h` | The masked sampler `COMFiZ` |
| `COMFiZ/COMFiZ_gadgets.c`, `.h` | `SecCondAddSub`, `SecFxpExp`, `SecVarShift`, `SecLessThan`, `SecFxpBerExp`, `SecFxpInv`, `SecBaseSampler` and `SecFprToInt128`, the constant `ASTAR_Q62` (α*), and the polynomial baselines |
| `COMFiZ/gadgets.c`, `.h` | Masking primitives and mask conversions |
| `COMFiZ/utils.c`, `.h` | The ChaCha20 generator `rand64` and the 128-bit helpers |
| `BPTBC24/` | The implementation of Berthet et al., with its own copies of the primitives and the generator |
| `apps/` | Drivers: `main.c` (samplers), `bench_gadgets_main.c` (gadgets), `precomputed.c` (COMFiZ with `U_σ` and `W_0` precomputed), `count_rng.c` (random words per call) |
| `verify/comfiz_verify.sage` | Verifies the instantiation: constant rounding, the Section 4 bounds and the Corollary 2 conditions |
| `CMakeLists.txt` | Builds one shared library per implementation and order, and one executable per routine |
| `run_*.sh`, `compare_exp.sh` | Benchmark scripts, described below |

## Building and running

Requires CMake 3.13 or later and GCC or Clang.

```
chmod +x run_samplers.sh run_gadgets.sh compare_exp.sh run_count_rng.sh run_precomputed.sh
cmake -B build
cmake --build build -j
./run_samplers.sh
./run_gadgets.sh
```

The settings are at the top of `CMakeLists.txt`, and a change there takes effect at the next build:

```
set(MASKORDERS 1 2 3 4 5)                 # masking orders to build
set(COMPARE_ORDERS 1 2 4 6 7 8 10 12 15)  # orders of compare_exp.sh
set(COMPARE_CALLS 10000)                  # timed calls per compare_exp.sh binary
set(BATCHES 10)                           # timed batches per benchmark binary
set(BATCH_SIZE 1000)                      # calls per timed batch
```

Each order is built as its own library and set of executables, since `MASKSIZE` is fixed at compile time. The scripts detect which orders are present and run them all, or a subset:

```
ORDERS="1 3" ./run_gadgets.sh              # run a subset
./run_samplers.sh comfiz bptbc24_nr        # run named targets only
```

Each sampler and gadget binary runs `BATCHES` batches of `BATCH_SIZE` calls and reports the median per-call time across batches:

```
  COMFiZ             91.86us   (order 1, median of 10 batches of 1000 calls)
```

The timings in the paper use `BATCHES` = 100 and `BATCH_SIZE` = 1000. At the defaults, a full run over five orders takes several minutes, dominated by BPTBC24 at the higher orders.

The build produces three samplers: `comfiz` (COMFiZ), `bptbc24` (BPTBC24), and `bptbc24_nr` (BPTBC24 with the Newton–Raphson reciprocal, enabled via `BPTBC24_NR` inside `SamplerZ`). It also builds six paired gadgets: `SecFxpExp` vs. `SecApproxExp`, `SecFxpInv` vs. `SecFprInvNR`, and `SecFxpBerExp` vs. `SecFprBerExp`. For each order in `COMPARE_ORDERS`, it additionally compiles `SecFxpExp` and the two fixed-point polynomial baselines, `SecFxpPolyExp` and `SecFxpPolyExpQuad`, for `compare_exp.sh`.

Each binary times a single routine in isolation, so earlier runs in the same process do not affect measurements. Both implementations are compiled as shared libraries to ensure equal call overhead. For stable timings, pin the process to one core and lock the CPU frequency, for example with `taskset -c 2`, the `performance` governor, and turbo boost disabled.

## CORDIC against the fixed-point polynomial

```
./compare_exp.sh
ORDERS="8 10" ./compare_exp.sh
```

For each order in `COMPARE_ORDERS`, the script sequentially times `SecFxpExp` and the polynomial with each B2A, printing all three times. These routines have no rejection loop, so each time is the median of `COMPARE_CALLS` single calls. At the defaults, the run takes about half an hour, most of it at order 15. The TCHES 2018 B2A makes two recursive calls on one share fewer, so the polynomial's cost roughly doubles with each order; with the CHES 2014 B2A both methods are quadratic in the order.

## Precomputed 1/σ'

```
./run_precomputed.sh
```

The script runs `comfiz_d<d>` and `comfiz_pre_d<d>` at every built order and prints both times and the reduction. `comfiz_pre` computes `U_σ` and `W_0` once per key, outside the timing.

## Randomness

`rand64` in both trees is the ChaCha20 generator of Falcon's reference implementation, seeded once from `/dev/urandom` (`CryptGenRandom` on Windows). Every share, refresh and uniform word is drawn through it, and every timing includes it.

```
./run_count_rng.sh
ORDERS="1 3" ./run_count_rng.sh 500
```

`run_count_rng.sh` builds `apps/count_rng.c` with `-DCOUNT_RNG`, under which `rand64` counts its calls, and reports the mean number of 64-bit words drawn per call by each sampler and by `SecFxpExp`, `SecFxpInv`, `SecFxpBerExp` and their counterparts. The masking of the inputs is not counted. The default is 1000 calls per routine; the paper uses 10000.

## Verification

The SageMath script verifies that every stored constant is correctly rounded, evaluates the Section 4 bounds and Corollary 2 conditions (with and without the trial count), and simulates the pipeline to compare observed errors against those bounds. It takes under a minute, and every check should read `True` or `yes`. The fixed-point quantities are exact over `QQ` and the transcendental ones are evaluated in `RealField(200)`. Start Sage in the `verify` directory and load it:

```
cd verify
sage
```
```
sage: load("comfiz_verify.sage")
```
