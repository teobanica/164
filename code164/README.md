# Arithmetic easiness VII: integer moments and capacity

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected output and Section 12 of `164.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `moments4.py` | `moments4.txt` |
| `endpoint.py` | `endpoint.txt` |
| `finite.py` | `finite.txt` |
| `tree.py` | `tree.txt` |
| `lattice24.py` | `lattice24.txt` |
| `localizing.py` | `localizing.txt` |
| `dyadic.py` | `dyadic.txt` |

The program `dyadic.py` computes the binomial moments in Theorem 8.5 from the two sequences of ordinary moments, using the signed Stirling recurrence modulo 2^2048. A nonzero residue determines the valuation exactly. A zero residue gives a lower bound, which suffices because every tested minimum and power-of-two valuation is negative. The last line for each law tests the left endpoint 2048 only. The method is independent of the logarithmic series in the proof.

The program `localizing.py` provides an additional check. Count strict paths using the two localizing determinants in ordinary moments.

The program `finite.py` uses integer arithmetic throughout. It certifies one branch to depth 2047 with strict Toeplitz positivity and local norm at most one on this prefix. Its computations at later indices are truncated only for the auxiliary triangular polynomials and scalar products. The proof gives the rounding error bounds. The Mahler congruences themselves are exact. The last test recomputes binary matrix parities from values of Chebyshev polynomials. The overall check does not assert existence at infinite depth.

The program `tree.py` enumerates strict prefixes by integer circle recursions. It compares the nine child counts for degree seven with the device report and also checks the two bounds on infinite products using rational upper estimates. The program `lattice24.py` verifies the two-sided parity formula, matrix ranks and polynomial inversion in selected finite cases. These calculations supplement the general proofs.

## Extended path certificate

Use a C++17 compiler with the GNU Multiple Precision Arithmetic Library and its C++ interface. Keep assertions enabled. For example, on Linux run

```sh
g++ -std=c++17 -O3 long.cpp -lgmpxx -lgmp -o long
./long > replay.txt
cmp replay.txt long.txt
```

The default run targets row 16900. It may take several minutes. For a shorter run, use `./long 8191` and compare the initial rows. Each ordinary line records the row, a lower bound for the running minimum of the inner product with one in millionths, an upper bound for the largest coefficient norm rounded up to an integer and a lower bound on the number of accurate bits in the residual estimate. The last line records the failed extension and its strict margin in millionths. This is a statement about one branch only. The program tests integer inequalities with outward rounding, as described in Proposition 10.5. The executable and replay files are local build products.

## Alternative branch

Keep assertions enabled and use the same toolchain. This separate run tests alternatives at row 16895. Variant 47 adds 24 times the local modulus. Its terminal row 16920 gives strict positivity through degree 33841. A stopped attempt in this search makes no assertion about every possible continuation.

    g++ -std=c++17 -O3 branch.cpp -lgmpxx -lgmp -o branch
    ./branch 16920 > branch-replay.txt
    cmp branch-replay.txt branch.txt

## Optional CUDA replay

For the independent degree-seven and degree-eight census, use

```sh
nvcc -std=c++17 -arch=sm_86 -O2 -o tree tree.cu
./tree
```

The file `tree_cuda.json` records the run on the RTX 3050 6GB Laptop GPU. The kernel uses 524288 blocks of 128 threads. Each thread decodes a length-seven candidate, checks integer moment determinants and, for a strict prefix, tests all eight candidates at the next level. The output is a histogram of the numbers of children. The Python test independently constructs the same histogram using the reflection recurrence, without using the determinant implementation. Device names, driver versions and formatting may differ. Only the counts enter the mathematical comparison.
