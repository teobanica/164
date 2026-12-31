# Arithmetic easiness VII: integer moments and capacity

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 44 pages)](164.pdf) | [LaTeX source](164.tex) | [Code and reference files](code164/)

## Prescribing the order at 2

Choose any positive integer $h$. There is a probability measure with support $[-4,4]$ and integer moments whose least realization order at $2$ is exactly $h$. At every odd prime these moments admit no compact realization of finite order. The case $h=0$ on this interval remains open.

We prove a converse to the capacity bound for integer moments with prescribed supports and local orders. We also compute the dyadic minima of Mahler valuations for the arcsine and semicircle laws of radius 4.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code164
python3 -B check.py
```

The [runner](code164/check.py) compares the output of 7 programs with their reference files, ignoring whitespace. See the [expected output](code164/checks.txt), the [program notes](code164/README.md) and [Section 12](164.pdf#page=42) for the scope of the calculations. The extended path calculations require C++17 and GMP. The CUDA census is optional.
