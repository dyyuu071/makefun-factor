# factor128

Fast pure-Python prime factorisation for batches of up to 128 integers
`2 <= X <= 2^62 - 1` (make.fun "Crack 128 Big Numbers" free sprint).

`main.py` reads the single `<id>.in` file in `$MAKEFUN_INPUT_DIR`
(default `/input`): line 1 is `N`, then `N` integers. It writes
`<id>.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`) with one line per
integer: its prime factors in non-decreasing order, space-separated,
with multiplicity.

Algorithm: trial division by the primes below 1000, deterministic
Miller-Rabin for `< 2^64` (bases 2, 325, 9375, 28178, 450775, 9780504,
1795265022), and Pollard's rho with Brent cycle search and batched gcd.
Duplicate inputs are cached. Standard library only; deterministic output.

Run as the grader does: `python3 -P -s main.py` with the input/output
directory environment variables set.
