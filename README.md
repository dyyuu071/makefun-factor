# factor128

Fast pure-Python prime factorisation for batches of up to 128 integers
`2 <= X <= 2^62 - 1` (make.fun "Crack 128 Big Numbers" free sprint).

`main.py` reads the single `<id>.in` file in `$MAKEFUN_INPUT_DIR`
(default `/input`): line 1 is `N`, then `N` integers. It writes
`<id>.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`) with one line per
integer: its prime factors in non-decreasing order, space-separated,
with multiplicity.

Algorithm:

- Trial division by the primes below 1000, done for large inputs as one
  gcd against their primorial plus extraction of the gcd's factors.
- Deterministic Miller-Rabin: first prime bases below their strong-
  pseudoprime thresholds, otherwise the seven bases known to decide
  every `n < 2^64`. Cofactors below `1009^2` after trial division are
  prime outright.
- Pollard's rho with Brent cycle search and batched gcd (batch 128,
  q reduction deferred 8 steps, loops unrolled by 8). Each composite
  cofactor first runs solo Brent rounds up to `r = 256`; survivors are
  grouped three at a time (pairwise coprime, largest first) and their
  rho walks are packed into one integer by the Chinese remainder
  theorem, so one big-integer iteration advances three walks while the
  Python loop cost is shared. Lanes that finish drop out with the
  remaining lanes' Brent state preserved.

Duplicates and repeated cofactors are cached. Standard library only;
deterministic output (starts and polynomials derive from the input).

Run as the grader does: `python3 -P -s main.py` with the input/output
directory environment variables set.

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) [![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dyyuu071/makefun-factor/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) [![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dyyuu071/makefun-factor/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
