# Packed Brent Factorer 128

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jehan771/packed-brent-factorer-128/rank.svg)](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jehan771/packed-brent-factorer-128/rank.svg)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jehan771/packed-brent-factorer-128/reward.svg)](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jehan771/packed-brent-factorer-128/reward.svg)

Fastest-Python entry for the make.fun bounty "Crack 128 Big Numbers":
factor up to 128 integers (each `2 <= X <= 2^62 - 1`) into primes,
least CPU time wins. Pure Python 3.13 standard library, single file
`main.py`, reads `/input/<id>.in` and writes `/output/<id>.out`
(stdin/stdout fallback for local checks).

## Algorithm

The whole batch is factored together in rounds, because most numbers
in a batch are easy and only a few are hard semiprimes:

1. **Deduplicate** repeated inputs.
2. **Primorial-gcd strip**: one `gcd(n, primorial)` against the product
   of all primes up to 1000 reveals every small prime factor at once;
   they are extracted with multiplicity (the squarefree gcd remainder
   is handled with an early `p*p > g` break).
3. **Perfect-power checks**: `isqrt` for squares (prime powers) and a
   verified float cube-root estimate for cubes, before any rho work.
4. **Deterministic Miller-Rabin** for `< 2^64`, tiered by size
   (proven strong-pseudoprime thresholds: 1-3 bases for small `n`,
   5 bases below `2.15e12`, the 7-base set
   `[2, 325, 9375, 28178, 450775, 9780504, 1795265022]` above that),
   so strong pseudoprimes and Carmichael numbers are handled exactly.
5. **Pollard p-1 stage 1** (`B = 30`, one built-in `pow`) splits
   composites whose factor `p` has `p - 1 | lcm(1..30)` — common for
   the medium factors in these batches, and far cheaper than rho.
6. **Packed Pollard-Brent**: remaining composites are grouped by size
   (packed modulus target ~640 bits, at most 8 per pack) and split by
   a single Brent walk modulo the product `M` of the group. The walk
   modulo `M` projects onto the walk modulo each member, so a batch
   gcd against `M` (every 64 steps) reveals which members gained a
   factor, and `gcd(q, n)` extracts it. Members leave the pack as they
   split and `M` shrinks; the last member simply continues the same
   walk as individual Brent, so no progress is ever discarded.
   Backtracking and a deterministic `c = 2, 3, ...` individual Brent
   fallback cover the rare same-batch double collision.
7. Split parts re-enter classification in the next round; factors are
   sorted and joined once at the end.

Everything is deterministic (fixed polynomial `x^2 + 1`, fixed seeds),
so repeated runs are byte-identical. Inner loops are unrolled with
chunked difference-product reduction, and only `os`, `sys`, and
`math.gcd`/`math.isqrt` are imported.

## Local measurements (DEV, not server)

Median wall time per run including Python startup, local machine
(Python 3.12; grader runs 3.13), public examples:
ex1-brief ~44 ms, ex2-edges ~75 ms, p1-practice ~73 ms,
p2-full ~70 ms. Against an individual-Brent baseline with the same
strip/Miller-Rabin front end, the packed design is ~12% faster over
the public examples plus 16 synthetic hidden-style batches.

## License

MIT, see `LICENSE`.
