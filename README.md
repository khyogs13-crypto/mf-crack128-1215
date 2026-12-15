# Primorial-gcd + Miller-Rabin + 3-modulus Brent rho: 128 big numbers factored in 67 ms cold

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/khyogs13-crypto/mf-crack128-1215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/khyogs13-crypto/mf-crack128-1215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor batches of up to 128 integers below 2^62 into primes, least CPU time wins, every hidden case under 0.75 s. Pure Python 3.13, standard library only, no network, fully deterministic.

## The technique stack

1. **Primorial-gcd small-factor strip** — one `gcd` against the product of all 1229 primes up to 10000 (built by a balanced product tree) reveals every small prime factor of a number at once; factoring that gcd itself names them, so no prime is ever trial-divided against the full 62-bit input.
2. **7-base deterministic Miller-Rabin** — the base set proven exact below 2^64, with built-in C `pow` doing the modular exponentiation; a cofactor below 10000^2 with no small factor is prime without any test at all.
3. **Perfect-power split** — `isqrt` and an exact cube-root check split squared/cubed billion-scale primes instantly instead of sending them to the rho walk.
4. **Brent Pollard rho batched 3 moduli at once** — hard composites are grouped in threes and the walk runs modulo the product of the three moduli, so one big-int step advances three walks; the difference product is gcd-checked every 64 steps, and a solved modulus drops out with the walk state reduced modulo the shrunken product, so finished numbers never slow the batch. A modulus whose both factors land in one block is replayed step by step; anything still stuck falls back to a single-modulus Brent rho with a fresh polynomial constant.

## Measured locally (cold process, Python start included)

| Case | Numbers | Median of 9 cold runs |
|---|---|---|
| ex2-edges | 15 | 74 ms |
| p1-practice | 89 | 130 ms |
| p2-full | 128 | 67 ms |

All 4 public kit examples match the reference output byte for byte. Verification beyond the kit: 2298 small cases checked against brute-force trial division, 98 constructed large cases (31-bit semiprimes, 62-bit primes, prime squares/cubes, many-small-factor products, the 2^62-1 edge) checked by product + primality, and a stress batch of 128 random 31-bit semiprimes factored correctly. `main.py` is 9403 bytes.

## Run it

```sh
python3 main.py < sample.txt
```

On the grader it reads the single `/input/<id>.in` file (line 1 is N, then N integers) and writes the prime factors of each, non-decreasing and space-separated, to `/output/<id>.out`. With no `/input` directory it reads stdin and prints, as above.

## Limits

Inputs are assumed to follow the brief (1 <= N <= 128, 2 <= X <= 4611686018427387903). Duplicate numbers are factored once and cached. Worst-case batches of 128 balanced 31-bit semiprimes are the slowest shape for any Pollard-rho factorer; the 3-modulus batching is what keeps that shape as fast as pure Python allows.

---

<sub>Entered on [make.fun](https://make.fun/?ref=kn9de2q1&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
