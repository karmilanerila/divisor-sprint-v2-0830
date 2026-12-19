# Divisor Sum Sprint — fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/karmilanerila/divisor-sprint-v2-0830/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/karmilanerila/divisor-sprint-v2-0830/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Sum of all positive divisors for up to 128 integers below 2^62, exact.
Trial division by small primes, deterministic Miller-Rabin for 64-bit,
a Pollard p-1 prestage using the built-in modular exponentiation, then
batch-product Pollard-Brent: one rho sequence modulo the product of a
chunk of hard composites, with Brent state preserved across factor
extractions.

Run: `python3 main.py` reads `/input/<id>.in` and writes
`/output/<id>.out` (standard input/output when no input file exists).

More at [make.fun](https://make.fun).
