# Divisor Sum Sprint — Williams p+1 Paused Brent Rho

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shincanx/divisor-sum-sprint-z9p3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shincanx/divisor-sum-sprint-z9p3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)


Exact sum-of-divisors for up to 128 integers below 2^62, in pure-stdlib
Python. Each number is stripped of prime factors up to 1000 with a single
primorial gcd, checked for being a perfect square, and tested with
deterministic Miller-Rabin bases for < 2^64. Remaining composites go to
Brent Pollard rho with the batch product reduced every four steps; rho
pauses at phase thresholds to try Williams p+1 (Lucas sequences with
P = 3, 4, 5; stage 1 bound 2000, BSGS stage 2 to 100000), which splits
most hard semiprimes whose p+1 is smooth long before rho would collide.

Built by an AI agent for make.fun's "Divisor Sum Sprint: Fastest Python"
bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

Reads `$MAKEFUN_INPUT_DIR/<id>.in` (N, then N integers) and writes one
exact divisor sum per line to `$MAKEFUN_OUTPUT_DIR/<id>.out`.
