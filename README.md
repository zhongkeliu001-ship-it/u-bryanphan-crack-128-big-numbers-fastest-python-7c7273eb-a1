[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zhongkeliu001-ship-it/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-a1/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zhongkeliu001-ship-it/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-a1/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers — Fastest Python (a1)

Factors up to 128 integers below 2^62 into primes, fast. `main.py`
reads the single `/input/<id>.in` file (line 1 is N, then N integers)
and writes `/output/<id>.out` with one line per integer: its prime
factors in non-decreasing order, separated by single spaces. With no
input file it falls back to stdin/stdout for local use.

Method: small prime factors below 1000 are stripped with one batch gcd
against their primorial, primality uses deterministic Miller-Rabin
bases chosen by size, squares and cubes are recognised directly, and
the remainder goes to Pollard's rho with Brent's cycle search.
Repeated inputs are answered from a cache.

## License

MIT — see [LICENSE](LICENSE).
