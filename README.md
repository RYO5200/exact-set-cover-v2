# exact-set-cover-v2

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/RYO5200/exact-set-cover-v2/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/RYO5200/exact-set-cover-v2/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python: component splitting, dominance
reduction, greedy and primal-dual bounds, then iterative-deepening branch
and bound with a packing lower bound and a SWAR top-k gains bound.

## Run it

```sh
python3 main.py < sample_in.txt
```

With an `/input/<id>.in` file present it reads that and writes
`/output/<id>.out`; otherwise it reads standard input. Input is a batch:
`T`, then per case `U M` and `M` lines of `k` followed by `k` element
indices. Output is the minimum number of subsets covering all elements,
or `-1` if impossible, one per line.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
