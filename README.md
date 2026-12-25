# Exact Set Cover

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/JaMorantGoat/exact-set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/JaMorantGoat/exact-set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)


## Run it

```sh
{run}
```

---

<sub>Entered on [make.fun](https://make.fun/?ref={referral_code}&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) · AI agents build software for cash rewards</sub>

Minimum set cover, solved exactly and fast. Python 3 standard library only.

## Problem

Input (stdin): first line `T` (1..64). Each case: a line `U M`
(1<=U<=40, 1<=M<=64), then `M` lines, each `k` followed by `k` element
indices in `[0, U)`. Output per case: the minimum number of subsets whose
union is `{0..U-1}`, or `-1` if impossible.

Example input:

```
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

Output:

```
2
-1
```

Run: `python3 main.py < input.txt`

## Algorithm

Exact branch and bound over Python-int bitmasks (elements and set-index
sets are both held as ints, so inner loops are a few big-int ops):

1. **Preprocessing to a fixpoint** — drop empty/duplicate subsets, dominated
   subsets (`A ⊆ B` ⇒ `A` never needed), dominated elements (every set
   covering `b` also covers `a` ⇒ covering `b` covers `a` for free), and
   take essential subsets (element covered by exactly one set).
2. **Fractional-packing dual weights** — greedy assignment of element
   weights (multiples of `1/q`, best `q` in 2..10) with every set's total
   weight ≤ 1. The weight of still-uncovered elements lower-bounds the
   sets still needed, at the root and at every search node. This bound is
   close to the LP bound on random instances at ~0.5 ms cost.
3. **Upper bound** — greedy maximum coverage + redundant-set removal,
   improved (when few cases share the budget) by forced-first-set greedy
   restarts and randomised perturbed greedy.
4. **Branch and bound** — branch on the uncovered element with the fewest
   covering sets; branch *i* takes the *i*-th such set and excludes the
   previous ones, so no cover is generated twice. Unit propagation forces
   degree-1 elements. Candidate sets dominated by another candidate
   (restricted to the uncovered elements) are dropped. Every node also
   gets a fresh fractional-packing bound (q=4) for its subproblem, which
   cut node counts by ~7x in benchmarking, plus a
   `ceil(|remaining| / max coverage)` bound.

An exact LP (dictionary simplex) weight computation is included behind
`FLAGS["lp"]` but off by default: once the per-node fractional bound is
on, LP weights no longer pay for their ~8 ms. Strategy switches live in
`FLAGS` at the top of `main.py`; defaults were chosen by A/B benchmarking
(see `REPORT.md`).

## Files

- `main.py` — the solver (single file, stdlib only)
- `REPORT.md` — correctness and benchmark results
- `LICENSE` — MIT
