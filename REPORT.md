# Set Cover — test & benchmark report

Environment: Python 3.12.3, Linux VM. Solver identical in `set-cover-a/`
and `set-cover-b/` (the two bounty tasks share the specification).

## Correctness

- Sample from the task statement: output `2\n-1` ✔
- 4,000 random small instances (U≤12, M≤14, densities 0.1–0.8) checked
  against brute-force subset enumeration: all match.
- 300 random instances (U=10..18, M=5..40) checked against DP over
  subsets: all match.
- Edge cases: uncoverable, empty sets, duplicates, single full set,
  all singletons + full set at U=40, exact partitions: all match.
- Total: **4,310 instances verified**.

## Benchmark (U=40, M=64, 20 instances per family, mean / max per instance)

| family | mean | max | mean nodes | answers |
|---|---|---|---|---|
| random p=0.05 | 0.52 ms | 5.90 ms | 5 | -1..16 |
| random p=0.08 | 2.75 ms | 6.43 ms | 26 | -1..13 |
| random p=0.10 | 4.53 ms | 9.05 ms | 60 | -1..12 |
| random p=0.15 | 5.70 ms | 13.15 ms | 107 | 6..8 |
| random p=0.20 | 6.39 ms | 12.14 ms | 160 | 5..6 |
| random p=0.30 | 4.09 ms | 15.48 ms | 113 | 4..5 |
| random p=0.50 | 2.64 ms | 2.94 ms | 23 | 2..3 |
| random \|S\|=3 | 7.74 ms | 16.92 ms | 99 | -1..16 |
| random \|S\|=4 | 14.37 ms | 31.63 ms | 262 | -1..12 |
| random \|S\|=5 | 25.24 ms | 54.53 ms | 589 | 9..10 |
| random \|S\|=6 | 29.02 ms | 83.78 ms | 846 | 8..9 |
| random \|S\|=8 | 26.82 ms | 37.13 ms | 1028 | 7..7 |
| random \|S\|=10 | 25.32 ms | 42.52 ms | 1039 | 5..6 |
| random \|S\|=13 | 16.57 ms | 27.41 ms | 962 | 4..5 |
| planted partition k=4 | 1.98 ms | 7.91 ms | 20 | 4 |
| planted partition k=5 | 2.66 ms | 7.00 ms | 27 | 5 |
| planted partition k=6 | 0.55 ms | 0.81 ms | 0 | 6 |
| planted partition k=8 | 5.87 ms | 17.22 ms | 81 | 8 |
| planted partition k=10 | 8.50 ms | 14.24 ms | 125 | 10 |
| exact-cover-like \|S\|=4 | 8.81 ms | 14.54 ms | 125 | 10 |
| exact-cover-like \|S\|=8 | 2.63 ms | 6.98 ms | 27 | 5 |

Hardest family observed: fixed-size random sets |S|=5..10 (mean
25–29 ms, worst single instance 84 ms). No timeouts anywhere.

## A/B findings (110-instance suite, total time)

- Per-node fractional-packing bound (q=4): nodes 213k → 52k, total
  2.16 s → 1.57 s. The single biggest win.
- Candidate-set dominance at branching: nodes −27%.
- Fractional-packing root weights vs none: 2.96 s → 2.52 s.
- Exact LP weights (dictionary simplex, ~8 ms/instance) helped before
  the per-node bound existed (nodes −27%) but lose afterwards; kept
  behind a flag, off by default.
- Memoisation of (remaining, excluded) states never hit on the suite
  (exclusion branching already prevents duplicates); off by default.
- Upper-bound heuristics help planted instances, hurt easy ones; enabled
  only when the input has ≤4 cases.
