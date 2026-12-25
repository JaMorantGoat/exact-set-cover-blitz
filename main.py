#!/usr/bin/env python3
"""Exact minimum set cover solver.

Input (stdin):  T, then per case "U M" followed by M lines "k e1 ... ek".
Output: per case, the minimum number of subsets covering {0..U-1}, or -1.

Algorithm (exact branch and bound over bitmasks):
  * Preprocessing, iterated to a fixpoint:
      - drop empty / duplicate subsets;
      - drop dominated subsets (A subset of B  =>  A is never needed);
      - drop dominated elements (every set covering b also covers a
        => covering b covers a for free);
      - take essential subsets (an element covered by exactly one set).
  * Dual-feasible element weights from a greedy fractional packing
    (weights are multiples of 1/q for the best q in 2..10; every set has
    total weight <= 1).  The weight of the still-uncovered elements is a
    lower bound on the sets still needed, at the root and at every node.
  * Upper bound: greedy maximum-coverage, improved by forced-first-set
    greedy restarts and randomised perturbed greedy when the gap warrants.
  * Lower bounds at every node: the fractional-packing weight above,
    ceil(|remaining| / max coverage), and a greedy element packing
    (elements no two of which share a set each need a distinct set).
  * Branching: pick the uncovered element with the fewest covering sets;
    branch i takes the i-th such set and excludes the previous ones, so no
    cover is generated twice.  Unit propagation forces degree-1 elements.
  * Memoisation of visited (remaining, excluded) states with the best
    (smallest) depth at which they were reached.

Only the Python standard library is used.  Sets are held as Python ints
used as bitmasks (U <= 40 elements, M <= 64 subsets), so the inner loops
are a handful of big-int operations.
"""

import sys
from math import ceil

sys.setrecursionlimit(10000)

# Node counter, used by the benchmark harness; harmless in production.
NODES = 0

# Tunable strategy switches (defaults chosen by benchmarking; the harness
# flips these for A/B tests).
FLAGS = {
    "memo": False,
    "packing": "none",      # 'static' | 'dynamic' | 'none' | 'both'
    "mc": "smart",            # 'scan' | 'static' | 'smart'
    "early_deg2": True,
    "order": "pop",          # 'pop' | 'wcov' | 'W' | 'popW'
    "frac": True,
    "lp": False,
    "tie_neigh": False,
    "cand_dom": True,
    "node_frac_depth": 99,
    "memo_norm": False,
    "node_frac_qs": (4,),
    "node_frac_close": 99,
}


def _greedy(sets, full, first=-1, mult=None, limit=10 ** 9):
    """Greedy max-coverage cover.  Returns (count, chosen_index_mask).
    `first` forces an initial set; `mult` perturbs scores per set."""
    rem = full
    chosen = 0
    count = 0
    if first >= 0:
        rem &= ~sets[first]
        chosen |= 1 << first
        count = 1
        if not rem:
            return count, chosen
    while rem:
        best_i = -1
        best_c = 0
        if mult is None:
            for i, s in enumerate(sets):
                c = (s & rem).bit_count()
                if c > best_c:
                    best_c = c
                    best_i = i
        else:
            best_score = 0.0
            for i, s in enumerate(sets):
                c = (s & rem).bit_count()
                if c:
                    score = c * mult[i]
                    if score > best_score:
                        best_score = score
                        best_i = i
                        best_c = c
        if best_i < 0:
            return 10 ** 9, 0
        rem &= ~sets[best_i]
        chosen |= 1 << best_i
        count += 1
        if count >= limit:
            return count, chosen
    return count, chosen


def _remove_redundant(sets, chosen):
    """Count sets in a cover after dropping redundant ones."""
    idx = [i for i in range(len(sets)) if (chosen >> i) & 1]
    cover_cnt = {}
    for i in idx:
        m = sets[i]
        while m:
            b = m & -m
            e = b.bit_length() - 1
            cover_cnt[e] = cover_cnt.get(e, 0) + 1
            m ^= b
    removed = 0
    for i in idx:
        m = sets[i]
        mm = m
        redundant = True
        while mm:
            b = mm & -mm
            if cover_cnt.get(b.bit_length() - 1, 0) < 2:
                redundant = False
                break
            mm ^= b
        if redundant:
            removed += 1
            mm = m
            while mm:
                b = mm & -mm
                cover_cnt[b.bit_length() - 1] -= 1
                mm ^= b
    return len(idx) - removed


def _preprocess(U, sets):
    """Iterated reductions.  Returns (offset, full_mask, sets) where offset
    counts essential sets already taken, or None if uncoverable."""
    full = (1 << U) - 1
    offset = 0
    sets = [s & full for s in sets if s & full]
    while True:
        # Dedupe + dominated-set removal: sort by size descending, keep a
        # set only if it is not a subset of an already kept (larger) set.
        sets = list(dict.fromkeys(sets))
        sets.sort(key=int.bit_count, reverse=True)
        kept = []
        for s in sets:
            for t in kept:
                if s & t == s:  # s subset of t
                    break
            else:
                kept.append(s)
        sets = kept
        if not sets:
            return (offset, 0, []) if full == 0 else None
        union = 0
        for s in sets:
            union |= s
        if union & full != full:
            return None

        # Element -> covering-set-index mask.
        elem_sets = [0] * U
        for i, s in enumerate(sets):
            m = s
            while m:
                b = m & -m
                elem_sets[b.bit_length() - 1] |= 1 << i
                m ^= b

        # Dominated elements: a is redundant if some other element b in the
        # universe has elem_sets[b] subset of elem_sets[a] (covering b then
        # automatically covers a).  For equal masks keep the first only.
        elems = [e for e in range(U) if (full >> e) & 1]
        redundant_elem = 0
        for a in elems:
            ea = elem_sets[a]
            for b in elems:
                if b == a:
                    continue
                eb = elem_sets[b]
                if eb & ea == eb and (eb != ea or b < a):
                    redundant_elem |= 1 << a
                    break
        if redundant_elem:
            full &= ~redundant_elem
            sets = [s & full for s in sets]
            sets = [s for s in sets if s]
            if full == 0:
                return offset, 0, []
            continue

        # Essential sets: element covered by exactly one set.
        essential = 0
        for e in elems:
            es = elem_sets[e]
            if es and es & (es - 1) == 0:
                essential |= es
        if essential:
            covered = 0
            m = essential
            while m:
                b = m & -m
                covered |= sets[b.bit_length() - 1]
                offset += 1
                m ^= b
            full &= ~covered
            if full == 0:
                return offset, 0, []
            sets = [s & full for i, s in enumerate(sets)
                    if not (essential >> i) & 1]
            sets = [s for s in sets if s]
            continue

        return offset, full, sets


def _frac_packing(elems, elem_sets, m, order, qmax=10):
    """Greedy fractional packing: assign each element a weight that is a
    multiple of 1/q (best q in 2..qmax) so every set's total weight <= 1,
    maximising total weight greedily (rarest elements first).
    Returns (total_weight, weights dict element->weight)."""
    best_total = -1.0
    best_cnt = None
    best_q = 1
    for q in range(2, qmax + 1):
        load = [0] * m
        cnt = {}
        saturated = 0
        picks = 0
        changed = True
        while changed:
            changed = False
            for e in order:
                cover = elem_sets[e]
                if cover & saturated:
                    continue
                cnt[e] = cnt.get(e, 0) + 1
                picks += 1
                changed = True
                mm = cover
                while mm:
                    b = mm & -mm
                    i = b.bit_length() - 1
                    load[i] += 1
                    if load[i] >= q:
                        saturated |= b
                    mm ^= b
        total = picks / q
        if total > best_total:
            best_total = total
            best_cnt = cnt
            best_q = q
    weights = {e: c / best_q for e, c in best_cnt.items()}
    return best_total, weights


def _lp_packing(elems, sets):
    """Exact fractional packing LP by dictionary simplex:
    max sum_e y_e s.t. sum_{e in s} y_e <= 1 for each set s, y >= 0.
    Returns (value, y dict, x list) with x the primal fractional cover."""
    n = len(elems)
    m = len(sets)
    eidx = {e: j for j, e in enumerate(elems)}
    D = []
    for s in sets:
        row = [0.0] * (n + 1)
        row[0] = 1.0
        mm = s
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            j = eidx.get(e)
            if j is not None:
                row[j + 1] = -1.0
            mm ^= b
        D.append(row)
    D.append([0.0] + [1.0] * n)
    basic = [n + i for i in range(m)]
    nonbasic = list(range(n))
    for _ in range(10000):
        obj = D[m]
        e_col = -1
        best_c = 1e-11
        for j in range(n):
            c = obj[j + 1]
            if c > best_c:
                best_c = c
                e_col = j
        if e_col < 0:
            break
        l_row = -1
        best_ratio = None
        for i in range(m):
            d = D[i][e_col + 1]
            if d < -1e-12:
                ratio = D[i][0] / -d
                if best_ratio is None or ratio < best_ratio - 1e-12:
                    best_ratio = ratio
                    l_row = i
        if l_row < 0:
            raise ArithmeticError("unbounded LP")
        prow = D[l_row]
        d = prow[e_col + 1]
        inv = 1.0 / d
        new_prow = [-x * inv for x in prow]
        new_prow[e_col + 1] = 0.0
        for i in range(m + 1):
            if i == l_row:
                continue
            row = D[i]
            factor = row[e_col + 1]
            if factor != 0.0:
                D[i] = [a + factor * b for a, b in zip(row, new_prow)]
                D[i][e_col + 1] = factor * inv
        new_prow[e_col + 1] = inv
        D[l_row] = new_prow
        basic[l_row], nonbasic[e_col] = nonbasic[e_col], basic[l_row]
    else:
        raise ArithmeticError("LP did not converge")
    y = {}
    for i in range(m):
        if basic[i] < n and D[i][0] > 0:
            y[elems[basic[i]]] = D[i][0]
    x = [0.0] * m
    obj = D[m]
    for j in range(n):
        var = nonbasic[j]
        if var >= n:
            x[var - n] = max(0.0, -obj[j + 1])
    return D[m][0], y, x


def solve_one(U, raw_sets, effort=1):
    """Exact minimum set cover size, or -1.  `effort` scales the optional
    upper-bound heuristics (lower when many cases share the time budget)."""
    if U == 0:
        return 0
    pre = _preprocess(U, raw_sets)
    if pre is None:
        return -1
    offset, full, sets = pre
    if full == 0:
        return offset

    m = len(sets)
    elem_sets = [0] * U
    for i, s in enumerate(sets):
        mm = s
        while mm:
            b = mm & -mm
            elem_sets[b.bit_length() - 1] |= 1 << i
            mm ^= b
    elems = [e for e in range(U) if (full >> e) & 1]
    pack_order = sorted(elems, key=lambda e: elem_sets[e].bit_count())
    # Static neighbourhood of each element (union of sets covering it).
    neigh = [0] * U
    for e in elems:
        cover = elem_sets[e]
        nb = 0
        while cover:
            b = cover & -cover
            nb |= sets[b.bit_length() - 1]
            cover ^= b
        neigh[e] = nb
    pack_items = [(1 << e, neigh[e]) for e in pack_order]
    max_cover = max(s.bit_count() for s in sets)

    def packing_lb_static(rem, limit):
        blocked = 0
        cnt = 0
        for bit, nb in pack_items:
            if rem & bit and not blocked & bit:
                cnt += 1
                if cnt >= limit:
                    return cnt
                blocked |= nb
        return cnt

    def packing_lb_dynamic(rem, excl, limit):
        blocked = 0
        cnt = 0
        avail = ~excl
        for e in pack_order:
            bit = 1 << e
            if not rem & bit or blocked & bit:
                continue
            cnt += 1
            if cnt >= limit:
                return cnt
            cover = elem_sets[e] & avail
            nb = 0
            while cover:
                b = cover & -cover
                nb |= sets[b.bit_length() - 1]
                cover ^= b
            blocked |= nb & rem
        return cnt

    # ---- upper bound (plain greedy) and cheap lower bounds
    best, chosen = _greedy(sets, full)
    if best > 1:
        best = min(best, _remove_redundant(sets, chosen))
    root_lb = max(packing_lb_static(full, best),
                  ceil(full.bit_count() / max_cover))
    if root_lb >= best:
        return offset + best

    # ---- fractional packing weights (dual feasible)
    weights = [0.0] * U
    total_w = 0.0
    if FLAGS["frac"]:
        total_w, wdict = _frac_packing(elems, elem_sets, m, pack_order)
        for e, w in wdict.items():
            weights[e] = w
        root_lb = max(root_lb, ceil(total_w - 1e-7))
        if root_lb >= best:
            return offset + best

    # ---- stronger upper-bound heuristics when there is a gap
    if effort > 0 and m > 8:
        import random
        rng = random.Random(0xC0FFEE + U * 131 + m)
        order = sorted(range(m), key=lambda i: -sets[i].bit_count())
        for i in order[:12 * effort]:
            c, ch = _greedy(sets, full, first=i, limit=best)
            if c < best:
                c = _remove_redundant(sets, ch)
                if c < best:
                    best = c
                    if best <= root_lb:
                        return offset + best
        for _ in range(40 * effort):
            mult = [0.7 + 0.6 * rng.random() for _ in range(m)]
            c, ch = _greedy(sets, full, mult=mult, limit=best)
            if c < best:
                c = _remove_redundant(sets, ch)
                if c < best:
                    best = c
                    if best <= root_lb:
                        return offset + best

    # ---- optional exact LP weights + rounding
    if FLAGS["lp"] and best - root_lb >= 2 and len(elems) >= 16 and m >= 16:
        try:
            value, ydict, x = _lp_packing(elems, sets)
        except ArithmeticError:
            value, ydict, x = 0.0, {}, None
        if value > total_w:
            # Verify / repair dual feasibility against float error.
            w = [0.0] * U
            for e, v in ydict.items():
                w[e] = max(0.0, v)
            max_load = 0.0
            for s in sets:
                load = 0.0
                mm = s
                while mm:
                    b = mm & -mm
                    load += w[b.bit_length() - 1]
                    mm ^= b
                if load > max_load:
                    max_load = load
            if max_load > 1.0:
                w = [v / max_load for v in w]
                value /= max_load
            weights = w
            total_w = value
            root_lb = max(root_lb, ceil(total_w - 1e-7))
            if root_lb >= best:
                return offset + best
        if x is not None:
            # Threshold rounding + greedy repair.
            for thresh in (0.5, 0.34, 0.25, 0.2):
                rem = full
                ch = 0
                cnt = 0
                for i in range(m):
                    if x[i] >= thresh:
                        rem &= ~sets[i]
                        ch |= 1 << i
                        cnt += 1
                while rem and cnt < best:
                    c, ch2 = _greedy(sets, rem, limit=best - cnt)
                    cnt += c
                    ch |= ch2
                    rem = 0
                if cnt < best:
                    cnt = _remove_redundant(sets, ch)
                    if cnt < best:
                        best = cnt
                        if best <= root_lb:
                            return offset + best

    # ---- branch and bound
    set_weight = []
    for s in sets:
        tw = 0.0
        mm = s
        while mm:
            b = mm & -mm
            tw += weights[b.bit_length() - 1]
            mm ^= b
        set_weight.append(tw)

    memo = {}
    best_box = [best]
    use_memo = FLAGS["memo"]
    packing_mode = FLAGS["packing"]
    mc_mode = FLAGS["mc"]
    early_deg2 = FLAGS["early_deg2"]
    order_mode = FLAGS["order"]
    tie_neigh = FLAGS["tie_neigh"]
    cand_dom = FLAGS["cand_dom"]
    node_frac_depth = FLAGS["node_frac_depth"]
    memo_norm = FLAGS["memo_norm"]
    node_frac_qs = FLAGS["node_frac_qs"]
    node_frac_close = FLAGS["node_frac_close"]
    neigh_pop = [neigh[e].bit_count() for e in range(U)]
    all_sets_mask = (1 << m) - 1

    def weight_of(mask):
        tw = 0.0
        while mask:
            b = mask & -mask
            tw += weights[b.bit_length() - 1]
            mask ^= b
        return tw

    def _frac_bound(rem, excl, limit):
        """Fractional packing bound for the subproblem (q from FLAGS)."""
        avail = ~excl
        covers = [elem_sets[e] & avail for e in pack_order if (rem >> e) & 1]
        best_b = 0.0
        for q in node_frac_qs:
            load = [0] * m
            saturated = 0
            picks = 0
            need = limit * q
            changed = True
            while changed:
                changed = False
                for cover in covers:
                    if cover & saturated:
                        continue
                    picks += 1
                    if picks >= need:
                        return limit
                    changed = True
                    mm = cover
                    while mm:
                        b = mm & -mm
                        i = b.bit_length() - 1
                        load[i] += 1
                        if load[i] >= q:
                            saturated |= b
                        mm ^= b
            if picks / q > best_b:
                best_b = picks / q
        return ceil(best_b - 1e-7)

    def dfs(rem, excl, depth, rem_w):
        global NODES
        NODES += 1
        # Unit propagation + degree scan.
        while True:
            if not rem:
                if depth < best_box[0]:
                    best_box[0] = depth
                return
            if depth + 1 >= best_box[0]:
                return
            if total_w > 0 and depth + ceil(rem_w - 1e-7) >= best_box[0]:
                return
            avail = ~excl
            branch_e = -1
            branch_deg = 10 ** 9
            branch_tie = -1
            forced = -1
            mm = rem
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                mm ^= b
                deg_mask = elem_sets[e] & avail
                deg = deg_mask.bit_count()
                if deg == 0:
                    return
                if deg == 1:
                    forced = deg_mask.bit_length() - 1
                    break
                if deg < branch_deg or (tie_neigh and deg == branch_deg
                                        and neigh_pop[e] > branch_tie):
                    branch_deg = deg
                    branch_e = e
                    branch_tie = neigh_pop[e]
                    if early_deg2 and deg == 2:
                        break
            if forced < 0:
                break
            rem_w -= weight_of(sets[forced] & rem)
            rem &= ~sets[forced]
            excl |= 1 << forced
            depth += 1

        if use_memo:
            if memo_norm:
                useful = 0
                mm = rem
                while mm:
                    b = mm & -mm
                    useful |= elem_sets[b.bit_length() - 1]
                    mm ^= b
                key = (rem, excl & useful)
            else:
                key = (rem, excl)
            prev = memo.get(key)
            if prev is not None and prev <= depth:
                return
            if len(memo) < 4000000:
                memo[key] = depth

        limit = best_box[0] - depth  # need lb < limit to keep searching
        rem_cnt = rem.bit_count()
        # Ceil bound.
        if mc_mode == "static":
            if (rem_cnt + max_cover - 1) // max_cover >= limit:
                return
        else:
            static_lb = (rem_cnt + max_cover - 1) // max_cover
            if static_lb >= limit:
                return
            if mc_mode == "scan" or static_lb >= limit - 1:
                mc = 0
                mm = ~excl & all_sets_mask
                while mm:
                    b = mm & -mm
                    mm ^= b
                    c = (sets[b.bit_length() - 1] & rem).bit_count()
                    if c > mc:
                        mc = c
                        if mc >= rem_cnt:
                            break
                if mc == 0 or (rem_cnt + mc - 1) // mc >= limit:
                    return
        # Packing bound.
        lb_pack = 0
        if packing_mode == "static":
            lb_pack = packing_lb_static(rem, limit)
            if lb_pack >= limit:
                return
        elif packing_mode == "dynamic":
            lb_pack = packing_lb_dynamic(rem, excl, limit)
            if lb_pack >= limit:
                return
        elif packing_mode == "both":
            lb_pack = packing_lb_static(rem, limit)
            if lb_pack >= limit:
                return
            if lb_pack >= limit - 1 and packing_lb_dynamic(rem, excl, limit) >= limit:
                return

        if (node_frac_depth >= 0 and depth <= node_frac_depth
                and lb_pack >= limit - node_frac_close):
            if _frac_bound(rem, excl, limit) >= limit:
                return

        # Branch on the rarest uncovered element.
        cover = elem_sets[branch_e] & ~excl
        branches = []
        mm = cover
        while mm:
            b = mm & -mm
            i = b.bit_length() - 1
            mm ^= b
            cov = sets[i] & rem
            if order_mode == "wcov":
                wcov = weight_of(cov)
                branches.append((-wcov, -cov.bit_count(), i, cov, wcov))
            elif order_mode == "pop":
                branches.append((-cov.bit_count(), 0.0, i, cov, None))
            elif order_mode == "W":
                branches.append((-set_weight[i], -cov.bit_count(), i, cov, None))
            else:  # popW
                branches.append((-cov.bit_count(), -set_weight[i], i, cov, None))
        if cand_dom and len(branches) > 1:
            keep = []
            for idx_a, ba in enumerate(branches):
                cov_a = ba[3]
                dominated = False
                for idx_b, bb in enumerate(branches):
                    if idx_a == idx_b:
                        continue
                    cov_b = bb[3]
                    if cov_a & cov_b == cov_a and (cov_a != cov_b or idx_b < idx_a):
                        dominated = True
                        break
                if not dominated:
                    keep.append(ba)
            branches = keep
        branches.sort()
        prefix_excl = excl
        for _, _, i, cov, wcov in branches:
            if wcov is None:
                wcov = weight_of(cov)
            dfs(rem & ~sets[i], prefix_excl | (1 << i), depth + 1,
                rem_w - wcov)
            prefix_excl |= 1 << i

    dfs(full, 0, 0, total_w)
    return offset + best_box[0]


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    it = iter(data)
    t = int(next(it))
    cases = []
    for _ in range(t):
        try:
            U = int(next(it))
            M = int(next(it))
        except StopIteration:
            break
        sets = []
        for _ in range(M):
            try:
                k = int(next(it))
            except StopIteration:
                k = 0
            mask = 0
            for _ in range(k):
                try:
                    e = int(next(it))
                except StopIteration:
                    break
                if 0 <= e < U:
                    mask |= 1 << e
            sets.append(mask)
        cases.append((U, sets))
    # Scale heuristic effort down when many cases share the budget.
    effort = 1 if len(cases) <= 4 else 0
    out = [str(solve_one(U, sets, effort=effort)) for U, sets in cases]
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
