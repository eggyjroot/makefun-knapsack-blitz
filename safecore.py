"""Exact fallback for cores whose SWAR packed DP would allocate
(cap0+1)*B or (sumv+1)*B bits beyond the safe limb budget.
Imported lazily by core._solve_core only on such cores, so normal
test processes never compile it.

Strategy: branch-and-bound over the density-sorted core with an
LP (fractional-fill) bound via prefix sums + bisect and greedy
prefix completion per node. If the node budget is exhausted, a
size-guarded meet-in-the-middle frontier attempt runs; if that
also aborts, B&B resumes its stack to completion. Memory is
O(cn + frontier cap); no allocation scales with cap0 or sumv,
so the MemoryError class of g03 case2 cannot recur here.
"""
from bisect import bisect_right

_NODE_BUDGET = 1500000
_FRONTIER_CAP = 600000
# Cumulative frontier-element budget for the MITM attempt: bounds
# its burn to seconds on wide cores (uncapped, a 7.5k-item half
# with a ~600k frontier took ~300 s before aborting); on abort
# the B&B stack resumes to exact completion.
_FRONTIER_WORK = 20000000


def _prep(ws, vs, W):
    base = 0
    nws = []
    nvs = []
    for w, v in zip(ws, vs):
        if v <= 0 or w > W:
            continue
        if w == 0:
            base += v
        else:
            nws.append(w)
            nvs.append(v)
    # LP bound validity needs exact density-desc order; the core
    # arrives density-sorted, verify adjacently and resort if not.
    ok = True
    for i in range(1, len(nws)):
        if nvs[i - 1] * nws[i] < nvs[i] * nws[i - 1]:
            ok = False
            break
    if not ok:
        from fractions import Fraction
        items = sorted(zip(nws, nvs),
                       key=lambda it: Fraction(it[1], it[0]),
                       reverse=True)
        nws = [w for w, v in items]
        nvs = [v for w, v in items]
    return base, nws, nvs


def _frontier_g(ws, vs, W, VB):
    mask = (1 << VB) - 1
    lim = (W + 1) << VB
    br = bisect_right
    subs = [0]
    work = 0
    for w, v in zip(ws, vs):
        d = (w << VB) | v
        subs += [s + d for s in subs]
        subs.sort()
        i = br(subs, lim - 1)
        if i < len(subs):
            del subs[i:]
        out = []
        oa = out.append
        bestv = -1
        for s in subs:
            v = s & mask
            if v > bestv:
                bestv = v
                oa(s)
        subs = out
        work += len(subs)
        if len(subs) > _FRONTIER_CAP or work > _FRONTIER_WORK:
            return None
    return subs


def _mitm_g(ws, vs, W, totalv):
    if totalv <= 0:
        return 0
    VB = totalv.bit_length()
    mask = (1 << VB) - 1
    order = sorted(range(len(ws)), key=ws.__getitem__, reverse=True)
    Aw = [ws[i] for i in order[0::2]]
    Av = [vs[i] for i in order[0::2]]
    Bw = [ws[i] for i in order[1::2]]
    Bv = [vs[i] for i in order[1::2]]
    B = _frontier_g(Bw, Bv, W, VB)
    if B is None:
        return None
    bw = [s >> VB for s in B]
    bv = [s & mask for s in B]
    A = _frontier_g(Aw, Av, W, VB)
    if A is None:
        return None
    best = 0
    j = len(bw) - 1
    for s in A:
        rem = W - (s >> VB)
        while bw[j] > rem:
            j -= 1
        cand = (s & mask) + bv[j]
        if cand > best:
            best = cand
    return best


def solve_safe(cws, cvs, cap0, lb_core):
    base, ws, vs = _prep(cws, cvs, cap0)
    cn = len(ws)
    if cn == 0:
        return base if base >= lb_core else lb_core
    if sum(ws) <= cap0:
        r = base + sum(vs)
        return r if r >= lb_core else lb_core
    cpw = [0] * (cn + 1)
    cpv = [0] * (cn + 1)
    for i in range(cn):
        cpw[i + 1] = cpw[i] + ws[i]
        cpv[i + 1] = cpv[i] + vs[i]
    # Root greedy (skip-scan) as an achievable reduced-space bound.
    best = lb_core - base
    cw = 0
    cv = 0
    for w, v in zip(ws, vs):
        if cw + w <= cap0:
            cw += w
            cv += v
    if cv > best:
        best = cv
    if best < 0:
        best = 0
    br = bisect_right
    stack = [(0, 0, 0)]
    nodes = 0
    budget = _NODE_BUDGET
    while True:
        while stack:
            i, cw, cv = stack.pop()
            nodes += 1
            if nodes > budget:
                break
            rem = cap0 - cw
            m = br(cpw, cpw[i] + rem, i + 1, cn + 1) - 1
            gv = cv + (cpv[m] - cpv[i])
            if gv > best:
                best = gv
            if m >= cn:
                continue
            if gv + ((rem - (cpw[m] - cpw[i])) * vs[m]) // ws[m] <= best:
                continue
            w = ws[i]
            if w > rem:
                stack.append((i + 1, cw, cv))
                continue
            stack.append((i + 1, cw, cv))
            stack.append((i + 1, cw + w, cv + vs[i]))
        if not stack:
            break
        # Node budget exhausted: guarded MITM attempt, then resume.
        r = _mitm_g(ws, vs, cap0, cpv[cn])
        if r is not None:
            if r > best:
                best = r
            break
        budget = 1 << 62
    r = base + best
    return r if r >= lb_core else lb_core
