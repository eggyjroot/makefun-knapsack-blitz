"""Lazy helpers for safecore (imported only when needed)."""
from bisect import bisect_right

from safecore import _SegMin, _prefix

_NODE_BUDGET = 1500000

_FRONTIER_CAP = 600000
_FRONTIER_WORK = 20000000


def _pair_swap(ws, vs, cap0, taken, cap, val, rounds=6):
    cn = len(ws)
    for _ in range(rounds):
        ins = [i for i in range(cn) if taken[i]]
        outs = [i for i in range(cn) if not taken[i]]
        if len(ins) < 1 or len(outs) < 1:
            break
        pin = []
        for a in range(len(ins)):
            ia = ins[a]
            wa = ws[ia]
            va = vs[ia]
            for b in range(a + 1, len(ins)):
                ib = ins[b]
                pin.append((wa + ws[ib], va + vs[ib], (ia, ib)))
        pin.sort()
        seg = _SegMin(pin)
        seg1 = _SegMin(sorted((ws[i], vs[i], (i,)) for i in ins))
        best = None
        for a in range(len(outs)):
            oa = outs[a]
            wa = ws[oa]
            va = vs[oa]
            for b in range(a + 1, len(outs)):
                ob = outs[b]
                wo = wa + ws[ob]
                vo = va + vs[ob]
                lo = wo - cap
                if lo < 0:
                    lo = 0
                p = seg.query(lo, wo - 1)
                if p >= 0:
                    gain = vo - seg.vs_[p]
                    if gain > 0 and (best is None or gain > best[0]):
                        best = (gain, (oa, ob), seg.idx[p])
                p = seg1.query(lo, wo - 1)
                if p >= 0:
                    gain = vo - seg1.vs_[p]
                    if gain > 0 and (best is None or gain > best[0]):
                        best = (gain, (oa, ob), seg1.idx[p])
        for o in outs:
            wo = ws[o]
            vo = vs[o]
            lo = wo - cap
            if lo < 0:
                lo = 0
            p = seg.query(lo, wo - 1)
            if p >= 0:
                gain = vo - seg.vs_[p]
                if gain > 0 and (best is None or gain > best[0]):
                    best = (gain, (o,), seg.idx[p])
        if best is None:
            break
        _, oo, ii = best
        for i in ii:
            taken[i] = 0
            cap += ws[i]
            val -= vs[i]
        for o in oo:
            taken[o] = 1
            cap -= ws[o]
            val += vs[o]
        for t in range(cn):
            if not taken[t] and ws[t] <= cap:
                cap -= ws[t]
                val += vs[t]
                taken[t] = 1
    return taken, cap, val


def _eject(ws, vs, cap0, taken, cap, val, budget=240):
    cn = len(ws)
    order_in = [i for i in range(cn - 1, -1, -1) if taken[i]]
    tried = 0
    for i in order_in:
        if tried >= budget:
            break
        if not taken[i]:
            continue
        tried += 1
        saved = (bytes(taken), cap, val)
        taken[i] = 0
        cap += ws[i]
        val -= vs[i]
        for t in range(cn):
            if not taken[t] and ws[t] <= cap:
                cap -= ws[t]
                val += vs[t]
                taken[t] = 1
        taken, cap, val = _swap11(ws, vs, cap0, taken, cap, val, rounds=6)
        if val <= saved[2]:
            taken = bytearray(saved[0])
            cap, val = saved[1], saved[2]
    return taken, cap, val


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



def _fill_excl(ws, vs, cpw, cpv, lo, hi, mb, cap, cn):
    """LP fill over undecided [0,lo)+(hi,cn) excluding item mb."""
    br = bisect_right
    if mb > hi:
        segs = ((0, lo), (hi + 1, mb), (mb + 1, cn))
    elif mb < lo:
        segs = ((0, mb), (mb + 1, lo), (hi + 1, cn))
    else:
        segs = ((0, lo), (hi + 1, cn))
    val = 0
    for a, b in segs:
        if a >= b:
            continue
        segw = cpw[b] - cpw[a]
        if segw <= cap:
            val += cpv[b] - cpv[a]
            cap -= segw
        else:
            m = br(cpw, cpw[a] + cap, a + 1, b + 1) - 1
            val += cpv[m] - cpv[a]
            val += ((cap - (cpw[m] - cpw[a])) * vs[m]) // ws[m]
            return val
    return val


def _u2_bound(ws, vs, cpw, cpv, lo, hi, rem, cn, mb, int_add):
    """U2 bound: max(LP fill without break item, LP fill with it).
    Node optimum is the max of the two branch optima, each bounded
    by its LP fill, so the max of the fills bounds the node."""
    ub_skip = _fill_excl(ws, vs, cpw, cpv, lo, hi, mb, rem, cn)
    if ws[mb] > rem:
        return ub_skip
    ub_take = vs[mb] + _fill_excl(ws, vs, cpw, cpv, lo, hi, mb,
                                  rem - ws[mb], cn)
    return ub_skip if ub_skip > ub_take else ub_take



def _fill_ub(ws, vs, cpw, cpv, lo, hi, rem, cn):
    """LP bound + greedy integer fill over undecided items
    [0,lo) + (hi,cn) with capacity rem. Returns (ub_add, int_add,
    break_item) where break_item is the fractional fill item index
    (cn if fill completes)."""
    br = bisect_right
    if cpw[lo] <= rem:
        rem2 = rem - cpw[lo]
        m = br(cpw, cpw[hi + 1] + rem2, hi + 2, cn + 1) - 1
        int_add = cpv[lo] + cpv[m] - cpv[hi + 1]
        if m >= cn:
            return int_add, int_add, cn
        ub = int_add + ((rem2 - (cpw[m] - cpw[hi + 1])) * vs[m]) // ws[m]
        return ub, int_add, m
    m = br(cpw, rem, 1, lo + 1) - 1
    int_add = cpv[m]
    if m >= lo:
        return int_add, int_add, cn
    ub = int_add + ((rem - cpw[m]) * vs[m]) // ws[m]
    return ub, int_add, m




def _bnb(ws, vs, cap0, best, budget=_NODE_BUDGET, stack=None,
         use_u2=True, use_probe=True, use_rc=True):
    """Core B&B with edge probing: decided set is a contiguous
    interval [lo,hi] around the break item. At each node, edge
    items (lo-1, hi+1) are probed: if forcing one in/out cannot
    beat best, it is fixed and the interval shrinks. Branching
    expands the interval on the side where the LP fill breaks.
    Returns (best, stack) with stack None when finished."""
    cn = len(ws)
    cpw, cpv = _prefix(ws, vs)
    br = bisect_right
    b = br(cpw, cap0, 1, cn + 1) - 1
    if b >= cn:
        return (cpv[cn] if cpv[cn] >= best else best), None
    if use_u2:
        from safecore2 import _u2_bound
    if stack is None:
        stack = [(b, b - 1, 0, 0, 0)]
    nodes = 0
    while True:
        while stack:
            lo, hi, cw, cv, cd = stack.pop()
            nodes += 1
            if nodes > budget:
                stack.append((lo, hi, cw, cv, cd))
                return best, stack
            # node processing: fill + U2 bound + rc edge fixing
            while True:
                rem = cap0 - cw
                # inline _fill_ub
                if cpw[lo] <= rem:
                    rem2 = rem - cpw[lo]
                    mb = br(cpw, cpw[hi + 1] + rem2, hi + 2, cn + 1) - 1
                    int_add = cpv[lo] + cpv[mb] - cpv[hi + 1]
                    if mb >= cn:
                        ub_add = int_add
                    else:
                        ub_add = int_add + (
                            (rem2 - (cpw[mb] - cpw[hi + 1]))
                            * vs[mb]) // ws[mb]
                else:
                    mb = br(cpw, rem, 1, lo + 1) - 1
                    int_add = cpv[mb]
                    if mb >= lo:
                        ub_add = int_add
                        mb = cn
                    else:
                        ub_add = int_add + (
                            (rem - cpw[mb]) * vs[mb]) // ws[mb]
                if cv + int_add > best:
                    best = cv + int_add
                if cv + ub_add <= best or mb >= cn:
                    break
                # U2 bound: max(skip-break fill, take-break fill);
                # prune only: rc fixing below must use the LP gap
                lp_ub_add = ub_add
                if use_u2 and cv + ub_add - best <= vs[mb]:
                    u2 = _u2_bound(ws, vs, cpw, cpv, lo, hi, rem, cn, mb,
                                   int_add)
                    if u2 < ub_add:
                        ub_add = u2
                        if cv + ub_add <= best:
                            break
                gap = cv + lp_ub_add - best
                wm = ws[mb]
                vm = vs[mb]
                gapn = gap * wm
                fixed = False
                # batch-fix edge items by reduced cost vs break density
                while use_rc:
                    progress = False
                    if hi + 1 < cn:
                        i = hi + 1
                        if i < mb:
                            if vs[i] * wm - ws[i] * vm > gapn:
                                cw += ws[i]
                                cv += vs[i]
                                cd += 1
                                hi += 1
                                progress = True
                        else:
                            if ws[i] * vm - vs[i] * wm > gapn:
                                hi += 1
                                progress = True
                    if lo - 1 >= 0:
                        i = lo - 1
                        if i < mb:
                            if vs[i] * wm - ws[i] * vm > gapn:
                                cw += ws[i]
                                cv += vs[i]
                                cd += 1
                                lo -= 1
                                progress = True
                        else:
                            if ws[i] * vm - vs[i] * wm > gapn:
                                lo -= 1
                                progress = True
                    if not progress:
                        break
                    fixed = True
                if not fixed:
                    break
            if cv + ub_add <= best:
                continue
            if lo == 0 and hi == cn - 1:
                if cv > best:
                    best = cv
                continue
            rem = cap0 - cw
            if not use_probe:
                if mb > hi and hi + 1 < cn:
                    i = hi + 1
                    stack.append((lo, hi + 1, cw, cv, cd))
                    if ws[i] <= rem:
                        stack.append((lo, hi + 1, cw + ws[i],
                                      cv + vs[i], cd + 1))
                elif lo - 1 >= 0:
                    i = lo - 1
                    stack.append((lo - 1, hi, cw, cv, cd))
                    if ws[i] <= rem:
                        stack.append((lo - 1, hi, cw + ws[i],
                                      cv + vs[i], cd + 1))
                elif hi + 1 < cn:
                    i = hi + 1
                    stack.append((lo, hi + 1, cw, cv, cd))
                    if ws[i] <= rem:
                        stack.append((lo, hi + 1, cw + ws[i],
                                      cv + vs[i], cd + 1))
                continue
            # exact edge probing + strong branching between edges
            cand = []
            if hi + 1 < cn:
                i = hi + 1
                ub_out, _, _ = _fill_ub(ws, vs, cpw, cpv, lo, hi + 1,
                                        rem, cn)
                b_out = cv + ub_out
                if ws[i] <= rem:
                    ub_in, _, _ = _fill_ub(ws, vs, cpw, cpv, lo, hi + 1,
                                           rem - ws[i], cn)
                    b_in = cv + vs[i] + ub_in
                else:
                    b_in = -1
                cand.append((i, b_in, b_out))
            if lo - 1 >= 0:
                i = lo - 1
                ub_out, _, _ = _fill_ub(ws, vs, cpw, cpv, lo - 1, hi,
                                        rem, cn)
                b_out = cv + ub_out
                if ws[i] <= rem:
                    ub_in, _, _ = _fill_ub(ws, vs, cpw, cpv, lo - 1, hi,
                                           rem - ws[i], cn)
                    b_in = cv + vs[i] + ub_in
                else:
                    b_in = -1
                cand.append((i, b_in, b_out))
            # apply exact fixes if any
            refixed = False
            for i, b_in, b_out in cand:
                if b_in <= best:
                    # fix out
                    if i == hi + 1:
                        hi += 1
                    else:
                        lo -= 1
                    refixed = True
                    break
                if b_out <= best and ws[i] <= rem:
                    # fix in
                    cw += ws[i]
                    cv += vs[i]
                    cd += 1
                    if i == hi + 1:
                        hi += 1
                    else:
                        lo -= 1
                    refixed = True
                    break
            if refixed:
                stack.append((lo, hi, cw, cv, cd))
                continue
            # strong branch: maximize min bound drop
            ub_tot = cv + ub_add
            best_i = cand[0][0]
            best_score = None
            for i, b_in, b_out in cand:
                drop_in = ub_tot - b_in if b_in >= 0 else ub_tot
                drop_out = ub_tot - b_out
                score = drop_in if drop_in < drop_out else drop_out
                if best_score is None or score > best_score:
                    best_score = score
                    best_i = i
            i = best_i
            if i == hi + 1:
                stack.append((lo, hi + 1, cw, cv, cd))
                if ws[i] <= rem:
                    stack.append((lo, hi + 1, cw + ws[i], cv + vs[i],
                                  cd + 1))
            else:
                stack.append((lo - 1, hi, cw, cv, cd))
                if ws[i] <= rem:
                    stack.append((lo - 1, hi, cw + ws[i], cv + vs[i],
                                  cd + 1))
        if not stack:
            break
        from safecore2 import _mitm_g
        r = _mitm_g(ws, vs, cap0, cpv[cn])
        if r is not None:
            if r > best:
                best = r
            break
        budget = 1 << 62
    return best, None


