"""Meet-in-the-middle solver with Pareto frontier pruning."""
from bisect import bisect_right


def _frontier(ws, vs, W, VB):
    mask = (1 << VB) - 1
    lim = (W + 1) << VB
    br = bisect_right
    subs = [0]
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
    return subs


def mitm(ws, vs, W, totalv):
    VB = totalv.bit_length()
    mask = (1 << VB) - 1
    n = len(ws)
    order = sorted(range(n), key=ws.__getitem__, reverse=True)
    rs = [v / w if w else 1e308 for w, v in zip(ws, vs)]
    if max(rs) < min(rs) * 1.5:
        # Uniform density: contiguous halves by weight keep both
        # frontiers small (heavy half is cut by capacity early).
        h = n // 2
        Aw = [ws[i] for i in order[:h]]
        Av = [vs[i] for i in order[:h]]
        Bw = [ws[i] for i in order[h:]]
        Bv = [vs[i] for i in order[h:]]
    else:
        Aw = [ws[i] for i in order[0::2]]
        Av = [vs[i] for i in order[0::2]]
        Bw = [ws[i] for i in order[1::2]]
        Bv = [vs[i] for i in order[1::2]]
    B = _frontier(Bw, Bv, W, VB)
    bw = [s >> VB for s in B]
    bv = [s & mask for s in B]
    A = _frontier(Aw, Av, W, VB)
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


def _estf(ws, capb, valb):
    estF = min(1 << (len(ws) // 2), capb, valb)
    prod = 1
    from collections import Counter
    for c in Counter(ws).values():
        prod *= c + 1
        if prod >= estF:
            return estF
    return prod


def solve_small_wide(ws, vs, W, sumv, sumw0):
    # Small n (<24) with W > 1024: MITM when the frontier estimate
    # beats SWAR, else SWAR cap/val by limb cost. Kept in this module:
    # splitting it into its own module measured slower on wide->MITM
    # classes (extra import machinery outweighed the compile saving
    # on dispatch classes; see REPORT-V8-COMPILE).
    from swar import swar_cap
    n0 = len(ws)
    Bw = sumv.bit_length() + 1
    limbsW = ((W + 1) * Bw + 29) // 30
    Bv = (W + 1 + max(ws)).bit_length() + 1
    limbsV = ((sumv + 1) * Bv + 29) // 30
    costW = n0 * limbsW
    costV = n0 * limbsV
    swar_est = n0 * (0.2 + min(limbsW, limbsV) * 0.02)
    if n0 * _estf(ws, W + 1, sumv + 1) * 0.04 < swar_est:
        return mitm(ws, vs, W, sumv)
    if costW <= costV:
        ub = sumv
        if limbsW > 2000:
            from core import _density_sorted, _lp_ub_sorted
            items = _density_sorted(ws, vs)
            ub = _lp_ub_sorted([w for w, v in items],
                               [v for w, v in items], W)
        return swar_cap(ws, vs, W, ub)
    from swarval import swar_val
    return swar_val(ws, vs, W, sumv, sumw0)
