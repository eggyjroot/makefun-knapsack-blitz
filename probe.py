"""Probing fixing for large cores.

Split out of heavy.py (v7); core.py imports it only after its
replicated probe gate passes, so other classes skip this code.
"""
from bisect import bisect_right


def probe_fix(items, pw, pv, b, n, W, LB, UB, ls_ran,
              fixed_w, cap0, cws, cvs, npre, lp_ub):
    # Probing fixing: exact LP bounds with a core item forced out/in.
    # Safe with the caller's lb_core wrapper (answer = max(LB, fixed+core)).
    cn = len(cws)
    ub_c = lp_ub(cws, cvs, cap0)
    limbs_w = ((cap0 + 1) * (ub_c.bit_length() + 1) + 29) // 30
    if cn * limbs_w <= 120000 or not (ls_ran or (UB - LB) * 20 <= UB):
        return fixed_w, cap0, cws, cvs, 0
    # Reconstruct core indices by subsequence match (pre within
    # items[:b], post within items[b+1:]); identical twins are
    # interchangeable for the probing bounds.
    core_idx = []
    j = 0
    for i in range(b):
        if j < npre and items[i][0] == cws[j] and items[i][1] == cvs[j]:
            core_idx.append(i)
            j += 1
    core_idx.append(b)
    j = npre + 1
    for i in range(b + 1, n):
        if j < cn and items[i][0] == cws[j] and items[i][1] == cvs[j]:
            core_idx.append(i)
            j += 1
    new_idx = []
    add_w = 0
    add_v = 0
    for i in core_idx:
        if i < b:
            wi, vi = items[i]
            j = bisect_right(pw, W + wi) - 1
            bound = pv[j] - vi
            r = W - (pw[j] - wi)
            if j < n and r > 0:
                w2, v2 = items[j]
                bound += (r * v2) // w2
            if bound <= LB:
                add_w += wi
                add_v += vi
            else:
                new_idx.append(i)
        elif i > b:
            wi, vi = items[i]
            cap = W - wi
            k = bisect_right(pw, cap) - 1
            bound = pv[k] + vi
            r = cap - pw[k]
            if k < n and r > 0:
                w2, v2 = items[k]
                bound += (r * v2) // w2
            if bound > LB:
                new_idx.append(i)
        else:
            new_idx.append(i)
    if len(new_idx) < cn:
        fixed_w += add_w
        cap0 = W - fixed_w
        cws = [items[i][0] for i in new_idx]
        cvs = [items[i][1] for i in new_idx]
        return fixed_w, cap0, cws, cvs, add_v
    return fixed_w, cap0, cws, cvs, 0
