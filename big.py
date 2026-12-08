"""Entry for large cases (n >= 24): filter/reduce, then core solve.

Split out of solver.py (v7) so large inputs that filter or reduce
down to a trivial case (all-fit, tiny remainder) skip compiling
the core module entirely.
"""
from swar import swar_cap


def solve_big(ws, vs, W, sumw0):
    base = 0
    n0 = len(ws)
    reduce_eligible = W <= 10000 and n0 > 40 and (n0 > 2 * W or W <= 200)
    reduced = False
    if (not reduce_eligible and n0 <= 2000
            and max(ws) <= W and min(ws) > 0 and min(vs) > 0):
        fws, fvs = ws, vs
    elif reduce_eligible and max(ws) <= W:
        from reduce import _reduce
        base, fws, fvs = _reduce(ws, vs, W)
        reduced = True
    else:
        fws = []
        fvs = []
        fwa = fws.append
        fva = fvs.append
        for w, v in zip(ws, vs):
            if v > 0 and w <= W:
                if w == 0:
                    base += v
                else:
                    fwa(w)
                    fva(v)
    if not fws:
        return base
    if fws is ws:
        sumw = sumw0
        sumv = sum(fvs)
    else:
        sumw = sum(fws)
        sumv = sum(fvs)
    if sumw <= W:
        return base + sumv
    n = len(fws)
    if not reduced and W <= 10000 and n > 40 and (n > 2 * W or W <= 200):
        from reduce import _reduce
        base2, fws, fvs = _reduce(fws, fvs, W)
        base += base2
        if not fws:
            return base
        sumw = sum(fws)
        sumv = sum(fvs)
        if sumw <= W:
            return base + sumv
        n = len(fws)
    if n >= 24:
        from core import _fix_core, _solve_core
        fixed_v, cap0, cws, cvs, lb_core = _fix_core(fws, fvs, W)
        if cap0 is None:
            return base + fixed_v
        return base + fixed_v + _solve_core(cws, cvs, cap0, lb_core)
    if W <= 1024:
        if sumv * 4 < W:
            from swarval import swar_val
            return base + swar_val(fws, fvs, W, sumv, sumw)
        return base + swar_cap(fws, fvs, W, sumv)
    from mitm import solve_small_wide
    return base + solve_small_wide(fws, fvs, W, sumv, sumw)
