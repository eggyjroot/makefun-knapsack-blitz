"""SWAR packed-field DP solver (capacity variant)."""

_cap_cache = {}


def swar_cap(ws, vs, W, ub):
    B = ub.bit_length() + 1
    c = _cap_cache.get((W, B))
    if c is None:
        lanes = W + 1
        rep = (1 << (lanes * B)) // ((1 << B) - 1)
        c = (rep, rep << (B - 1), (1 << (lanes * B)) - 1, {})
        if len(_cap_cache) < 4096:
            _cap_cache[(W, B)] = c
    if len(ws) >= 24 or ((W + 1) * B + 29) // 30 >= 200:
        # 10-op select loop lives in swarb10.py, compiled only on
        # large-core processes (measured 1.07-1.13x there, slower
        # on small cases).
        from swarb10 import swar_cap10
        return swar_cap10(ws, vs, W, c)
    rep, H, keep, acache = c
    get = acache.get
    Bm1 = B - 1
    dp = 0
    for w, v in zip(ws, vs):
        key = (w << 64) | v if v < 18446744073709551616 else (w, v)
        ent = get(key)
        if ent is None:
            sh = w * B
            ent = (sh, (v * rep) & (keep ^ ((1 << sh) - 1)))
            acache[key] = ent
        sh, add = ent
        cand = (dp << sh) + add
        d = (dp | H) - cand
        m = d & H
        m -= m >> Bm1
        dp = (cand ^ ((dp ^ cand) & m)) & keep
    return (dp >> (W * B)) & ((1 << B) - 1)
