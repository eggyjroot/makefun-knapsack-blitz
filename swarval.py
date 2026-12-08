"""SWAR packed-field DP solver (value variant, imported lazily)."""

_val_cache = {}


def swar_val(ws, vs, W, totalv, sumw):
    INF = W + 1
    B = (INF + max(ws)).bit_length() + 1
    ckey = (W, totalv, B)
    c = _val_cache.get(ckey)
    if c is None:
        lanes = totalv + 1
        rep = (1 << (lanes * B)) // ((1 << B) - 1)
        c = (rep, rep << (B - 1), (1 << (lanes * B)) - 1, {})
        if len(_val_cache) < 4096:
            _val_cache[ckey] = c
    rep, H, keep, ecache = c
    eget = ecache.get
    Bm1 = B - 1
    dp = INF * rep - INF
    if len(ws) >= 24 or ((totalv + 1) * B + 29) // 30 >= 200:
        for w, v in zip(ws, vs):
            key = (w << 64) | v if v < 18446744073709551616 else (w, v)
            ent = eget(key)
            if ent is None:
                sh = v * B
                below = INF * ((1 << sh) - 1) // ((1 << B) - 1) if v else 0
                ent = (sh, w * rep, below)
                ecache[key] = ent
            sh, wb, below = ent
            cand = ((dp << sh) + wb) | below
            m = ((dp | H) - cand) & H
            dp = dp ^ ((dp ^ cand) & (m - (m >> Bm1)))
    else:
        for w, v in zip(ws, vs):
            key = (w << 64) | v if v < 18446744073709551616 else (w, v)
            ent = eget(key)
            if ent is None:
                sh = v * B
                below = INF * ((1 << sh) - 1) // ((1 << B) - 1) if v else 0
                ent = (sh, w * rep, below)
                ecache[key] = ent
            sh, wb, below = ent
            cand = ((dp << sh) + wb) | below
            d = (dp | H) - cand
            m = d & H
            m -= m >> Bm1
            dp = (dp ^ ((dp ^ cand) & m)) & keep
    Wc = W if W < sumw else sumw
    t = (dp | H) - (Wc + 1) * rep
    good = (~t) & H
    bl = good.bit_length()
    return (bl - B) // B if bl else 0
