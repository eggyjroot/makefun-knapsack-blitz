"""10-op SWAR select loop for large cores (v8).

Compiled only when swar_cap's gate passes (items >= 24 or limbs
>= 200): the select mask is zero above the kept lanes, so no
final masking is needed and each item costs 10 big-int ops
instead of 11. Shares the (W, B) cache entry with swar.py; the
per-item addend format is identical.
"""


def swar_cap10(ws, vs, W, c):
    rep, H, keep, acache = c
    get = acache.get
    Bm1 = (keep.bit_length() // (W + 1)) - 1
    dp = 0
    for w, v in zip(ws, vs):
        key = (w << 64) | v if v < 18446744073709551616 else (w, v)
        ent = get(key)
        if ent is None:
            sh = w * (Bm1 + 1)
            ent = (sh, (v * rep) & (keep ^ ((1 << sh) - 1)))
            acache[key] = ent
        sh, add = ent
        cand = (dp << sh) + add
        m = (cand + H - dp) & H
        dp = dp ^ ((dp ^ cand) & (m - (m >> Bm1)))
    return (dp >> (W * (Bm1 + 1))) & ((1 << (Bm1 + 1)) - 1)
