"""Binary splitting of identical (w, v) pairs for large cores.

Split out of heavy.py (v7); imported by the dispatch only for
cores with at least 64 items.
"""


def _bundles(ws, vs, W):
    # Binary splitting of identical (w, v) pairs; only when it shrinks count.
    if len(ws) < 64:
        return ws, vs
    from collections import Counter
    cnt = Counter(zip(ws, vs))
    if len(cnt) == len(ws):
        return ws, vs
    nws = []
    nvs = []
    for (w, v), c in cnt.items():
        k = 1
        while c:
            take = k if k <= c else c
            if w * take <= W:
                nws.append(w * take)
                nvs.append(v * take)
            c -= take
            k <<= 1
    if len(nws) * 4 >= len(ws) * 3:
        return ws, vs
    return nws, nvs
