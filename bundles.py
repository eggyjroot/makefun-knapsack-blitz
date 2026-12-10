

def _bundles(ws, vs, W):
                                                                             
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
