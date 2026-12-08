"""Sparse-case reduction: keep only the best items per weight.

Split out of heavy.py (v7) so sparse W-small tests compile only
the reduction code, not the bundling/probing helpers.
"""


def _reduce(ws, vs, W):
    from heapq import heapreplace, heapify
    if W > 512:
        # Dict buckets avoid allocating W+1 lists when W is large
        # but few weights actually occur (measured 1.4x on sparse
        # W=10000; list buckets win at W<=512).
        buckets = {}
        base = 0
        for w, v in zip(ws, vs):
            if w == 0:
                base += v
                continue
            if w > W:
                continue
            e = buckets.get(w)
            if e is None:
                buckets[w] = (W // w, [v])
                continue
            k, b = e
            if len(b) < k:
                b.append(v)
                if len(b) == k:
                    heapify(b)
            elif v > b[0]:
                heapreplace(b, v)
        ows = []
        ovs = []
        for w, (k, b) in buckets.items():
            ows += [w] * len(b)
            ovs += b
        return base, ows, ovs
    buckets = [[] for _ in range(W + 1)]
    thr = [0] * (W + 1)
    ks = [0] * (W + 1)
    seen = []
    base = 0
    for w, v in zip(ws, vs):
        if w == 0:
            base += v
            continue
        if w > W or v <= thr[w]:
            continue
        b = buckets[w]
        lb = len(b)
        if lb == 0:
            k = W // w
            ks[w] = k
            seen.append(w)
        if lb < ks[w]:
            b.append(v)
            if lb + 1 == ks[w]:
                heapify(b)
                thr[w] = b[0]
        else:
            heapreplace(b, v)
            thr[w] = b[0]
    ows = []
    ovs = []
    for w in seen:
        b = buckets[w]
        ows += [w] * len(b)
        ovs += b
    return base, ows, ovs
