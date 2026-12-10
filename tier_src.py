_SRC = {
'val': '''
_vc = {}
def f(ws, vs, W, totalv, sumw):
    INF = W + 1
    B = (INF + max(ws)).bit_length() + 1
    ck = (W, totalv, B)
    c = _vc.get(ck)
    if c is None:
        lanes = totalv + 1
        rep = (1 << (lanes * B)) // ((1 << B) - 1)
        c = (rep, rep << (B - 1), (1 << (lanes * B)) - 1, {})
        if len(_vc) < 4096:
            _vc[ck] = c
    rep, H, keep, ec = c
    eget = ec.get
    Bm1 = B - 1
    dp = INF * rep - INF
    for w, v in zip(ws, vs):
        key = (w << 64) | v if v < 18446744073709551616 else (w, v)
        ent = eget(key)
        if ent is None:
            sh = v * B
            below = INF * ((1 << sh) - 1) // ((1 << B) - 1) if v else 0
            ent = (sh, w * rep, below)
            ec[key] = ent
        sh, wb, below = ent
        cand = ((dp << sh) + wb) | below
        m = ((dp | H) - cand) & H
        dp = dp ^ ((dp ^ cand) & (m - (m >> Bm1)))
    Wc = W if W < sumw else sumw
    t = (dp | H) - (Wc + 1) * rep
    good = (~t) & H
    bl = good.bit_length()
    return (bl - B) // B if bl else 0
''',
'smallW': '''
def f(ws, vs, W, sumv, cap):
    if len(ws) > 400:
        from heapq import heapify, heapreplace
        buckets = [[] for _ in range(W + 1)]
        thr = [0] * (W + 1)
        ks = [0] * (W + 1)
        seen = []
        for w, v in zip(ws, vs):
            if v <= thr[w]:
                continue
            b = buckets[w]
            lb_ = len(b)
            if lb_ == 0:
                ks[w] = W // w
                seen.append(w)
            if lb_ < ks[w]:
                b.append(v)
                if lb_ + 1 == ks[w]:
                    heapify(b)
                    thr[w] = b[0]
            else:
                heapreplace(b, v)
                thr[w] = b[0]
        bws = []
        bvs = []
        for w in seen:
            b = buckets[w]
            bws += [w] * len(b)
            bvs += b
        return cap(bws, bvs, W, sum(bvs))
    return cap(ws, vs, W, sumv)
''',
'subset': '''
def f(ws, W):
    bits = 1
    mask = (1 << (W + 1)) - 1
    for w in ws:
        bits = (bits | (bits << w)) & mask
    return bits.bit_length() - 1
''',
'mitm': '''
from _bisect import bisect_right as _br
def _frontier(ws, vs, W, VB):
    mask = (1 << VB) - 1
    lim = (W + 1) << VB
    subs = [0]
    for w, v in zip(ws, vs):
        d = (w << VB) | v
        subs += [s + d for s in subs]
        subs.sort()
        lo = _br(subs, lim - 1)
        if lo < len(subs):
            del subs[lo:]
        mx = -1
        subs = [x for x in subs if (v2 := x & mask) > mx and (mx := v2) is not None]
    return subs
def f(ws, vs, W, totalv):
    VB = totalv.bit_length()
    mask = (1 << VB) - 1
    n = len(ws)
    order = sorted(range(n), key=ws.__getitem__, reverse=True)
    rs = [v / w if w else 1e308 for w, v in zip(ws, vs)]
    if max(rs) < min(rs) * 1.5:
        ia = order[:n // 2]
        ib = order[n // 2:]
    else:
        ia = order[0::2]
        ib = order[1::2]
    B = _frontier([ws[i] for i in ib], [vs[i] for i in ib], W, VB)
    A = _frontier([ws[i] for i in ia], [vs[i] for i in ia], W, VB)
    best = 0
    j = len(B) - 1
    for x in A:
        lim = (W - (x >> VB) + 1) << VB
        while B[j] >= lim:
            j -= 1
        c = (x & mask) + (B[j] & mask)
        if c > best:
            best = c
    return best
''',
'bnb': '''
from _bisect import bisect_right
def f(ws, vs, W, lb, node_cap=300000):
    n = len(ws)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    best = lb
    nodes = 0
    stack = [(0, 0, 0)]
    while stack:
        i, cw, cv = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if cv > best:
            best = cv
        if i >= n:
            continue
        rem = W - cw
        j = bisect_right(pw, pw[i] + rem, i, n + 1) - 1
        ub = cv + (pv[j] - pv[i])
        if j < n:
            r = rem - (pw[j] - pw[i])
            if r > 0:
                ub += vs[j] * r // ws[j]
        if ub <= best:
            continue
        stack.append((i + 1, cw, cv))
        if ws[i] <= rem:
            stack.append((i + 1, cw + ws[i], cv + vs[i]))
    return best
''',
'ls': '''
from _bisect import bisect_left
def f(sw, sv, n, taken, rem, gv):
    for _ in range(40):
        improved = False
        for k in range(n):
            if not taken[k] and sw[k] <= rem:
                taken[k] = 1
                rem -= sw[k]
                gv += sv[k]
                improved = True
        tks = sorted((sw[k], k) for k in range(n) if taken[k])
        if tks:
            tw = [x[0] for x in tks]
            suf = [0] * len(tks)
            bi_ = -1
            for x in range(len(tks) - 1, -1, -1):
                k = tks[x][1]
                if bi_ < 0 or sv[k] < sv[bi_]:
                    bi_ = k
                suf[x] = bi_
            bg = 0
            bj = -1
            bi = -1
            for j in range(n):
                if taken[j]:
                    continue
                x = bisect_left(tw, sw[j] - rem)
                if x >= len(tks):
                    continue
                i = suf[x]
                gain = sv[j] - sv[i]
                if gain > bg:
                    bg = gain
                    bj = j
                    bi = i
            if bj >= 0:
                taken[bi] = 0
                taken[bj] = 1
                rem -= sw[bj] - sw[bi]
                gv += bg
                improved = True
        if not improved:
            break
    return gv, rem
''',
'swap': '''
from _bisect import bisect_left
def f(sw, sv, b, bw, bv, wb, vb, slack, W, n, taken, rem, gv, lb):
    need = wb - slack
    if need > 0:
        dv = 0
        dw = 0
        k = b - 1
        while k >= 0 and dw < need:
            dw += sw[k]
            dv += sv[k]
            k -= 1
        if dw >= need:
            cand = bv - dv + vb
            rem2 = W - (bw - dw + wb)
            kk = b + 1
            while kk < n:
                if sw[kk] <= rem2:
                    rem2 -= sw[kk]
                    cand += sv[kk]
                kk += 1
            if cand > lb:
                lb = cand
    lo_i = b - 32 if b > 32 else 0
    hi_j = b + 32 if b + 32 < n else n
    for _ in range(6):
        tks = sorted((sw[k], k) for k in range(lo_i, hi_j) if taken[k])
        if not tks:
            break
        tw = [x[0] for x in tks]
        suf = [0] * (len(tks) + 1)
        best_i = -1
        for x in range(len(tks) - 1, -1, -1):
            k = tks[x][1]
            if best_i < 0 or sv[k] < sv[best_i]:
                best_i = k
            suf[x] = best_i
        bg = 0
        bj = -1
        bi = -1
        for j in range(lo_i, hi_j):
            if taken[j]:
                continue
            x = bisect_left(tw, sw[j] - rem)
            if x >= len(tks):
                continue
            i = suf[x]
            gain = sv[j] - sv[i]
            if gain > bg:
                bg = gain
                bj = j
                bi = i
        if bj < 0:
            break
        taken[bi] = 0
        taken[bj] = 1
        rem -= sw[bj] - sw[bi]
        gv += bg
    if gv > lb:
        lb = gv
    return lb
''',
}
