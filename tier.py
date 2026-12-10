_t2 = None


def _load2():
    global _t2
    if _t2 is None:
        g = {}
        d = __file__.rsplit('/', 1)[0] if '/' in __file__ else '.'
        try:
            import marshal, importlib.util
            b = open(d + '/tier2.pyc', 'rb').read()
            if b[:4] != importlib.util.MAGIC_NUMBER:
                raise ValueError
            exec(marshal.loads(b[16:]), g)
        except Exception:
            try:
                exec(compile(open(d + '/tier2.py', 'rb').read(), 'tier2', 'exec'), g)
            except OSError:
                import tier2 as m
                g = vars(m)
        _t2 = g
    return _t2


def _val(*a):
    return _load2()['_val'](*a)


def _bnb(*a):
    return _load2()['_bnb'](*a)


def _mitm(*a):
    return _load2()['_mitm'](*a)


from _bisect import bisect_left as _bl


def _core(ws, vs, W, cap):
    n = len(ws)
    dens = [v / w for w, v in zip(ws, vs)]
    order = sorted(range(n), key=dens.__getitem__, reverse=True)
    swaps = 0
    for k in range(1, n):
        j = k
        while j > 0:
            a = order[j - 1]
            b = order[j]
            if dens[a] > dens[b] * 1.000000001:
                break
            if vs[b] * ws[a] > vs[a] * ws[b]:
                order[j - 1] = b
                order[j] = a
                j -= 1
                swaps += 1
            else:
                break
        if swaps > 40 * n:
            return None
    sw = [ws[i] for i in order]
    sv = [vs[i] for i in order]
    bw = 0
    bv = 0
    b = n
    for k in range(n):
        if bw + sw[k] <= W:
            bw += sw[k]
            bv += sv[k]
        else:
            b = k
            break
    if b == n:
        return bv
    wb = sw[b]
    vb = sv[b]
    slack = W - bw
    ub_num = bv * wb + vb * slack
    # lower bound: greedy fill past the break item
    taken = bytearray(n)
    for k in range(b):
        taken[k] = 1
    rem = slack
    gv = bv
    for k in range(b + 1, n):
        if sw[k] <= rem:
            rem -= sw[k]
            gv += sv[k]
            taken[k] = 1
    lb = gv
    if vb <= W and vb > lb:
        lb = vb
    # reduced-cost fixing; swap-based lb improvement runs only when the
    # first fixing leaves a big core (it costs more than it saves on
    # small cores), then fixing repeats with the stronger lb
    swapped = False
    for rnd in range(2):
        gap_num = ub_num - lb * wb
        if gap_num <= 0:
            return lb
        pw = sw[:b]
        pv = sv[:b]
        cpre = [(w, v) for w, v in zip(pw, pv) if v * wb - vb * w <= gap_num]
        cws = [w for w, v in cpre]
        cvs = [v for w, v in cpre]
        fixed_w = bw - sum(cws)
        fixed_v = bv - sum(cvs)
        cws.append(wb)
        cvs.append(vb)
        csuf = [(w, v) for w, v in zip(sw[b + 1:], sv[b + 1:]) if vb * w - v * wb <= gap_num]
        cws += [w for w, v in csuf]
        cvs += [v for w, v in csuf]
        if not cws:
            return fixed_v if fixed_v > lb else lb
        csumv = sum(cvs)
        capw = W - fixed_w
        ubc = ub_num // wb - fixed_v
        if ubc < 0:
            ubc = 0
        if ubc > csumv:
            ubc = csumv
        B = ubc.bit_length() + 1
        limbs = ((capw + 1) * B + 29) // 30
        if not swapped and len(cws) * limbs > 60000:
            swapped = True
            lb0 = lb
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
                    x = _bl(tw, sw[j] - rem)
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
            if lb > lb0:
                continue
        if rnd == 0 and len(cws) * limbs > 300000:
            cw2 = 0
            cv2 = 0
            for w, v in zip(cws, cvs):
                if cw2 + w <= capw:
                    cw2 += w
                    cv2 += v
            if fixed_v + cv2 > lb:
                lb = fixed_v + cv2
                continue
        break
    if len(cws) * limbs <= 3000000:
        r = fixed_v + cap(cws, cvs, capw, ubc)
        return r if r > lb else lb
    if len(cws) <= 36:
        r = fixed_v + _mitm(cws, cvs, capw, csumv)
        return r if r > lb else lb
    Bv = (capw + 1 + max(cws)).bit_length() + 1
    limbsV = ((csumv + 1) * Bv + 29) // 30
    if len(cws) * limbsV <= 3000000:
        r = fixed_v + _val(cws, cvs, capw, csumv, sum(cws))
        return r if r > lb else lb
    if len(cws) > 80:
        return None
    r = _bnb(cws, cvs, capw, lb - fixed_v if lb > fixed_v else 0)
    if r is None:
        return None
    r += fixed_v
    return r if r > lb else lb


def solve_tier(ws, vs, W, sumw, cap, sumv):
    n = len(ws)
    if W <= 8000000 and vs == ws:
        bits = 1
        mask = (1 << (W + 1)) - 1
        for w in ws:
            bits = (bits | (bits << w)) & mask
        return bits.bit_length() - 1
    if W <= 160:
        if n > 400:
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
    if n <= 3000:
        r = _core(ws, vs, W, cap)
        if r is not None:
            return r
    if sumv <= 4096:
        return _val(ws, vs, W, sumv, sumw)
    if n <= 40:
        Bw = sumv.bit_length() + 1
        limbsW = ((W + 1) * Bw + 29) // 30
        Bv = (W + 1 + max(ws)).bit_length() + 1
        limbsV = ((sumv + 1) * Bv + 29) // 30
        minl = limbsW if limbsW < limbsV else limbsV
        if minl <= 4000 and n * minl <= 200000:
            if limbsW <= limbsV:
                return cap(ws, vs, W, sumv)
            return _val(ws, vs, W, sumv, sumw)
        return _mitm(ws, vs, W, sumv)
    from big import solve_big
    return solve_big(ws, vs, W, sumw)
