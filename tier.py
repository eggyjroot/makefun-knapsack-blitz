_t2 = None


def _load2():
    global _t2
    if _t2 is None:
        g = {}
        d = __file__.rsplit('/', 1)[0] if '/' in __file__ else '.'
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
            lb = _load2()['_swap_lb'](sw, sv, b, bw, bv, wb, vb, slack, W, n, taken, rem, gv, lb)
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
        return _load2()['_subset'](ws, W)
    if W <= 160:
        return _load2()['_smallW'](ws, vs, W, sumv, cap)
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
