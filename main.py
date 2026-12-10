import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_cc = {}
def _cap(ws, vs, W, ub):
    B = ub.bit_length() + 1
    c = _cc.get((W, B))
    if c is None:
        lanes = W + 1
        rep = (1 << (lanes * B)) // ((1 << B) - 1)
        c = (rep, rep << (B - 1), (1 << (lanes * B)) - 1, {})
        if len(_cc) < 4096:
            _cc[(W, B)] = c
    rep, H, keep, ac = c
    get = ac.get
    Bm1 = B - 1
    dp = 0
    for w, v in zip(ws, vs):
        key = (w << 64) | v if v < 18446744073709551616 else (w, v)
        ent = get(key)
        if ent is None:
            sh = w * B
            ent = (sh, (v * rep) & (keep ^ ((1 << sh) - 1)))
            ac[key] = ent
        sh, add = ent
        cand = (dp << sh) + add
        m = (cand + H - dp) & H
        dp = dp ^ ((dp ^ cand) & (m - (m >> Bm1)))
    return (dp >> (W * B)) & ((1 << B) - 1)
swar_cap = _cap
def _core_cap(ws, vs, W):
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
    lb = bv
    rem = slack
    gv = bv
    for k in range(b + 1, n):
        if sw[k] <= rem:
            rem -= sw[k]
            gv += sv[k]
    if gv > lb:
        lb = gv
    if vb <= W and vb > lb:
        lb = vb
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
    taken = [True] * b + [False] * (n - b)
    rem = W - bw
    gv2 = bv
    for k in range(b + 1, n):
        if sw[k] <= rem:
            rem -= sw[k]
            gv2 += sv[k]
            taken[k] = True
    lo_i = b - 24 if b > 24 else 0
    hi_j = b + 24 if b + 24 < n else n
    improved = True
    rounds = 0
    while improved and rounds < 2:
        improved = False
        rounds += 1
        for j in range(lo_i, hi_j):
            if taken[j]:
                continue
            for i in range(lo_i, hi_j):
                if not taken[i]:
                    continue
                dw = sw[j] - sw[i]
                if dw <= rem and sv[j] > sv[i]:
                    taken[i] = False
                    taken[j] = True
                    rem -= dw
                    gv2 += sv[j] - sv[i]
                    improved = True
                    break
    if gv2 > lb:
        lb = gv2
    fixed_v = 0
    fixed_w = 0
    cws = []
    cvs = []
    for _round in range(2):
        gap_num = ub_num - lb * wb
        if gap_num <= 0:
            return lb
        cws = []
        cvs = []
        for k in range(n):
            if k < b:
                rc = sv[k] * wb - vb * sw[k]
                if rc > gap_num:
                    fixed_v += sv[k]
                    fixed_w += sw[k]
                else:
                    cws.append(sw[k])
                    cvs.append(sv[k])
            elif k == b:
                cws.append(sw[k])
                cvs.append(sv[k])
            else:
                rc = vb * sw[k] - sv[k] * wb
                if rc > gap_num:
                    pass
                else:
                    cws.append(sw[k])
                    cvs.append(sv[k])
        if _round == 0 and cws:
            cap0 = W - fixed_w
            cw2 = 0
            cv2 = 0
            for w, v in zip(cws, cvs):
                if cw2 + w <= cap0:
                    cw2 += w
                    cv2 += v
            if fixed_v + cv2 > lb:
                lb = fixed_v + cv2
            fixed_v = 0
            fixed_w = 0
        else:
            break
    if not cws:
        return fixed_v if fixed_v > lb else lb
    csumv = sum(cvs)
    cap = W - fixed_w
    ubc = ub_num // wb - fixed_v
    if ubc < 0:
        ubc = 0
    if ubc > csumv:
        ubc = csumv
    B = ubc.bit_length() + 1
    limbs = ((cap + 1) * B + 29) // 30
    if limbs > 20000 or len(cws) * limbs > 3000000:
        Bv = (cap + 1 + max(cws)).bit_length() + 1
        limbsV = ((csumv + 1) * Bv + 29) // 30
        if limbsV <= 20000 and len(cws) * limbsV <= 3000000:
            from small import _val
            r = fixed_v + _val(cws, cvs, cap, csumv, sum(cws))
            return r if r > lb else lb
        if len(cws) <= 36:
            from small import _mitm
            r = fixed_v + _mitm(cws, cvs, cap, csumv)
            return r if r > lb else lb
        return None
    r = fixed_v + _cap(cws, cvs, cap, ubc)
    return r if r > lb else lb
def solve_case(ws, vs, W):
    if len(ws) <= 16 and ws and min(ws) > 0 and min(vs) >= 0:
        if sum(ws) <= W:
            return sum(vs)
        if max(ws) > W:
            sel = [(w, v) for w, v in zip(ws, vs) if w <= W]
            if not sel:
                return 0
            ws = [w for w, v in sel]
            vs = [v for w, v in sel]
            if sum(ws) <= W:
                return sum(vs)
        if W <= 300:
            return _cap(ws, vs, W, sum(vs))
        from small import _mitm
        return _mitm(ws, vs, W, sum(vs))
    if ws and sum(ws) <= W and min(ws) >= 0:
        if min(vs) >= 0:
            return sum(vs)
        return sum(v for v in vs if v > 0)
    base = 0
    sumw0 = sum(ws)
    if ws and min(ws) > 0 and max(ws) <= W and min(vs) > 0:
        fws = ws
        fvs = vs
    else:
        if ws and min(ws) == 0:
            base = sum(v for w, v in zip(ws, vs) if w == 0 and v > 0)
        sel = [(w, v) for w, v in zip(ws, vs) if 0 < w <= W and v > 0]
        fws = [w for w, v in sel]
        fvs = [v for w, v in sel]
    if not fws:
        return base
    sumw = sumw0 if fws is ws else sum(fws)
    sumv = sum(fvs)
    if sumw <= W:
        return base + sumv
    n = len(fws)
    Bw = sumv.bit_length() + 1
    limbsW = ((W + 1) * Bw + 29) // 30
    Bv = (W + 1 + max(fws)).bit_length() + 1
    limbsV = ((sumv + 1) * Bv + 29) // 30
    minl = limbsW if limbsW < limbsV else limbsV
    if W <= 160:
        if n > 400:
            from heapq import heapify, heapreplace
            buckets = [[] for _ in range(W + 1)]
            thr = [0] * (W + 1)
            ks = [0] * (W + 1)
            seen = []
            for w, v in zip(fws, fvs):
                if v <= thr[w]:
                    continue
                b = buckets[w]
                lb = len(b)
                if lb == 0:
                    ks[w] = W // w
                    seen.append(w)
                if lb < ks[w]:
                    b.append(v)
                    if lb + 1 == ks[w]:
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
            return base + _cap(bws, bvs, W, sum(bvs))
        return base + _cap(fws, fvs, W, sumv)
    if 40 < n <= 3000:
        r = _core_cap(fws, fvs, W)
        if r is not None:
            return base + r
    if sumv <= 4096:
        from small import _val
        return base + _val(fws, fvs, W, sumv, sumw)
    if n <= 40:
        if minl <= 4000 and n * minl <= 200000:
            if limbsW <= limbsV:
                return base + _cap(fws, fvs, W, sumv)
            from small import _val
            return base + _val(fws, fvs, W, sumv, sumw)
        from small import _mitm
        return base + _mitm(fws, fvs, W, sumv)
    if n <= 3000:
        r = _core_cap(fws, fvs, W)
        if r is not None:
            return base + r
    from big import solve_big
    return base + solve_big(fws, fvs, W, sumw)
def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    outp = None
    try:
        files = os.listdir(indir)
    except OSError:
        files = []
    if files:
        name = next((f for f in files if f.endswith(".in")), files[0])
        with open(os.path.join(indir, name), "rb") as f:
            data = f.read()
        os.makedirs(outdir, exist_ok=True)
        outp = os.path.join(outdir, name.rsplit(".", 1)[0] + ".out")
    else:
        data = sys.stdin.buffer.read()
    nums = [int(x) for x in data.split()]
    res = []
    if nums:
        idx = 1
        for _ in range(nums[0]):
            N = nums[idx]
            W = nums[idx + 1]
            idx += 2
            end = idx + 2 * N
            if N == 0:
                res.append("0")
            else:
                res.append(str(solve_case(nums[idx:end:2],
                                          nums[idx + 1:end:2], W)))
            idx = end
    out = "\n".join(res) + "\n" if res else ""
    if outp:
        with open(outp, "w") as f:
            f.write(out)
    else:
        sys.stdout.write(out)
if __name__ == "__main__":
    main()
