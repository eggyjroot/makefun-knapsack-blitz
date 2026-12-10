from bisect import bisect_right

from swar import _cap_cache, swar_cap


def _limbs(n, B):
    return ((n + 1) * B + 29) // 30


def _density_sorted(ws, vs):
    items = sorted(zip(ws, vs), key=lambda it: it[1] / it[0], reverse=True)
    n = len(items)
    passes = 0
    changed = True
    while changed and passes < 4:
        changed = False
        passes += 1
        w1, v1 = items[0]
        for i in range(1, n):
            w2, v2 = items[i]
            if v1 * w2 < v2 * w1:
                items[i - 1], items[i] = items[i], items[i - 1]
                changed = True
            else:
                w1, v1 = w2, v2
    if changed:
                                                                    
                                                       
        from fractions import Fraction
        items.sort(key=lambda it: Fraction(it[1], it[0]), reverse=True)
    return items


def _lp_ub_sorted(cws, cvs, cap0):
    pw = 0
    pv = 0
    for w, v in zip(cws, cvs):
        if pw + w > cap0:
            return (pv * w + (cap0 - pw) * v) // w
        pw += w
        pv += v
    return pv


def _fix_core(ws, vs, W):
    items = _density_sorted(ws, vs)
    n = len(items)
    if n > 256:
        from itertools import accumulate
        pw = [0] + list(accumulate([w for w, v in items]))
        pv = [0] + list(accumulate([v for w, v in items]))
    else:
        pw = [0] * (n + 1)
        pv = [0] * (n + 1)
        for i, (w, v) in enumerate(items):
            pw[i + 1] = pw[i] + w
            pv[i + 1] = pv[i] + v
    b = bisect_right(pw, W) - 1
    wb_, vb_ = items[b]
    UBf_num = pv[b] * wb_ + (W - pw[b]) * vb_
    UB = UBf_num // wb_
    rem = W - pw[b]
    LB = pv[b]
    best_add = 0
    cap_tb = W - wb_
    val_tb = vb_
    cap_g = W
    val_g = 0
    for i, (w, v) in enumerate(items):
        if i >= b and w <= rem and v > best_add:
            best_add = v
        if i != b and w <= cap_tb:
            cap_tb -= w
            val_tb += v
        if w <= cap_g:
            cap_g -= w
            val_g += v
    if pv[b] + best_add > LB:
        LB = pv[b] + best_add
    if val_tb > LB:
        LB = val_tb
    if val_g > LB:
        LB = val_g
    if LB >= UB:
        return (LB, None, None, None, None)
    if (UB - LB) * 33 <= UB and _u2_bound(
            [w for w, v in items], [v for w, v in items], W) <= LB:
        return (LB, None, None, None, None)

    def _fix(LB, num=1, den=1):
        gap_num = (UBf_num - LB * wb_) * num // den
        pre = [(w, v) for w, v in items[:b] if v * wb_ - w * vb_ <= gap_num]
        post = [(w, v) for w, v in items[b + 1:] if w * vb_ - v * wb_ <= gap_num]
        bw, bv = items[b]
        cws = [w for w, v in pre] + [bw] + [w for w, v in post]
        cvs = [v for w, v in pre] + [bv] + [v for w, v in post]
        fixed_w = pw[b] - sum(cws[:len(pre)])
        fixed_v = pv[b] - sum(cvs[:len(pre)])
        return fixed_w, fixed_v, cws, cvs, len(pre)

    fixed_w, fixed_v, cws, cvs, npre = _fix(LB)
    ls_ran = False
    if len(cws) > 42 and n <= 3000:
        cap0_ls = W - fixed_w
        limbs_ls = _limbs(cap0_ls, UB.bit_length() + 1)
        if len(cws) * limbs_ls > 150000:
            from ls import improve_lb_prepared
            val = improve_lb_prepared(items, W, cap_g, val_g, UB)
            ls_ran = True
            if val > LB:
                LB = val
                if LB >= UB:
                    return (LB, None, None, None, None)
                fixed_w, fixed_v, cws, cvs, npre = _fix(LB)
                                                                    
                                                                  
                                                                 
                                                                   
    cn_g = len(cws)
    if cn_g >= 16 and UB - LB >= 16 and not ls_ran:
        cap_g0 = W - fixed_w
        lw_g = _limbs(cap_g0, UB.bit_length() + 1)
        lv_g = _limbs(sum(cvs), (cap_g0 + 1 + max(cws)).bit_length() + 1)
        su_g = cn_g * (0.0095 * (lw_g if lw_g < lv_g else lv_g) + 0.9)
                                                                   
                                                                 
                                                 
        mitm_class = cn_g <= 34 and 20 + 0.2 * min(
            1 << (cn_g // 2), 2 * (cap_g0 + 1)) < (
            cn_g * (0.022 * (lw_g if lw_g < lv_g else lv_g) + 0.3) + 8) * 0.55
        if su_g > 4000.0 and 0.1 * n < 0.18 * su_g and not mitm_class:
            from expanding import expand_core
            done, LB, fixed_w, fixed_v, cws, cvs, npre = expand_core(
                _fix, LB, UB, UBf_num, wb_, W, n,
                fixed_w, fixed_v, cws, cvs, npre)
            if done:
                return (LB, None, None, None, None)
    cap0 = W - fixed_w
    if len(cws) > 42:
                                                                 
                                         
        ub_c = _lp_ub_sorted(cws, cvs, cap0)
        limbs_w = _limbs(cap0, ub_c.bit_length() + 1)
        if len(cws) * limbs_w > 120000 and (ls_ran or (UB - LB) * 20 <= UB):
            from probe import probe_fix
            fixed_w, cap0, cws, cvs, add_v = probe_fix(
                items, pw, pv, b, n, W, LB, UB, ls_ran,
                fixed_w, cap0, cws, cvs, npre, _lp_ub_sorted)
            fixed_v += add_v
    cap = cap0
    lb_core = 0
    for w, v in zip(cws, cvs):
        if w <= cap:
            cap -= w
            lb_core += v
    if LB - fixed_v > lb_core:
        lb_core = LB - fixed_v
    return (fixed_v, cap0, cws, cvs, lb_core)

def _u2_bound(cws, cvs, cap0, cpw=None, cpv=None):
                                                                  
                                                            
    from bisect import bisect_right as _br
    from itertools import accumulate as _acc
    if cpw is None:
        cpw = [0] + list(_acc(cws))
        cpv = [0] + list(_acc(cvs))
    cn = len(cws)
    j = _br(cpw, cap0, 1) - 1
    if j >= cn:
        return cpv[cn]
    base = cpv[j]
    rem = cap0 - cpw[j]

    def _frac(i, cap):
        jj = _br(cpw, cpw[i] + cap, i + 1) - 1
        v = cpv[jj] - cpv[i]
        if jj < cn:
            v += ((cap - (cpw[jj] - cpw[i])) * cvs[jj]) // cws[jj]
        return v

    b_skip = base + _frac(j + 1, rem)
    if cws[j] > cap0:
        return b_skip
    if cws[j] <= rem:
        b_take = base + cvs[j] + _frac(j + 1, rem - cws[j])
    else:
                                                                
                                                                 
        need = cws[j] - rem
        loss = 0
        i = j - 1
        while need > 0:
            if cws[i] <= need:
                loss += cvs[i]
                need -= cws[i]
            else:
                loss += -(-need * cvs[i] // cws[i])
                need = 0
            i -= 1
        b_take = base + cvs[j] - loss
    return b_skip if b_skip >= b_take else b_take


def _solve_core(cws, cvs, cap0, lb_core):
    cn = len(cws)
    if cn == 0:
        return lb_core
    csumw = sum(cws)
    if csumw <= cap0:
        s = sum(cvs)
        return s if s >= lb_core else lb_core
    csumv = sum(cvs)
    ub = _lp_ub_sorted(cws, cvs, cap0)
    if ub <= lb_core:
        return lb_core
    from itertools import accumulate as _acc
    cpw = [0] + list(_acc(cws))
    cpv = [0] + list(_acc(cvs))
    ub = _u2_bound(cws, cvs, cap0, cpw, cpv)
    if ub <= lb_core:
        return lb_core
    Bw = ub.bit_length() + 1
    limbsW = _limbs(cap0, Bw)
    Bv = (cap0 + 1 + max(cws)).bit_length() + 1
    limbsV = _limbs(csumv, Bv)
    costW = cn * limbsW
    costV = cn * limbsV
    if cn <= 64:
        swar_us7 = cn * (0.022 * min(limbsW, limbsV) + 0.3) + 8
        mitm_us7 = 20 + 0.2 * min(1 << (cn // 2), 2 * (cap0 + 1))
        if cn <= 34 and swar_us7 >= 40 and mitm_us7 < swar_us7 * 0.55:
            from mitm import mitm
            r = mitm(cws, cvs, cap0, csumv)
            return r if r >= lb_core else lb_core
        # Inline su (v9 model): dispatch.py is imported only when
        # su >= 2500, so cores below the band never pay its compile.
        if limbsW <= limbsV:
            su = 0.00948 * cn * limbsW + 0.922 * cn + 0.93
            if (cap0, Bw) not in _cap_cache:
                su += 0.0369 * limbsW + 39.0
        else:
            su = 0.00924 * cn * limbsV + 0.589 * cn + 5.09
            su += 0.5 * (0.0552 * limbsV + 35.0)
        if su >= 2500.0:
            from dispatch import choose
            r = choose(cws, cvs, cap0, csumv, su, cpw)
            if r is not None:
                return r if r >= lb_core else lb_core
    if min(limbsW, limbsV) > 2000000:
                                                             
                                                             
                                                               
                                                               
                                                                 
        if cn <= 64:
            from mitm import mitm
            r = mitm(cws, cvs, cap0, csumv)
            return r if r >= lb_core else lb_core
        if cn * min(limbsW, limbsV) > 300000000:
                                                              
                                                             
                                                          
                                                         
            from safecore import solve_safe
            return solve_safe(cws, cvs, cap0, lb_core)
                                                                   
                                                                  
                                                             
                                                       
    if max(cws) > cap0:
        sel = [(w, v) for w, v in zip(cws, cvs) if w <= cap0]
        cws = [w for w, v in sel]
        cvs = [v for w, v in sel]
        cn = len(cws)
        if cn == 0:
            return lb_core
        csumw = sum(cws)
        csumv = sum(cvs)
        if csumw <= cap0:
            return csumv if csumv >= lb_core else lb_core
    if cn >= 64:
        from bundles import _bundles
        bws, bvs = _bundles(cws, cvs, cap0)
    else:
        bws, bvs = cws, cvs
    if costW <= costV:
        r = swar_cap(bws, bvs, cap0, ub)
    else:
        from swarval import swar_val
        r = swar_val(bws, bvs, cap0, csumv, csumw)
    return r if r >= lb_core else lb_core
