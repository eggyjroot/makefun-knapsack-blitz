from core import _solve_core, _u2_bound
from swar import _cap_cache

_D_FLOOR = 400.0
_EXP_BUDGET = 0.18                                            
_EXP_CUM = 0.40                                                        


def _swar_su(cws, cvs, cap0, ub):
                                                                    
    cn = len(cws)
    Bw = ub.bit_length() + 1
    limbsW = ((cap0 + 1) * Bw + 29) // 30
    Bv = (cap0 + 1 + max(cws)).bit_length() + 1
    limbsV = ((sum(cvs) + 1) * Bv + 29) // 30
    if limbsW <= limbsV:
        su = 0.00948 * cn * limbsW + 0.922 * cn + 0.93
        if (cap0, Bw) not in _cap_cache:
            su += 0.0369 * limbsW + 39.0
        return su
    return 0.00924 * cn * limbsV + 0.589 * cn + 5.09 + 0.5 * (0.0552 * limbsV + 35.0)


def _core_cost(cws, cvs, cap0, ub, cpw):
                                                                
                                                               
    if not cws:
        return 0.0
    su = _swar_su(cws, cvs, cap0, ub)
    if len(cws) <= 64 and su >= _D_FLOOR:
        from dispatch import predict
        mu = predict(cws, cvs, cap0, cpw)[0]
        if mu < su:
            return mu
    return su


def expand_core(fix_fn, LB, UB, UBf_num, wb_, W, n,
                fixed_w, fixed_v, cws, cvs, npre):
    """Multi-stage expanding core. Returns (done, LB, fixed_w,
    fixed_v, cws, cvs, npre); done=True means LB is optimal."""
    from itertools import accumulate as _acc2
    spent = 0.0
    su_init = None
    for _stage in range(3):
        cn_c = len(cws)
        if cn_c < 16 or UB - LB < 16:
            break
        cap0_c = W - fixed_w
        cpw_c = [0] + list(_acc2(cws))
        cpv_c = [0] + list(_acc2(cvs))
        u2c = _u2_bound(cws, cvs, cap0_c, cpw_c, cpv_c)
        lb_c = LB - fixed_v
        if u2c <= lb_c:
            return (True, LB, fixed_w, fixed_v, cws, cvs, npre)
        if su_init is None:
                                                                   
                                                         
            su_c = _swar_su(cws, cvs, cap0_c, u2c)
            if su_c < 4000.0:
                break
            sw_c = su_c
                                                                 
                                                           
            Bw_c = u2c.bit_length() + 1
            lw_c = ((cap0_c + 1) * Bw_c + 29) // 30
            lv_c = ((sum(cvs) + 1) * ((cap0_c + 1 + max(cws)).bit_length() + 1) + 29) // 30
            if (lw_c if lw_c < lv_c else lv_c) > 2000000:
                break
            swar7_c = cn_c * (0.022 * min(lw_c, lv_c) + 0.3) + 8
            mitm7_c = 20 + 0.2 * min(1 << (cn_c // 2), 2 * (cap0_c + 1))
            if cn_c <= 34 and mitm7_c < swar7_c * 0.55:
                break
            if cn_c <= 64:
                from dispatch import predict
                mu_c = predict(cws, cvs, cap0_c, cpw_c)[0]
                if mu_c < su_c:
                    su_c = mu_c
                                                               
                                                                 
                                                             
            if su_c < 4000.0 or sw_c > 50.0 * su_c:
                break
            su_init = su_c
        else:
            su_c = _core_cost(cws, cvs, cap0_c, u2c, cpw_c)
            if spent > (su_init - su_c) + 0.05 * su_init:
                break                                                  
        eff_gap = u2c - lb_c
        raised = False
                                                               
                                                                  
                                                     
        for den_try in (2, 3, 4, 6, 9):
            fw1, fv1, cws1, cvs1, _np1 = fix_fn(
                LB, eff_gap * wb_, den_try * (UBf_num - LB * wb_))
            cn1 = len(cws1)
            if not (0 < cn1 < cn_c):
                continue
            cap01 = W - fw1
            cpw1 = [0] + list(_acc2(cws1))
            cpv1 = [0] + list(_acc2(cvs1))
            u2s = _u2_bound(cws1, cvs1, cap01, cpw1, cpv1)
            if fv1 + u2s <= LB:
                break                                           
            cost1 = _core_cost(cws1, cvs1, cap01, u2s, cpw1)
            if cost1 + 0.1 * n >= _EXP_BUDGET * su_c:
                if den_try == 2 and cost1 > 4.0 * _EXP_BUDGET * su_c:
                    break                                         
                continue
            if spent + cost1 >= _EXP_CUM * su_init:
                break
            lb_sub = LB - fv1
            r1 = _solve_core(cws1, cvs1, cap01, lb_sub if lb_sub > 0 else 0)
            spent += cost1
            if fv1 + r1 > LB:
                LB = fv1 + r1
                if LB >= UB:
                    return (True, LB, fixed_w, fixed_v, cws, cvs, npre)
                fixed_w, fixed_v, cws, cvs, npre = fix_fn(LB)
                raised = True
            break
        if not raised:
            break
    return (False, LB, fixed_w, fixed_v, cws, cvs, npre)
