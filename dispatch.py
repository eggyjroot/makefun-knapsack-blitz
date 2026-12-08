"""SWAR/MITM dispatch model (v8).

Imported lazily by solver.py only on dispatch/expanding-eligible
cores, so its compile cost is paid only on those test processes.

MITM cost is predicted from per-half Pareto-frontier sizes: a
subset-sum distinct-weight estimate, deviation statistics, hard
bounds (capacity/gcd, value/gcd, distinct-pair product), correlation
and density spread feed a fitted log-frontier model; frontier work
follows a saturation growth curve. SWAR cost is a refit per-limb
model including cold-cache setup. Confident predictions go direct;
the uncertain band races a time-bounded MITM (B half first, abort
budget, F_B-informed continue decision). Fitted on 406 measured
cores; parameters chosen by interleaved solve-level A/B on a
held-out seed plus class-grouped CV (REPORT-V8-DISPATCH.md).
"""
from bisect import bisect_right as _br
from itertools import accumulate as _acc
from math import erf, exp, gcd, log, log2, sqrt
from time import process_time

_LO = 0.5       # mu < LO*su -> MITM direct
_HI = 1.12      # mu > HI*su -> SWAR direct; between: bounded race
_BETA = 0.35    # B-phase budget cap as fraction of predicted SWAR
_MUF = 0.6      # B-phase budget also <= MUF * predicted MITM
_GAMMA = 0.95   # continue if predicted total MITM <= gamma * SWAR
_FLOOR = 400.0  # dispatch only when predicted SWAR >= floor (us)
_CNMAX = 64
_BF = 0.677     # us per A-frontier point (combine)
_CW = 18.8
_HF = (-2.166, 2.91, 0.5, 0.166, -0.058, 0.748, -0.672, 1.622, 1.075,
       0.156, 0.177, -0.12, 2.022, -0.939, -1.889, 5.513, -5.73, 0.764,
       3.883, 1.465, -8.262)


def _half_f(ws, vs, cap0, wb_, vb_):
    h = len(ws)
    sw = sv_ = sww = svv = swv = 0
    g = gv = sabs = sdsum = sd2 = 0
    dsum = d2sum = 0.0
    bz = 0
    lo = vb_ / wb_ * 0.8; hi = vb_ / wb_ * 1.2
    cnt = {}
    cget = cnt.get
    for w, v in zip(ws, vs):
        sw += w; sv_ += v; sww += w * w; svv += v * v; swv += w * v
        g = gcd(g, w); gv = gcd(gv, v)
        d = v * wb_ - w * vb_
        sabs += d if d >= 0 else -d
        sdsum += d; sd2 += d * d
        r = v / w
        dsum += r; d2sum += r * r
        if lo <= r <= hi:
            bz += 1
        k = (w << 64) | v if v < 18446744073709551616 else (w, v)
        cnt[k] = cget(k, 0) + 1
    dm = dsum / h
    dcv = sqrt(max(d2sum / h - dm * dm, 0.0)) / dm if dm else 0.0
    dcv = dcv if dcv < 3.0 else 3.0
    prodp = 1.0
    for k in cnt.values():
        prodp *= (k + 1)
        if prodp > 1e15:
            break
    h2 = 2.0 ** h
    hard = min(cap0 / g + 1 if g else h2, sv_ / gv + 1 if gv else h2, prodp, h2)
    sd = 0.5 * sqrt(sww)
    pfit = 0.5 * (1 + erf((cap0 - sw / 2) / sd * 0.7071067811865476)) if sd > 0 else 0.5
    rng_w = cap0 / g + 1 if g else h2
    distinct = min(rng_w * (1 - exp(-h2 * pfit / rng_w)) if rng_w > 0 else h2 * pfit, prodp, h2)
    if sabs == 0:
        # All densities exactly equal (subset-sum up to scale): every
        # distinct subset weight is Pareto-optimal.
        return distinct if distinct < hard else hard
    ld = log(distinct) if distinct > 1 else 0.0
    lh_ = log(hard) if hard > 1 else 0.0
    cap_avgw = cap0 * h / sw
    sdcv = dcv / sqrt(cap_avgw if cap_avgw > 1 else 1.0)
    sdcv = sdcv if sdcv < 3.0 else 3.0
    avgv = sv_ / h
    dev_rel = (sabs / h / wb_) / avgv if avgv else 0.0
    dev_rel = dev_rel if dev_rel < 5.0 else 5.0
    dev_sd_rel = sqrt(max(sd2 / h - (sdsum / h) ** 2, 0.0)) / wb_ / avgv if avgv else 0.0
    dev_sd_rel = dev_sd_rel if dev_sd_rel < 5.0 else 5.0
    den = (h * sww - sw * sw) * (h * svv - sv_ * sv_)
    corr = (h * swv - sw * sv_) / sqrt(den) if den > 0 else 0.0
    C = _HF
    logf = (C[0] + C[1] * ld + C[2] * (ld if ld < lh_ else lh_)
            + C[3] * corr + C[4] * dcv + C[5] * (bz / h)
            + C[6] * (cap0 / sw if sw else 0.0) + C[7] * (len(cnt) / h)
            + C[8] * (log(cap_avgw) if cap_avgw > 1 else 0.0)
            + C[9] * ld * dcv + C[10] * ld * corr + C[11] * pfit
            + C[12] * sdcv + C[13] * ld * sdcv
            + C[14] * dev_rel + C[15] * dev_sd_rel
            + C[16] * ld * dev_rel + C[17] * ld * dev_sd_rel
            + C[18] * ld / (1 + 3 * dev_rel) + C[19] * ld / (1 + 3 * dev_sd_rel)
            + C[20] * ld * exp(-2 * dev_rel))
    F = exp(logf)
    return F if F < hard else hard


def _work_from_f(F, h):
    if F < 1.0:
        F = 1.0
    tot = 0.0
    prev = 1.0
    p2 = 1.0
    for _ in range(h):
        m = 2.0 * prev
        tot += m * (log2(m) + 1.0)
        p2 *= 2.0
        prev = F * p2 / (F + p2)
        if prev > p2:
            prev = p2
        elif prev < 1.0:
            prev = 1.0
    return tot


def predict(cws, cvs, cap0, cpw):
    """(mu_us, FA, FB, hA, a_eff) for the MITM split of this core."""
    cn = len(cws)
    bj = _br(cpw, cap0, 1) - 1
    if bj >= cn:
        bj = cn - 1
    wb_, vb_ = cws[bj], cvs[bj]
    order = sorted(range(cn), key=cws.__getitem__, reverse=True)
    # Core is density-sorted: density range from the ends.
    if cvs[0] * cws[-1] * 2 < cvs[-1] * cws[0] * 3:
        h = cn // 2
        ia = order[:h]; ib = order[h:]
    else:
        ia = order[0::2]; ib = order[1::2]
    Aw = [cws[i] for i in ia]; Av = [cvs[i] for i in ia]
    Bw_ = [cws[i] for i in ib]; Bv_ = [cvs[i] for i in ib]
    FA = _half_f(Aw, Av, cap0, wb_, vb_)
    FB = _half_f(Bw_, Bv_, cap0, wb_, vb_)
    dig = ((sum(cvs).bit_length() + cap0.bit_length()) // 30) + 1
    a_eff = 0.00527 + 0.00082 * dig
    mu = (a_eff * (_work_from_f(FA, len(Aw)) + _work_from_f(FB, len(Bw_)))
          + _BF * FA + _CW)
    return mu, FA, FB, len(Aw), a_eff, (Aw, Av, Bw_, Bv_)


def swar_cost(cn, limbsW, limbsV, cap0, Bw, cap_cache):
    """Refit SWAR cost (us) for the limb-chosen variant, incl. setup."""
    if limbsW <= limbsV:
        su = 0.00948 * cn * limbsW + 0.922 * cn + 0.93
        if (cap0, Bw) not in cap_cache:
            su += 0.0369 * limbsW + 39.0
        return su
    return 0.00924 * cn * limbsV + 0.589 * cn + 5.09 + 0.5 * (0.0552 * limbsV + 35.0)



def _frontier_b(ws, vs, W, VB, budget_us, a_hi):
    """Time-bounded Pareto frontier; None if a step's estimated cost
    would push measured elapsed time over budget_us."""
    mask = (1 << VB) - 1
    lim = (W + 1) << VB
    subs = [0]
    t0 = process_time()
    for w, v in zip(ws, vs):
        m = 2 * len(subs)
        if (process_time() - t0) * 1e6 + a_hi * m * m.bit_length() > budget_us:
            return None
        d = (w << VB) | v
        subs += [s + d for s in subs]
        subs.sort()
        i = _br(subs, lim - 1)
        if i < len(subs):
            del subs[i:]
        out = []
        oa = out.append
        bestv = -1
        for s in subs:
            v = s & mask
            if v > bestv:
                bestv = v
                oa(s)
        subs = out
    return subs, (process_time() - t0) * 1e6


def _race(cap0, csumv, su, mu, FA, FB, hA, a_eff, halves):
    """Two-phase bounded MITM; exact result or None (fall back)."""
    VB = csumv.bit_length()
    mask = (1 << VB) - 1
    Aw, Av, Bw_, Bv_ = halves
    a_hi = a_eff * 1.8
    budget_b = _BETA * su
    if _MUF * mu < budget_b:
        budget_b = _MUF * mu
    res = _frontier_b(Bw_, Bv_, cap0, VB, budget_b, a_hi)
    if res is None:
        return None
    B, spent_us = res
    ratio = FA / FB if FB > 1 else 1.0
    FA_est = len(B) * ratio
    pred = spent_us + a_eff * _work_from_f(FA_est, hA) + _BF * FA_est
    if pred > _GAMMA * su:
        return None
    rem = _GAMMA * su - spent_us - _BF * FA_est
    if rem <= 0:
        return None
    res = _frontier_b(Aw, Av, cap0, VB, rem, a_hi)
    if res is None:
        return None
    A = res[0]
    bw = [s >> VB for s in B]
    bv = [s & mask for s in B]
    best = 0
    j = len(bw) - 1
    for s in A:
        rem_w = cap0 - (s >> VB)
        while bw[j] > rem_w:
            j -= 1
        cand = (s & mask) + bv[j]
        if cand > best:
            best = cand
    return best


def choose(cws, cvs, cap0, csumv, su, cpw):
    """Dispatch decision: exact MITM result, or None to fall back to SWAR."""
    mu, FA, FB, hA, a_eff, halves = predict(cws, cvs, cap0, cpw)
    if mu < _LO * su:
        from mitm import mitm
        return mitm(cws, cvs, cap0, csumv)
    if mu <= _HI * su:
        return _race(cap0, csumv, su, mu, FA, FB, hA, a_eff, halves)
    return None


