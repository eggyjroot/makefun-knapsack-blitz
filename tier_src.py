_SRC = {
'val': '''_vc = {}
def f(ws, vs, W, totalv, sumw):
 if len(ws) >= 64:
  cnt = {}
  for w, v in zip(ws, vs):
   k = (w, v)
   cnt[k] = cnt.get(k, 0) + 1
  if len(cnt) < len(ws):
   nws = []
   nvs = []
   for (w, v), c in cnt.items():
    if c < 3:
     nws += [w] * c
     nvs += [v] * c
    else:
     j = 1
     while c:
      t = j if j < c else c
      nws.append(w * t)
      nvs.append(v * t)
      c -= t
      j <<= 1
   ws, vs = nws, nvs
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
  if v > totalv:
   continue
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
'smallW': '''def f(ws, vs, W, sumv, cap):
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
   b.sort()
   L = len(b)
   i = 0
   while i < L:
    j = i + 1
    while j < L and b[j] == b[i]:
     j += 1
    c = j - i
    v = b[i]
    if c < 3:
     bws += [w] * c
     bvs += [v] * c
    else:
     t = 1
     while c:
      tt = t if t < c else c
      bws.append(w * tt)
      bvs.append(v * tt)
      c -= tt
      t <<= 1
    i = j
  return cap(bws, bvs, W, sum(bvs))
 return cap(ws, vs, W, sumv)
''',
'mono': '''def f(ws, vs, W, totalv, sumw):
 INF = W + 1
 dp = [INF] * (totalv + 1)
 dp[0] = 0
 groups = {}
 for w, v in zip(ws, vs):
  if v:
   groups.setdefault(v, []).append(w)
 for v, gl in groups.items():
  gl.sort()
  P = [0]
  for w in gl:
   P.append(P[-1] + w)
  k = len(gl)
  ndp = dp[:]
  lim = INF + P[k] + 1
  for r in range(v):
   idxs = list(range(r, totalv + 1, v))
   L = len(idxs)
   if not L:
    continue
   a = [dp[t] for t in idxs]
   res = [INF] * L
   stack = [(0, L - 1, 0, L - 1)]
   while stack:
    i_lo, i_hi, s_lo, s_hi = stack.pop()
    if i_lo > i_hi:
     continue
    mid = (i_lo + i_hi) // 2
    lo = s_lo if s_lo > mid - k else mid - k
    hi = s_hi if s_hi < mid else mid
    best = lim
    bs = lo
    for s in range(lo, hi + 1):
     val = a[s] + P[mid - s]
     if val < best:
      best = val
      bs = s
    res[mid] = best
    stack.append((i_lo, mid - 1, s_lo, bs))
    stack.append((mid + 1, i_hi, bs, s_hi))
   for i, t in enumerate(idxs):
    if res[i] < ndp[t]:
     ndp[t] = res[i]
  dp = ndp
 ans = 0
 for t in range(totalv + 1):
  if dp[t] <= W:
   ans = t
 return ans
''',
'subset': '''def f(ws, W):
 bits = 1
 mask = (1 << (W + 1)) - 1
 for w in ws:
  bits = (bits | (bits << w)) & mask
 return bits.bit_length() - 1
''',
'mitm': '''from _bisect import bisect_right as _br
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
def _full(ws, vs, W, totalv):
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
def f(ws, vs, W, totalv):
 n = len(ws)
 if n > 40:
  return _full(ws, vs, W, totalv)
 dens = [v / w if w else 1e308 for w, v in zip(ws, vs)]
 order = sorted(range(n), key=dens.__getitem__, reverse=True)
 sd = [dens[i] for i in order]
 if n > 1 and (sd[-1] <= 0 or max(sd[k + 1] / sd[k] for k in range(n - 1)) > 1.0 - 1e-12):
  for k in range(1, n):
   j = k
   while j > 0 and vs[order[j]] * ws[order[j - 1]] > vs[order[j - 1]] * ws[order[j]]:
    order[j - 1], order[j] = order[j], order[j - 1]
    j -= 1
 sw = [ws[i] for i in order]
 sv = [vs[i] for i in order]
 pw = [0] * (n + 1)
 pv = [0] * (n + 1)
 for i in range(n):
  pw[i + 1] = pw[i] + sw[i]
  pv[i + 1] = pv[i] + sv[i]
 b = _br(pw, W) - 1
 if b >= n:
  return pv[n]
 wb = sw[b]
 vb = sv[b]
 slack = W - pw[b]
 ub = (pv[b] * wb + vb * slack) // wb
 lb = pv[b]
 rem = slack
 for k in range(b + 1, n):
  if sw[k] <= rem:
   rem -= sw[k]
   lb += sv[k]
 if wb <= W and vb > lb:
  lb = vb
 if lb >= ub:
  return lb
 gap_num = pv[b] * wb + vb * slack - lb * wb
 cws = []
 cvs = []
 fw = 0
 fv = 0
 for i in range(b):
  if sv[i] * wb - sw[i] * vb <= gap_num:
   cws.append(sw[i])
   cvs.append(sv[i])
  else:
   fw += sw[i]
   fv += sv[i]
 cws.append(wb)
 cvs.append(vb)
 for i in range(b + 1, n):
  if sw[i] * vb - sv[i] * wb <= gap_num:
   cws.append(sw[i])
   cvs.append(sv[i])
 if len(cws) > 22:
  return _full(ws, vs, W, totalv)
 return fv + _full(cws, cvs, W - fw, sum(cvs))
''',
'bnb': '''from _bisect import bisect_right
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
'ls': '''from _bisect import bisect_left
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
'swap': '''from _bisect import bisect_left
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
