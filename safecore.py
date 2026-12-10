from bisect import bisect_left, bisect_right
_NODE_BUDGET = 1500000
_BNB_U2 = True
_BNB_PROBE = True
_FRONTIER_CAP = 600000
_FRONTIER_WORK = 20000000
_DP_CAP = 3000000
_DP_WORK = 40000000
def _prep (ws, vs, W):
 base = 0
 nws = []
 nvs = []
 for w, v in zip (ws, vs):
  if v <= 0 or w > W:
   continue
  if w == 0:
   base += v
  else:
   nws.append (w)
   nvs.append (v)
 ok = True
 for i in range (1, len (nws)):
  if nvs [i - 1] * nws [i] < nvs [i] * nws [i - 1]:
   ok = False
   break
 if not ok:
  from fractions import Fraction
  items = sorted (zip (nws, nvs), key = lambda it: Fraction (it [1], it [0]), reverse = True)
  nws = [w for w, v in items]
  nvs = [v for w, v in items]
 return base, nws, nvs
def _prefix (ws, vs):
 cn = len (ws)
 cpw = [0] * (cn + 1)
 cpv = [0] * (cn + 1)
 for i in range (cn):
  cpw [i + 1] = cpw [i] + ws [i]
  cpv [i + 1] = cpv [i] + vs [i]
 return cpw, cpv
def _lp_ub (ws, vs, cap0, cpw, cpv):
 cn = len (ws)
 b = bisect_right (cpw, cap0, 1, cn + 1) - 1
 if b >= cn:
  return cpv [cn], cn, 0
 rem = cap0 - cpw [b]
 ub = cpv [b] + (rem * vs [b]) // ws [b]
 return ub, b, rem
def _greedy (ws, vs, cap0, order = None):
 cn = len (ws)
 taken = bytearray (cn)
 cap = cap0
 val = 0
 if order is None:
  order = range (cn)
 for i in order:
  if ws [i] <= cap:
   cap -= ws [i]
   val += vs [i]
   taken [i] = 1
 return taken, cap, val
class _SegMin:
 __slots__ = ("ws_", "vs_", "idx", "tree", "n", "size")
 def __init__ (self, triples):
  self.ws_ = [t [0] for t in triples]
  self.vs_ = [t [1] for t in triples]
  self.idx = [t [2] for t in triples]
  n = len (triples)
  self.n = n
  size = 1
  while size < n:
   size <<= 1
  self.size = size
  self.tree = [- 1] * (2 * size)
  for i in range (n):
   self.tree [size + i] = i
  for i in range (size - 1, 0, - 1):
   a = self.tree [2 * i]
   b = self.tree [2 * i + 1]
   if a < 0:
    self.tree [i] = b
   elif b < 0:
    self.tree [i] = a
   else:
    self.tree [i] = a if self.vs_ [a] <= self.vs_ [b] else b
 def query (self, lo_w, hi_w):
  l = bisect_left (self.ws_, lo_w)
  r = bisect_right (self.ws_, hi_w)
  if l >= r:
   return - 1
  l += self.size
  r += self.size
  best = - 1
  tree = self.tree
  vs_ = self.vs_
  while l < r:
   if l & 1:
    p = tree [l]
    if p >= 0 and (best < 0 or vs_ [p] < vs_ [best]):
     best = p
    l += 1
   if r & 1:
    r -= 1
    p = tree [r]
    if p >= 0 and (best < 0 or vs_ [p] < vs_ [best]):
     best = p
   l >>= 1
   r >>= 1
  return best
def _swap11 (ws, vs, cap0, taken, cap, val, rounds = 40):
 cn = len (ws)
 for _ in range (rounds):
  ins = sorted ((ws [i], vs [i], i) for i in range (cn) if taken [i])
  if not ins:
   break
  seg = _SegMin (ins)
  best = None
  for j in range (cn):
   if taken [j]:
    continue
   need = ws [j] - cap
   if need <= 0:
    continue
   p = seg.query (need, ws [j])
   if p < 0:
    continue
   i = seg.idx [p]
   gain = vs [j] - vs [i]
   if gain > 0 and (best is None or gain > best [0]):
    best = (gain, i, j)
  if best is None:
   break
  _, i, j = best
  taken [i] = 0
  taken [j] = 1
  cap += ws [i] - ws [j]
  val += vs [j] - vs [i]
  for t in range (cn):
   if not taken [t] and ws [t] <= cap:
    cap -= ws [t]
    val += vs [t]
    taken [t] = 1
 return taken, cap, val
def _incumbent (ws, vs, cap0):
 cn = len (ws)
 taken, cap, val = _greedy (ws, vs, cap0)
 taken, cap, val = _swap11 (ws, vs, cap0, taken, cap, val)
 best = (bytes (taken), cap, val)
 cpw0, cpv0 = _prefix (ws, vs)
 ub0, _, _ = _lp_ub (ws, vs, cap0, cpw0, cpv0)
 if cn <= 1000 and ub0 - best [2] > best [2] // 1000:
  from safecore2 import _pair_swap
  taken, cap, val = _pair_swap (ws, vs, cap0, taken, cap, val)
  taken, cap, val = _swap11 (ws, vs, cap0, taken, cap, val, rounds = 10)
  if val > best [2]:
   best = (bytes (taken), cap, val)
 if cn >= 300 and ub0 - best [2] > best [2] // 1000:
  from safecore2 import _eject
  taken, cap, val = _eject (ws, vs, cap0, bytearray (best [0]), best [1], best [2])
  if val > best [2]:
   best = (bytes (taken), cap, val)
 if cn >= 40:
  idx = list (range (cn))
  for seed in (2654435761, 2246822519):
   order = sorted (idx, key = lambda i: ((i * seed) & 0xFFFFFFFF) / 4294967296.0 + 2.0 * (vs [i] / ws [i]) / (1.0 + vs [i] / ws [i]))
   t2, c2, v2 = _greedy (ws, vs, cap0, order)
   t2, c2, v2 = _swap11 (ws, vs, cap0, t2, c2, v2, rounds = 12)
   if v2 > best [2]:
    best = (bytes (t2), c2, v2)
 taken = bytearray (best [0])
 taken, cap, val = _swap11 (ws, vs, cap0, taken, best [1], best [2], rounds = 10)
 if val > best [2]:
  best = (bytes (taken), cap, val)
 return best [2]
def _fix_round (ws, vs, cap0, best):
 cpw, cpv = _prefix (ws, vs)
 ub, b, rem = _lp_ub (ws, vs, cap0, cpw, cpv)
 if b >= len (ws) or ub <= best:
  return None
 wb = ws [b]
 vb = vs [b]
 gap_num = cpv [b] * wb + rem * vb - best * wb
 if gap_num < 0:
  gap_num = 0
 fixed_v = 0
 fixed_w = 0
 ws2 = []
 vs2 = []
 changed = False
 for i in range (len (ws)):
  if i < b:
   if vs [i] * wb - ws [i] * vb > gap_num:
    fixed_v += vs [i]
    fixed_w += ws [i]
    changed = True
    continue
  elif i > b:
   if ws [i] * vb - vs [i] * wb > gap_num:
    changed = True
    continue
  ws2.append (ws [i])
  vs2.append (vs [i])
 if not changed:
  return None
 cap02 = cap0 - fixed_w
 best2 = best - fixed_v
 cpw2, cpv2 = _prefix (ws2, vs2)
 ub2, _, _ = _lp_ub (ws2, vs2, cap02, cpw2, cpv2)
 return fixed_v, ws2, vs2, cap02, best2, ub2
def _flip_tables (flips):
 from fractions import Fraction
 adds = [(w, v) for w, v, a in flips if a]
 rems = [(w, v) for w, v, a in flips if not a]
 adds.sort (key = lambda t: Fraction (t [1], t [0]), reverse = True)
 rems.sort (key = lambda t: Fraction (t [1], t [0]))
 adens = [Fraction (v, w) for w, v in adds]
 rdens = [Fraction (v, w) for w, v in rems]
 AW = [0]
 AV = [0]
 for w, v in adds:
  AW.append (AW [- 1] + w)
  AV.append (AV [- 1] + v)
 RW = [0]
 RV = [0]
 for w, v in rems:
  RW.append (RW [- 1] + w)
  RV.append (RV [- 1] + v)
 dens = sorted (set (adens) | set (rdens), reverse = True)
 DW = []
 DV = []
 MV = []
 MW = []
 na = len (adds)
 adens_asc = adens [:: - 1]
 for d in dens:
  ai = na - bisect_right (adens_asc, d)
  ri = bisect_left (rdens, d)
  DW.append (AW [ai] - RW [ri])
  DV.append (AV [ai] - RV [ri])
  MV.append (d.numerator)
  MW.append (d.denominator)
 DW.append (AW [- 1])
 DV.append (AV [- 1])
 MV.append (0)
 MW.append (1)
 return DW, DV, MV, MW
_LZ_DELTA = 'def _delta_dp(ws, vs, cap0, best):\n    """Exact core DP over LP-fill flips, core order, flip-LP bound\n    pruning. Returns (optimum or None, best)."""\n    cn = len(ws)\n    cpw, cpv = _prefix(ws, vs)\n    br = bisect_right\n    b = br(cpw, cap0, 1, cn + 1) - 1\n    if b >= cn:\n        return cpv[cn], best\n    base_w = cpw[b]\n    base_v = cpv[b]\n    slack = cap0 - base_w\n    need = best - base_v\n    # core order: expanding from break item\n    order = [b]\n    lo = b\n    hi = b\n    while len(order) < cn:\n        if hi + 1 < cn:\n            hi += 1\n            order.append(hi)\n        if len(order) < cn and lo - 1 >= 0:\n            lo -= 1\n            order.append(lo)\n    fdw = [0] * cn\n    fdv = [0] * cn\n    for i in range(cn):\n        if i < b:\n            fdw[i] = -ws[i]\n            fdv[i] = -vs[i]\n        else:\n            fdw[i] = ws[i]\n            fdv[i] = vs[i]\n    sw = [0]\n    sv = [0]\n    work = 0\n    for step in range(cn):\n        i = order[step]\n        wi = fdw[i]\n        vi = fdv[i]\n        na = len(sw)\n        nsw = []\n        nsv = []\n        ap = nsw.append\n        av = nsv.append\n        maxv = None\n        a = 0\n        bb = 0\n        rem_flips = [(ws[order[t]], vs[order[t]], order[t] >= b)\n                     for t in range(step + 1, cn)]\n        DW, DV, MV, MW = _flip_tables(rem_flips)\n        r_suffix = 0\n        for t in range(step + 1, cn):\n            if order[t] < b:\n                r_suffix += ws[order[t]]\n        k = len(DW) - 1\n        while a < na or bb < na:\n            if a < na and (bb >= na or sw[a] < sw[bb] + wi):\n                w = sw[a]\n                v = sv[a]\n                a += 1\n            elif bb < na and (a >= na or sw[bb] + wi < sw[a]):\n                w = sw[bb] + wi\n                v = sv[bb] + vi\n                bb += 1\n            else:\n                w = sw[a]\n                va = sv[a]\n                vb2 = sv[bb] + vi\n                v = va if va >= vb2 else vb2\n                a += 1\n                bb += 1\n            if maxv is not None and v <= maxv:\n                continue\n            maxv = v\n            if w - r_suffix > slack:\n                continue\n            C = slack - w\n            while k > 0 and DW[k] > C:\n                k -= 1\n            g = DV[k] + ((C - DW[k]) * MV[k]) // MW[k]\n            if v + g <= need:\n                continue\n            ap(w)\n            av(v)\n        sw = nsw\n        sv = nsv\n        work += len(sw)\n        if len(sw) > _DP_CAP or work > _DP_WORK:\n            return None, best\n        if sv:\n            j = br(sw, slack) - 1\n            if j >= 0:\n                cand = base_v + sv[j]\n                if cand > best:\n                    best = cand\n                    need = best - base_v\n    opt = base_v + (sv[-1] if sv else 0)\n    return (opt if opt >= best else best), best\n'
_delta_fn = None
def _delta_dp (ws, vs, cap0, best):
 global _delta_fn
 if _delta_fn is None:
  g = {"_prefix": _prefix, "_flip_tables": _flip_tables, "bisect_left": bisect_left, "bisect_right": bisect_right, "_DP_CAP": _DP_CAP, "_DP_WORK": _DP_WORK}
  exec (compile (_LZ_DELTA, "delta", "exec"), g)
  _delta_fn = g ["_delta_dp"]
 return _delta_fn (ws, vs, cap0, best)
def _bnb_seq (ws, vs, cap0, best, budget = 300000):
 cn = len (ws)
 cpw, cpv = _prefix (ws, vs)
 br = bisect_right
 si = [0]
 sw_ = [0]
 sv_ = [0]
 nodes = 0
 while si:
  i = si.pop ()
  cw = sw_.pop ()
  cv = sv_.pop ()
  nodes += 1
  if nodes > budget:
   return best, False
  rem = cap0 - cw
  ci = cpw [i]
  m = br (cpw, ci + rem, i + 1, cn + 1) - 1
  gv = cv + (cpv [m] - cpv [i])
  if gv > best:
   best = gv
  if m >= cn:
   continue
  wm = ws [m]
  if gv + (rem - (cpw [m] - ci)) * vs [m] // wm <= best:
   continue
  w = ws [i]
  if w > rem:
   si.append (i + 1)
   sw_.append (cw)
   sv_.append (cv)
   continue
  si.append (i + 1)
  sw_.append (cw)
  sv_.append (cv)
  si.append (i + 1)
  sw_.append (cw + w)
  sv_.append (cv + vs [i])
 return best, True
def solve_safe (cws, cvs, cap0, lb_core):
 base, ws, vs = _prep (cws, cvs, cap0)
 cn = len (ws)
 if cn == 0:
  return base if base >= lb_core else lb_core
 if sum (ws) <= cap0:
  r = base + sum (vs)
  return r if r >= lb_core else lb_core
 best = lb_core - base
 if best < 0:
  best = 0
 cpw, cpv = _prefix (ws, vs)
 ub, _, _ = _lp_ub (ws, vs, cap0, cpw, cpv)
 if ub <= best:
  r = base + best
  return r if r >= lb_core else lb_core
 inc = _incumbent (ws, vs, cap0)
 if inc > best:
  best = inc
 fixed_total = 0
 for _ in range (4):
  if best >= ub:
   break
  fr = _fix_round (ws, vs, cap0, best)
  if fr is None:
   break
  fixed_v, ws, vs, cap0, best, ub = fr
  fixed_total += fixed_v
  if not ws:
   break
  inc = _incumbent (ws, vs, cap0)
  if inc > best:
   best = inc
 if best >= ub or not ws:
  r = base + fixed_total + best
  return r if r >= lb_core else lb_core
 cpw, cpv = _prefix (ws, vs)
 ub, _, _ = _lp_ub (ws, vs, cap0, cpw, cpv)
 if best >= ub:
  r = base + fixed_total + best
  return r if r >= lb_core else lb_core
 opt = None
 best, done = _bnb_seq (ws, vs, cap0, best, budget = 300000)
 stack = None
 if done:
  opt = best
 if opt is None and len (ws) > 300:
  try:
   from safecore2 import _delta_dp_np
   fcap = 10000000 if len (ws) <= 2000 else 1500000
   opt, best = _delta_dp_np (ws, vs, cap0, best, fcap = fcap)
  except ImportError:
   opt = None
 if opt is None:
  opt, best = _delta_dp (ws, vs, cap0, best)
 if opt is None and len (ws) <= 8000:
  from safecore2 import _expanding_window
  opt, best = _expanding_window (ws, vs, cap0, best)
 if opt is None:
  from safecore2 import _bnb
  best, stack = _bnb (ws, vs, cap0, best)
  if stack is None:
   opt = best
 if opt is None:
  from safecore2 import _bnb
  opt, _ = _bnb (ws, vs, cap0, best, budget = 1 << 62, stack = stack)
 r = base + fixed_total + opt
 return r if r >= lb_core else lb_core
