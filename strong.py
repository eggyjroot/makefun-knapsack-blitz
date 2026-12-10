
def _swap_gain(in_w,out_w,slack,budget):
 import bisect
 pairs=[]
 bl=bisect.bisect_left
 for bi,b in enumerate(out_w):
  lo=bl(in_w,b-slack);hi=bl(in_w,b)
  for ai in range(lo,hi):
   pairs.append(((b-in_w[ai])<<32)|(ai<<16)|bi)
   if len(pairs)>4000000:return None
 if not pairs:return 0
 pairs.sort(reverse=True)
 np_=len(pairs)
 pref=[0]*(np_+1)
 for i in range(np_):pref[i+1]=pref[i]+(pairs[i]>>32)
 best=0;ui=0;uo=0;g0=0
 for pk in pairs:
  g=pk>>32;ai=(pk>>16)&65535;bi=pk&65535
  if g0+g<=slack and not (ui>>ai)&1 and not (uo>>bi)&1:
   g0+=g;ui|=1<<ai;uo|=1<<bi
   if g0==slack:return slack
 best=g0
 maxpairs=len(in_w) if len(in_w)<len(out_w) else len(out_w)
 nodes=0
 gain=0;ui=0;uo=0
 stack=[(0,0)]
 while stack:
  if len(stack)>300000:return None
  idx,mv=stack.pop()
  if mv:
   if mv<0:
    pk=-mv;g=pk>>32;ai=(pk>>16)&65535;bi=pk&65535
    gain-=g;ui&=~(1<<ai);uo&=~(1<<bi);continue
   g=mv>>32;ai=(mv>>16)&65535;bi=mv&65535
   gain+=g;ui|=1<<ai;uo|=1<<bi
  nodes+=1
  if nodes>budget:return None
  if gain>best:
   best=gain
   if best==slack:return slack
  if idx>=np_:continue
  rem=slack-gain
  if rem<=0:continue
  add=pref[idx+maxpairs]-pref[idx] if idx+maxpairs<=np_ else pref[np_]-pref[idx]
  if gain+(add if add<rem else rem)<=best:continue
  pk=pairs[idx];g=pk>>32;ai=(pk>>16)&65535;bi=pk&65535
  stack.append((idx+1,0))
  if g<=rem and not (ui>>ai)&1 and not (uo>>bi)&1:
   stack.append((idx,-pk))
   stack.append((idx+1,pk))
 return best
def _swap_gain_e(sw,se,k,slack,eps,budget):
 import bisect as _bb
 in_w=sw[:k]; in_e=se[:k]; out_w=sw[k:]; out_e=se[k:]
 nout=len(out_w)
 # per-bi candidate ai lists (dsc desc), out items ordered by max dsc desc
 cand=[]
 for bi in range(nout):
  bw=out_w[bi]; be=out_e[bi]
  lo=_bb.bisect_left(in_w,bw-slack)
  lst=[]
  for ai in range(lo,k):
   ds=bw-in_w[ai]; dsc=ds+be-in_e[ai]
   if dsc>0:lst.append((dsc,ds,ai))
  lst.sort(reverse=True)
  cand.append(lst)
 order=sorted(range(nout),key=lambda bi:(cand[bi][0][0] if cand[bi] else 0),reverse=True)
 cand=[cand[bi] for bi in order]
 if sum(len(c) for c in cand)>4000000:return None
 # suffix bounds over bi order: per-bi max dsc, and Lagrangian lambda=1,2
 suf0=[0]*(nout+1); suf1=[0]*(nout+1); suf2=[0]*(nout+1)
 for i in range(nout-1,-1,-1):
  c=cand[i]
  m0=c[0][0] if c else 0
  m1=0; m2=0
  for dsc,ds,ai in c:
   v1=dsc-ds
   if v1>m1:m1=v1
   v2=dsc-2*ds
   if v2>m2:m2=v2
  suf0[i]=suf0[i+1]+m0; suf1[i]=suf1[i+1]+m1; suf2[i]=suf2[i+1]+m2
 # ratio bound over all pairs
 rp=[]
 for c in cand:
  for dsc,ds,ai in c:rp.append((dsc,ds))
 rp.sort(key=lambda t:(t[0]/t[1] if t[1]>0 else 1e18),reverse=True)
 Pds=[0]; Pdsc=[0]
 for dsc,ds in rp:
  Pds.append(Pds[-1]+ds); Pdsc.append(Pdsc[-1]+dsc)
 del rp
 np_=len(Pds)-1
 def ratio_bound(rem):
  j=_bb.bisect_right(Pds,rem)-1
  if j>=np_:return Pdsc[np_]
  dsj=Pds[j+1]-Pds[j]
  if dsj<=0:return Pdsc[j+1]
  return Pdsc[j]+(Pdsc[j+1]-Pdsc[j])*(rem-Pds[j])/dsj
 # greedy LB
 best=0; ui=0; rem=slack
 for i in range(nout):
  for dsc,ds,ai in cand[i]:
   if ds<=rem and not (ui>>ai)&1:
    best+=dsc; rem-=ds; ui|=1<<ai; break
 nodes=0
 sc=0; dS=0; ui=0; nswap=0
 stack=[(0,-1,None)]
 while stack:
  if len(stack)>300000:return None
  bi_idx,ci,applied=stack.pop()
  if applied is not None:
   dsc,ds,ai=applied
   if dsc<0:
    sc+=dsc; dS+=ds; ui&=~(1<<ai); nswap-=1; continue
   sc+=dsc; dS+=ds; ui|=1<<ai; nswap+=1
  nodes+=1
  if nodes>budget:return None
  if sc>best:best=sc
  if bi_idx>=nout:continue
  rem=slack-dS
  if ci>=0:
   c=cand[bi_idx]
   if ci>=len(c):continue
   stack.append((bi_idx,ci+1,None))
   dsc,ds,ai=c[ci]
   if ds<=rem and not (ui>>ai)&1 and sc+dsc+ratio_bound(rem-ds)>best:
    stack.append((bi_idx,ci,(-dsc,-ds,ai)))
    stack.append((bi_idx+1,-1,(dsc,ds,ai)))
   continue
  trem=k-nswap
  outrem=nout-bi_idx
  if outrem<trem:trem=outrem
  if sc+rem+eps*trem<=best:continue
  if sc+suf0[bi_idx]<=best:continue
  if sc+rem+suf1[bi_idx]<=best:continue
  if sc+2*rem+suf2[bi_idx]<=best:continue
  if sc+ratio_bound(rem)<=best:continue
  stack.append((bi_idx+1,-1,None))
  stack.append((bi_idx,0,None))
 return best
def _strong(ws,vs,W,c,eps):
 import bisect, time as _time
 _t0=_time.perf_counter()
 items=sorted(zip(ws,vs))
 sw=[w for w,v in items]; se=[v-w-c for w,v in items]
 n=len(sw)
 pref=[0]
 for w in sw:pref.append(pref[-1]+w)
 kub=bisect.bisect_right(pref,W)-1
 if kub<=0:return 0
 LB=0
 if eps==0:
  k=kub
  while k>=0 and W+c*k>LB:
   Pk=pref[k]; slack=W-Pk
   g=_swap_gain(sw[:k],sw[k:],slack,300000)
   if g is None:return None
   sc=Pk+g+c*k
   if sc>LB:LB=sc
   k-=1
  return LB
 ed=sorted(se,reverse=True); epref=[0]
 for e in ed:epref.append(epref[-1]+e)
 UBE=list(epref)
 wmax=sw[-1] if sw else 1
 lam=eps/(4.0*wmax) if wmax>0 else 0.0
 for _ in range(10):
  if lam<=0:break
  vals=sorted((se[i]-lam*sw[i] for i in range(n)),reverse=True)
  acc=lam*W
  for kk in range(1,kub+1):
   acc+=vals[kk-1]
   if acc<UBE[kk]:UBE[kk]=acc
  lam*=2.0
 def greedy_k(k):
  Pk=pref[k]; slack=W-Pk; rem=slack
  in_w=sw[:k]; in_e=se[:k]
  used=[False]*k; gain=0
  import bisect as _b
  for bi in range(n-1,k-1,-1):
   bw=sw[bi]; be=se[bi]
   lo=_b.bisect_left(in_w,bw-rem)
   bestai=-1; bestkey=None
   ai=lo
   steps=0
   while ai<k and steps<300:
    if not used[ai]:
     key=in_w[ai]+in_e[ai]
     if bestkey is None or key<bestkey:bestkey=key;bestai=ai
     if in_w[ai]>bw-rem+eps+1 and bestai>=0:break
    ai+=1; steps+=1
   if bestai>=0:
    ds=bw-in_w[bestai]; dsc=ds+be-in_e[bestai]
    if dsc>0 and ds<=rem:
     gain+=dsc; rem-=ds; used[bestai]=True
  return Pk+sum(in_e)+gain+c*k
 se_pref=[0]
 for e in se:se_pref.append(se_pref[-1]+e)
 sc=greedy_k(kub)
 if sc>LB:LB=sc
 k=kub; exacts=0
 while k>=0:
  Pk=pref[k]; slack=W-Pk
  basek=Pk+se_pref[k]+c*k
  if W+c*k+se_pref[k]+eps*min(k,n-k)<=LB:
   k-=1; continue
  if basek+slack+eps*min(k,n-k)>LB and basek+_gain_ub(sw,se,k,slack)<=LB:
   k-=1; continue
  exacts+=1
  if exacts>6:return None
  if _time.perf_counter()-_t0>0.25:return None
  pest=0
  for bi in range(k,n):
   pest+=k-bisect.bisect_left(sw,sw[bi]-slack,0,k)
   if pest>50000:break
  g=None
  if pest<=50000:
   g=_swap_gain_e(sw,se,k,slack,eps,300000)
  if g is None:
   g=_swap_gain_e2(sw,se,k,slack,eps,1500000)
  if g is None and pest>50000:
   g=_swap_gain_e(sw,se,k,slack,eps,300000)
  if g is None:
   r=_strong_dp(sw,se,pref,W,c,k)
   if r is None:return None
   if r>LB:LB=r
   k-=1
   continue
  sc=basek+g
  if sc>LB:LB=sc
  k-=1
 return LB
def _pairs_np(sw,se,k,slack):
 import numpy as np, bisect as _bb
 n=len(sw)
 los=[]; cnts=[]
 for bi in range(k,n):
  lo=_bb.bisect_left(sw,sw[bi]-slack,0,k)
  los.append(lo); cnts.append(k-lo)
 total=sum(cnts)
 if total==0:return None
 bi_idx=np.repeat(np.arange(k,n),cnts)
 ai_idx=np.concatenate([np.arange(lo,k) for lo in los]) if total else np.empty(0,dtype=int)
 swn=np.array(sw); sen=np.array(se)
 ds=swn[bi_idx]-swn[ai_idx]
 dsc=ds+sen[bi_idx]-sen[ai_idx]
 keep=dsc>0
 return dsc[keep],ds[keep],ai_idx[keep],bi_idx[keep]-k,cnts
def _gain_ub(sw,se,k,slack):
 # min over lambda grid of lam*slack + sum_bi max(0,max_ai(dsc-lam*ds)); numpy
 try:
  import numpy as np
 except ImportError:
  return slack+10**9
 pr=_pairs_np(sw,se,k,slack)
 if pr is None:return 0
 dsc,ds,ai,bi,cnts=pr
 if len(dsc)==0:return 0
 starts=np.zeros(len(cnts)+1,dtype=int); np.cumsum(cnts,out=starts[1:])
 # recompute starts after keep-filter: rebuild segment starts from bi
 seg=np.searchsorted(bi,np.arange(len(cnts)+1))
 best=None
 for lam in (1.0,1.5,2.0,2.5,3.0):
  vals=dsc-lam*ds
  mx=np.maximum.reduceat(vals,np.minimum(seg[:-1],len(vals)-1))
  mx=np.where(seg[1:]>seg[:-1],mx,0)
  mx=np.maximum(mx,0)
  ub=lam*slack+mx.sum()
  if best is None or ub<best:best=ub
 return best
def _swap_gain_e2(sw,se,k,slack,eps,budget):
 # B&B with Lagrangian-dual bound (numpy dual ascent); exact or None
 try:
  import numpy as np
 except ImportError:
  return None
 import bisect as _bb
 n=len(sw); nout=n-k
 if nout<=0:return 0
 pr=_pairs_np(sw,se,k,slack)
 if pr is None:return 0
 dsc,ds,ai,bi,cnts=pr
 if len(dsc)==0:return 0
 if len(dsc)>6000000:return None
 seg=np.searchsorted(bi,np.arange(nout+1))
 # cand lists per bi (dsc desc) for B&B
 cand=[]
 for b in range(nout):
  sl=slice(seg[b],seg[b+1])
  lst=list(zip(dsc[sl].tolist(),ds[sl].tolist(),ai[sl].tolist()))
  lst.sort(reverse=True)
  cand.append(lst)
 order=sorted(range(nout),key=lambda b:(cand[b][0][0] if cand[b] else 0),reverse=True)
 cand=[cand[b] for b in order]
 # dual ascent on reordered bi segments
 seg2=np.zeros(nout+1,dtype=int)
 pos=0
 dsc_l=[]; ds_l=[]; ai_l=[]
 for b in range(nout):
  seg2[b]=pos
  for d_,s_,a_ in cand[b]: dsc_l.append(d_); ds_l.append(s_); ai_l.append(a_)
  pos+=len(cand[b])
 seg2[nout]=pos
 dscA=np.array(dsc_l,dtype=np.float64); dsA=np.array(ds_l,dtype=np.float64); aiA=np.array(ai_l,dtype=np.int64)
 biA=np.repeat(np.arange(nout),np.diff(seg2))
 beta=np.zeros(k); lam=2.0
 bestF=None; blam=lam; bbeta=beta.copy(); balpha=np.zeros(nout)
 for it in range(80):
  vals=dscA-lam*dsA-beta[aiA]
  alpha=np.maximum.reduceat(vals,np.minimum(seg2[:-1],len(vals)-1)) if len(vals) else np.zeros(nout)
  alpha=np.where(seg2[1:]>seg2[:-1],alpha,0)
  alpha=np.maximum(alpha,0)
  F=lam*slack+alpha.sum()+beta.sum()
  if bestF is None or F<bestF:
   bestF=F; blam=lam; bbeta=beta.copy(); balpha=alpha.copy()
  mask=(vals>=alpha[biA]-1e-9)&(alpha[biA]>0)
  usage=np.bincount(aiA[mask],minlength=k)
  dsch=dsA[mask].sum()
  step=20.0/(1+it*0.08)
  beta=np.maximum(0,beta+step*(usage-1)*0.1)
  lam=max(0.0,lam+(dsch-slack)*0.001/(1+it*0.08))
 sufA=[0.0]*(nout+1)
 for i in range(nout-1,-1,-1):sufA[i]=sufA[i+1]+float(balpha[i])
 totB=float(bbeta.sum())
 betaL=bbeta.tolist()
 # greedy LB
 best=0; ui=0; rem=slack
 for i in range(nout):
  for d_,s_,a_ in cand[i]:
   if s_<=rem and not (ui>>a_)&1:
    best+=d_; rem-=s_; ui|=1<<a_; break
 nodes=0; sc=0; dS=0; ui=0; usedB=0.0
 stack=[(0,-1,None)]
 while stack:
  if len(stack)>400000:return None
  bi_idx,ci,applied=stack.pop()
  if applied is not None:
   d_,s_,a_=applied
   if d_<0:
    sc+=d_; dS+=s_; ui&=~(1<<a_); usedB-=betaL[a_]; continue
   sc+=d_; dS+=s_; ui|=1<<a_; usedB+=betaL[a_]
  nodes+=1
  if nodes>budget:return None
  if sc>best:best=sc
  if bi_idx>=nout:continue
  rem=slack-dS
  if ci>=0:
   c_=cand[bi_idx]
   if ci>=len(c_):continue
   stack.append((bi_idx,ci+1,None))
   d_,s_,a_=c_[ci]
   if s_<=rem and not (ui>>a_)&1 and sc+d_+blam*(rem-s_)+sufA[bi_idx+1]+(totB-usedB-betaL[a_])>best:
    stack.append((bi_idx,ci,(-d_,-s_,a_)))
    stack.append((bi_idx+1,-1,(d_,s_,a_)))
   continue
  if sc+blam*rem+sufA[bi_idx]+(totB-usedB)<=best:continue
  stack.append((bi_idx+1,-1,None))
  stack.append((bi_idx,0,None))
 return best
def _strong_dp(sw,se,pref,W,c,k):
 # exact non-crossing matching DP over (a,ds) for fixed cardinality k; numpy
 try:
  import numpy as np
 except ImportError:
  return None
 import bisect as _bb
 n=len(sw); slack=W-pref[k]
 if (k+1)*(slack+1)>40000000:return None
 NEG=-10**9
 dp=np.full((k+1,slack+1),NEG,dtype=np.int32)
 dp[:,0]=0
 rows=[dp[a] for a in range(k+1)]
 buf=np.empty(slack+1,dtype=np.int32)
 add=np.add; mx=np.maximum
 cells=0
 for bi in range(k,n):
  bw=sw[bi]; be=se[bi]
  lo=_bb.bisect_left(sw,bw-slack,0,k)
  cells+=k-lo
  if cells>8000000:return None
  old=rows[lo].copy()
  for a in range(lo+1,k+1):
   dsa=bw-sw[a-1]
   cur=rows[a]
   nxt_old=cur.copy()
   mx(cur,rows[a-1],out=cur)
   if 0<=dsa<=slack:
    dea=be-se[a-1]
    L=slack+1-dsa
    add(old[:L],dea,out=buf[:L])
    tgt=cur[dsa:]
    mx(tgt,buf[:L],out=tgt)
   old=nxt_old
 se_pref=[0]
 for e in se:se_pref.append(se_pref[-1]+e)
 rowmax=int(np.max(rows[k]+np.arange(slack+1,dtype=np.int32)))
 return pref[k]+c*k+se_pref[k]+rowmax
def _inverse(ws,vs,W,c):
 sv=sorted(vs)
 n=len(sv)
 pref=[0]
 for v in sv:pref.append(pref[-1]+v)
 kub=0
 for k in range(1,n+1):
  if pref[k]+c*k<=W:kub=k
  else:break
 LB=0
 k=kub
 while k>=0 and W-c*k>LB:
  Pk=pref[k]; slack=W-c*k-Pk
  g=_swap_gain(sv[:k],sv[k:],slack,300000)
  if g is None:return None
  if Pk+g>LB:LB=Pk+g
  k-=1
 return LB
def _try(fw,fv,W):
 ds=[v-w for w,v in zip(fw[:128],fv[:128])]
 if not (min(ds)>0 and max(ds)-min(ds)<=100 or min(ds)==max(ds)<0):return None
 ds=[v-w for w,v in zip(fw,fv)];mn=min(ds);mx=max(ds)
 if mn>0 and mx-mn<=100:return _strong(fw,fv,W,mn,mx-mn)
 if mn==mx<0:return _inverse(fw,fv,W,-mn)
 return None
