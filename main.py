import os,sys
sys.dont_write_bytecode=1
_cc={}
def _cap(ws,vs,W,ub):
 B=ub.bit_length()+1
 ck=(W<<7)|B if B<128 else (W,B)
 c=_cc.get(ck)
 if c is None:
  r=(1<<((W+1)*B))//((1<<B)-1)
  c=(r,r<<(B-1),(1<<((W+1)*B))-1,{},{})
  if len(_cc)<4096:_cc[ck]=c
 r,H,kp,wc,ac=c;wg=wc.get;ag=ac.get;Bm=B-1;dp=0
 for w,v in zip(ws,vs):
  if v<1073741824:
   k=(w<<30)|v;e=ag(k)
   if e is None:
    m2=wg(w)
    if m2 is None:
     sh=w*B;m2=(sh,kp^((1<<sh)-1));wc[w]=m2
    sh,mp=m2;e=(sh,(v*r)&mp);ac[k]=e
   sh,ad=e
  else:
   sh=w*B;ad=(v*r)&(kp^((1<<sh)-1))
  cd=(dp<<sh)+ad;m=(cd+H-dp)&H;dp^=(dp^cd)&(m-(m>>Bm))
 return (dp>>(W*B))&((1<<B)-1)
swar_cap=_cap
_MITM_SRC="""
from _bisect import bisect_right as _br
def _frontier(ws,vs,W,VB):
 mask=(1<<VB)-1;lim=(W+1)<<VB;subs=[0]
 for w,v in zip(ws,vs):
  d=(w<<VB)|v
  subs+=[s+d for s in subs]
  subs.sort()
  lo=_br(subs,lim-1)
  if lo<len(subs):del subs[lo:]
  mx=-1
  subs=[x for x in subs if (v2:=x&mask)>mx and (mx:=v2) is not None]
 return subs
def _mitm(ws,vs,W):
 n=len(ws);sv=sum(vs);VB=sv.bit_length();mask=(1<<VB)-1
 order=sorted(range(n),key=ws.__getitem__,reverse=True)
 rs=[v/w for w,v in zip(ws,vs)]
 if max(rs)<min(rs)*1.5:ia=order[:n//2];ib=order[n//2:]
 else:ia=order[0::2];ib=order[1::2]
 B=_frontier([ws[i] for i in ib],[vs[i] for i in ib],W,VB)
 A=_frontier([ws[i] for i in ia],[vs[i] for i in ia],W,VB)
 best=0;j=len(B)-1
 for x in A:
  lim=(W-(x>>VB)+1)<<VB
  while B[j]>=lim:j-=1
  c=(x&mask)+(B[j]&mask)
  if c>best:best=c
 return best
"""
_mitm=None
def _get_mitm():
 global _mitm
 if _mitm is None:
  g={}
  exec(compile(_MITM_SRC,'mitm','exec'),g)
  _mitm=g['_mitm']
 return _mitm
_tier=None
def solve_case(ws,vs,W):
 n=len(ws)
 if n<=48:
  base=0;fw=[];fv=[];sw=0;sv=0
  for w,v in zip(ws,vs):
   if w==0:
    if v>0:base+=v
   elif w<=W and v>0:
    fw.append(w);fv.append(v);sw+=w;sv+=v
  if not fw:return base
  if sw<=W:return base+sv
 elif min(ws)>0:
  base=0;sw=sum(ws)
  if sw<=W:return sum(vs)
  mnv=min(vs)
  if mnv>=0 and max(ws)<=W:
   fw=ws;fv=vs;sv=sum(vs)
  elif mnv>=0:
   sn=200 if n>200 else n
   frac=sum(1 for w in ws[:sn] if w<=W)/sn
   if frac>0.4:
    from itertools import compress
    keep=list(map(W.__ge__,ws))
    fw=list(compress(ws,keep));fv=list(compress(vs,keep))
    if fv and min(fv)==0:
     keep=list(map((0).__lt__,fv))
     fw=list(compress(fw,keep));fv=list(compress(fv,keep))
   else:
    pr=[(w,v) for w,v in zip(ws,vs) if w<=W and v>0]
    fw=[w for w,v in pr];fv=[v for w,v in pr]
   if not fw:return 0
   sv=sum(fv);sw=sum(fw)
   if sw<=W:return sv
  else:
   fw=[];fv=[]
   for w,v in zip(ws,vs):
    if w<=W and v>0:fw.append(w);fv.append(v)
   if not fw:return 0
   sv=sum(fv);sw=sum(fw)
   if sw<=W:return sv
 else:
  base=0;fw=[];fv=[]
  for w,v in zip(ws,vs):
   if w==0:
    if v>0:base+=v
   elif 0<w<=W and v>0:fw.append(w);fv.append(v)
  if not fw:return base
  sv=sum(fv);sw=sum(fw)
  if sw<=W:return base+sv
 B=sv.bit_length()+1
 if len(fw)*(((W+1)*B+29)//30)<=4000:return base+_cap(fw,fv,W,sv)
 if len(fw)<=10:
  subs=[(0,0)]
  for w,v in zip(fw,fv):subs+=[(x+w,y+v) for x,y in subs if x+w<=W]
  return base+max(y for x,y in subs)
 if len(fw)<=22:return base+_get_mitm()(fw,fv,W)
 global _tier
 if _tier is None:
  d=__file__.rsplit('/',1)[0] if '/' in __file__ else '.'
  g={'__file__':d+'/tier.py'}
  exec(compile(open(d+'/tier.py','rb').read(),'tier','exec'),g)
  _tier=g
 return base+_tier['solve_tier'](fw,fv,W,sw,_cap,sv)
def main():
 d=os.environ.get('MAKEFUN_INPUT_DIR')or'/input'
 o=os.environ.get('MAKEFUN_OUTPUT_DIR')or'/output'
 try:fs=os.listdir(d)
 except OSError:fs=[]
 if fs:
  nm=next((f for f in fs if f.endswith('.in')),fs[0])
  data=open(d+'/'+nm,'rb').read()
 else:
  data=sys.stdin.buffer.read();nm=''
 nums=list(map(int,data.split()))
 res=[]
 if nums:
  i=1
  for _ in range(nums[0]):
   N=nums[i];W=nums[i+1];i+=2;e=i+2*N
   res.append('0' if N==0 else str(solve_case(nums[i:e:2],nums[i+1:e:2],W)))
   i=e
 out=('\n'.join(res)+'\n')if res else ''
 b=out.encode()
 if nm:
  p=o+'/'+nm.rsplit('.',1)[0]+'.out'
  try:fd=os.open(p,os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
  except OSError:
   os.makedirs(o,exist_ok=True)
   fd=os.open(p,os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
  os.write(fd,b);os.close(fd)
 else:os.write(1,b)
 os._exit(0)
if __name__=='__main__':main()
