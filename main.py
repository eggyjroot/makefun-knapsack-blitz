import os,sys
sys.dont_write_bytecode=1
_LZ="""
def _frontier(ws,vs,W,VB):
 mask=(1<<VB)-1;lim=(W+1)<<VB;subs=[0]
 for w,v in zip(ws,vs):
  d=(w<<VB)|v
  subs+=[s+d for s in subs]
  subs.sort()
  mx=-1
  subs=[x for x in subs if x<lim and (v2:=x&mask)>mx and (mx:=v2) is not None]
 return subs
def _enum(ws,vs,W):
 subs=[(0,0)]
 for w,v in zip(ws,vs):
  if v>0 or w<0:subs+=[(x+w,y+v) for x,y in subs]
 return max(y for x,y in subs if x<=W)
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
_lz=None
_cc={}
def _cap(ws,vs,W,ub):
 B=ub.bit_length()+1
 ck=(W<<7)|B if B<128 else (W,B)
 c=_cc.get(ck)
 if c is None:
  r=(1<<((W+1)*B))//((1<<B)-1)
  c=(r,r<<(B-1),(1<<((W+1)*B))-1,{},{})
  if len(_cc)<4096:_cc[ck]=c
 r,H,kp,wc,ac=c;g=ac.get;Bm=B-1;dp=0;sm=(W+1)*B<=8192
 for w,v in zip(ws,vs):
  k=(w<<64)|v if v<18446744073709551616 else (w,v)
  e=g(k)
  if e is None:
   sh=w*B
   if sm:e=(sh,(v*r)&(kp^((1<<sh)-1)))
   else:
    m2=wc.get(w)
    if m2 is None:m2=kp^((1<<sh)-1);wc[w]=m2
    e=(sh,(v*r)&m2)
   ac[k]=e
  sh,ad=e;cd=(dp<<sh)+ad;m=(cd+H-dp)&H;dp^=(dp^cd)&(m-(m>>Bm))
 return (dp>>(W*B))&((1<<B)-1)
swar_cap=_cap

_lz2=None
def _strong_try(fw,fv,W):
 global _lz2
 ds=[v-w for w,v in zip(fw[:128],fv[:128])]
 if not (min(ds)>0 and max(ds)-min(ds)<=100 or min(ds)==max(ds)<0):return None
 if _lz2 is None:
  import strong as _st;_lz2=_st
 return _lz2._try(fw,fv,W)

_tier=None
def solve_case(ws,vs,W):
 global _lz,_tier
 n=len(ws)
 if n==0:return 0
 mnw=min(ws)
 if n<=6 and mnw<0:
  if _lz is None:_lz={};exec(compile(_LZ,'lz','exec'),_lz)
  return _lz['_enum'](ws,vs,W)
 sw=sum(ws)
 if sw<=W and mnw>=0:
  return sum(vs) if min(vs)>=0 else sum(v for v in vs if v>0)
 if mnw>0:
  base=0
  if max(ws)<=W and min(vs)>0:fw=ws;fv=vs;sv=sum(vs)
  else:
   fw=[];fv=[];sw=0;sv=0
   for w,v in zip(ws,vs):
    if w<=W and v>0:fw.append(w);fv.append(v);sw+=w;sv+=v
   if not fw:return 0
   if sw<=W:return sv
 else:
  if mnw<0 and n<=20:
   if _lz is None:_lz={};exec(compile(_LZ,'lz','exec'),_lz)
   return _lz['_enum'](ws,vs,W)
  base=0
  if mnw<0:
   for w,v in zip(ws,vs):
    if w<0 and v>0:base+=v;W-=w
  fw=[];fv=[];sw=0;sv=0
  for w,v in zip(ws,vs):
   if v>0:
    if w==0:base+=v
    elif 0<w<=W:fw.append(w);fv.append(v);sw+=w;sv+=v
  if not fw:return base
  if sw<=W:return base+sv
 m=len(fw)
 if m>=200 and W>50000:
  r=_strong_try(fw,fv,W)
  if r is not None:return base+r
 B=sv.bit_length()+1
 if m*(W+1)*B<=(3600000 if m<=30 else 120000):return base+_cap(fw,fv,W,sv)
 if m<=10:
  subs=[(0,0)]
  for w,v in zip(fw,fv):subs+=[(x+w,y+v) for x,y in subs if x+w<=W]
  return base+max(y for x,y in subs)
 if m<=30:
  if _lz is None:_lz={};exec(compile(_LZ,'lz','exec'),_lz)
  return base+_lz['_mitm'](fw,fv,W)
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
 nums=tuple(map(int,data.split()))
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
