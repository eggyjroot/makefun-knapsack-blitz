import os,sys
sys.dont_write_bytecode=1
_cc={}
def _cap(ws,vs,W,ub):
 B=ub.bit_length()+1
 c=_cc.get((W,B))
 if c is None:
  r=(1<<((W+1)*B))//((1<<B)-1)
  c=(r,r<<(B-1),(1<<((W+1)*B))-1,{})
  if len(_cc)<4096:_cc[(W,B)]=c
 r,H,kp,ac=c;g=ac.get;Bm=B-1;dp=0
 for w,v in zip(ws,vs):
  k=(w<<64)|v if v<18446744073709551616 else (w,v)
  e=g(k)
  if e is None:
   sh=w*B;e=(sh,(v*r)&(kp^((1<<sh)-1)));ac[k]=e
  sh,ad=e;cd=(dp<<sh)+ad;m=(cd+H-dp)&H;dp^=(dp^cd)&(m-(m>>Bm))
 return (dp>>(W*B))&((1<<B)-1)
swar_cap=_cap
def _mitm(ws,vs,W):
 h=len(ws)//2
 def sub(a,b):
  s=[(0,0)]
  for w,v in zip(a,b):s+=[(x+w,y+v) for x,y in s if x+w<=W]
  return s
 A=sub(ws[:h],vs[:h]);B=sub(ws[h:],vs[h:])
 B.sort()
 bw=[];bv=[];mx=-1
 for w,v in B:
  if v>mx:bw.append(w);bv.append(v);mx=v
 best=0
 for w,v in A:
  r=W-w;lo=0;hi=len(bw)
  while lo<hi:
   m=(lo+hi)//2
   if bw[m]<=r:lo=m+1
   else:hi=m
  c=v+bv[lo-1]
  if c>best:best=c
 return best
_tier=None
def solve_case(ws,vs,W):
 if ws and min(ws)>0 and max(ws)<=W and min(vs)>0:
  fw=ws;fv=vs;base=0
 else:
  base=0;fw=[];fv=[]
  for w,v in zip(ws,vs):
   if w==0:
    if v>0:base+=v
   elif 0<w<=W and v>0:fw.append(w);fv.append(v)
  if not fw:return base
 sw=sum(fw);sv=sum(fv)
 if sw<=W:return base+sv
 B=sv.bit_length()+1
 if len(fw)*(((W+1)*B+29)//30)<=4000:return base+_cap(fw,fv,W,sv)
 if len(fw)<=22:return base+_mitm(fw,fv,W)
 global _tier
 if _tier is None:
  d=__file__.rsplit('/',1)[0] if '/' in __file__ else '.'
  g={'__file__':d+'/tier.py'}
  try:
   import marshal,importlib.util
   b=open(d+'/tier.pyc','rb').read()
   if b[:4]!=importlib.util.MAGIC_NUMBER:raise ValueError
   exec(marshal.loads(b[16:]),g)
  except Exception:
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
