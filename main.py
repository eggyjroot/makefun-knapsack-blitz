import os,sys
sys.dont_write_bytecode=1
_cc={}
def _cap(ws,vs,W,ub):
 B=ub.bit_length()+1;ck=(W<<7)|B if B<128 else(W,B);c=_cc.get(ck)
 if c is None:
  s=(W+1)*B;r=(1<<s)//((1<<B)-1);c=(r,r<<(B-1),(1<<s)-1,{},{});_cc[ck]=c
  if len(_cc)>4096:del _cc[ck]
 r,H,kp,wc,ac=c;Bm=B-1;dp=0
 if (W+1)*B<=8192:
  for w,v in zip(ws,vs):
   if w<=W and v:
    sh=w*B;cd=(dp<<sh)+((v*r)&(kp^((1<<sh)-1)));m=(cd+H-dp)&H;dp^=(dp^cd)&(m-(m>>Bm))
 else:
  for w,v in zip(ws,vs):
   if w<=W and v:
    k=(w<<64)|v if v<18446744073709551616 else(w,v)
    try:sh,ad=ac[k]
    except KeyError:
     sh=w*B;m2=wc.get(w)
     if m2 is None:m2=kp^((1<<sh)-1);wc[w]=m2
     ad=(v*r)&m2;ac[k]=(sh,ad)
    cd=(dp<<sh)+ad;m=(cd+H-dp)&H;dp^=(dp^cd)&(m-(m>>Bm))
 return(dp>>(W*B))&((1<<B)-1)
swar_cap=_cap
def _enum(ws,vs,W):
 subs=[(0,0)]
 for w,v in zip(ws,vs):
  if v and w<=W:subs+=[(x+w,y+v) for x,y in subs if x+w<=W]
 return max(y for x,y in subs)
_mitm=None
_smallw=None
_tier=None
_lz2=None
def _strong_try(fw,fv,W):
 global _lz2
 ds=[v-w for w,v in zip(fw[:128],fv[:128])]
 if not (min(ds)>0 and max(ds)-min(ds)<=100 or min(ds)==max(ds)<0):return None
 if _lz2 is None:
  import strong as _st;_lz2=_st
 return _lz2._try(fw,fv,W)
def solve_case(ws,vs,W):
 n=len(ws);sw=sum(ws)
 if sw<=W:return sum(vs)
 if n<=12:
  sv=sum(vs);B=sv.bit_length()+1
  if n<=5 or(n<=9 and W<=24)or(n==6 and B>=16):return _enum(ws,vs,W)
  if n*(W+1)*B<=3600000:return _cap(ws,vs,W,sv)
 if n<=48:
  base=0;fw=None
  if ws and min(ws)>0 and min(vs)>0:
   sw=sum(ws);sv=sum(vs)
   if sw<=W:return sv
   if max(ws)<=W:fw=ws;fv=vs
  if fw is None:
   fw=[];fv=[];sw=0;sv=0;fa=fw.append;fb=fv.append
   for w,v in zip(ws,vs):
    if w==0:
     if v>0:base+=v
    elif w<=W and v>0:fa(w);fb(v);sw+=w;sv+=v
   if not fw:return base
   if sw<=W:return base+sv
 elif min(ws)>0:
  base=0
  if max(ws)<=W and min(vs)>=0:fw=ws;fv=vs;sv=None
  else:
   fw=[];fv=[];sw=0;sv=0;fa=fw.append;fb=fv.append
   for w,v in zip(ws,vs):
    if w<=W and v>0:fa(w);fb(v);sw+=w;sv+=v
   if not fw:return 0
   if sw<=W:return sv
 else:
  base=0;fw=[];fv=[];fa=fw.append;fb=fv.append
  for w,v in zip(ws,vs):
   if w==0:
    if v>0:base+=v
   elif 0<w<=W and v>0:fa(w);fb(v)
  if not fw:return base
  sv=sum(fv);sw=sum(fw)
  if sw<=W:return base+sv
 m=len(fw)
 if m>=200 and W>50000:
  r=_strong_try(fw,fv,W)
  if r is not None:return base+r
 if W<=160 and m>30 and min(fw)>0:
  global _smallw
  if _smallw is None:
   d=__file__.rsplit('/',1)[0] if '/' in __file__ else '.'
   g={}
   exec(compile(open(d+'/smallw.py','rb').read(),'smallw','exec'),g);_smallw=g['_smallw']
  return base+_smallw(fw,fv,W,_cap)
 if sv is None:sv=sum(fv)
 B=sv.bit_length()+1
 if m*(W+1)*B<=(3600000 if m<=30 else 120000):return base+_cap(fw,fv,W,sv)
 if m<=10:return base+_enum(fw,fv,W)
 if m<=30:
  global _mitm
  if _mitm is None:
   d=__file__.rsplit('/',1)[0] if '/' in __file__ else '.'
   exec(compile(open(d+'/mitmsrc.py','rb').read(),'mitm','exec'),globals())
  return base+_mitm(fw,fv,W)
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
