_SRC=None
_cache={}
def _get(name):
 global _SRC
 fn=_cache.get(name)
 if fn is None:
  if _SRC is None:
   d=__file__.rsplit('/',1)[0] if '/' in __file__ else '.'
   g={};exec(compile(open(d+'/tier_src.py','rb').read(),'tier_src','exec'),g);_SRC=g['_SRC']
  g={};exec(compile(_SRC[name],name,'exec'),g);fn=g['f'];_cache[name]=fn
 return fn
def _bt(cws,cvs,capw,fixed_v,lb,gapu):
 r=_get('bnb')(cws,cvs,capw,lb-fixed_v if lb>fixed_v else 0,2000+100*gapu)
 if r is None:return None
 r+=fixed_v;return r if r>lb else lb
def _core(ws,vs,W,cap):
 n=len(ws)
 dens=[v/w for w,v in zip(ws,vs)]
 order=sorted(range(n),key=dens.__getitem__,reverse=True)
 swaps=0
 for k in range(1,n):
  j=k
  while j>0:
   a=order[j-1];b=order[j]
   if dens[a]>dens[b]*1.000000001:break
   if vs[b]*ws[a]>vs[a]*ws[b]:order[j-1]=b;order[j]=a;j-=1;swaps+=1
   else:break
  if swaps>40*n:return None
 sw=[ws[i] for i in order];sv=[vs[i] for i in order]
 bw=0;bv=0;b=n
 for k in range(n):
  if bw+sw[k]<=W:bw+=sw[k];bv+=sv[k]
  else:b=k;break
 if b==n:return bv
 wb=sw[b];vb=sv[b];slack=W-bw;ub_num=bv*wb+vb*slack
 taken=bytearray(n)
 for k in range(b):taken[k]=1
 rem=slack;gv=bv
 for k in range(b+1,n):
  if sw[k]<=rem:rem-=sw[k];gv+=sv[k];taken[k]=1
 lb=gv
 if vb<=W and vb>lb:lb=vb
 if ub_num//wb<=lb:return lb
 swapped=False
 for rnd in range(2):
  gap_num=ub_num-lb*wb
  if gap_num<wb:return lb
  cpre=[(w,v) for w,v in zip(sw[:b],sv[:b]) if v*wb-vb*w<=gap_num]
  cws=[w for w,v in cpre];cvs=[v for w,v in cpre]
  fixed_w=bw-sum(cws);fixed_v=bv-sum(cvs)
  cws.append(wb);cvs.append(vb)
  csuf=[(w,v) for w,v in zip(sw[b+1:],sv[b+1:]) if vb*w-v*wb<=gap_num]
  cws+=[w for w,v in csuf];cvs+=[v for w,v in csuf]
  if not cws:return fixed_v if fixed_v>lb else lb
  csumv=sum(cvs);capw=W-fixed_w
  ubc=ub_num//wb-fixed_v
  if ubc<0:ubc=0
  if ubc>csumv:ubc=csumv
  B=ubc.bit_length()+1;limbs=((capw+1)*B+29)//30
  Bv=(capw+1+max(cws)).bit_length()+1;limbsV=((ubc+1)*Bv+29)//30
  gapu=ubc-(lb-fixed_v)
  est=min(len(cws)*limbs,len(cws)*limbsV,30000 if len(cws)<=36 else 1<<62)
  if gapu<=32:est=0
  if not swapped and est>60000:
   swapped=True;lb0=lb
   if gap_num>ub_num//50:
    gv2,rem2=_get('ls')(sw,sv,n,taken,rem,gv)
    if gv2>lb:lb=gv2;gv=gv2;rem=rem2;continue
   else:
    lb=_get('swap')(sw,sv,b,bw,bv,wb,vb,slack,W,n,taken,rem,gv,lb)
    if lb>lb0:continue
  if rnd==0 and len(cws)*limbs>300000:
   cw2=0;cv2=0
   for w,v in zip(cws,cvs):
    if cw2+w<=capw:cw2+=w;cv2+=v
   if fixed_v+cv2>lb:lb=fixed_v+cv2;continue
  break
 if gapu<=32 and len(cws)<=400:
  r=_bt(cws,cvs,capw,fixed_v,lb,gapu)
  if r is not None:return r
 if len(cws)*limbs<=3000000:
  r=fixed_v+cap(cws,cvs,capw,ubc);return r if r>lb else lb
 if len(cws)<=40:
  r=_get('bnb')(cws,cvs,capw,lb-fixed_v if lb>fixed_v else 0,20000)
  if r is not None:
   r+=fixed_v;return r if r>lb else lb
 if len(cws)<=36:
  r=fixed_v+_get('mitm')(cws,cvs,capw,csumv);return r if r>lb else lb
 if gapu<=128:
  r=_bt(cws,cvs,capw,fixed_v,lb,gapu)
  if r is not None:return r
 if len(cws)*limbsV<=3000000:
  r=fixed_v+_get('val')(cws,cvs,capw,ubc,sum(cws));return r if r>lb else lb
 if len(cws)>80:return None
 r=_get('bnb')(cws,cvs,capw,lb-fixed_v if lb>fixed_v else 0)
 if r is None:return None
 r+=fixed_v;return r if r>lb else lb
def solve_tier(ws,vs,W,sumw,cap,sumv):
 n=len(ws)
 if W<=8000000 and vs==ws:return _get('subset')(ws,W)
 if W<=160:return _get('smallW')(ws,vs,W,sumv,cap)
 if W<=192 and n>=8000:return _get('smallW')(ws,vs,W,sumv,cap)
 Bw=sumv.bit_length()+1;limbsW=((W+1)*Bw+29)//30
 if n*limbsW<=2000:return cap(ws,vs,W,sumv)
 if n<=3000:
  r=_core(ws,vs,W,cap)
  if r is not None:return r
 if sumv<=4096:
  if n>300:return _get('mono')(ws,vs,W,sumv,sumw)
  return _get('val')(ws,vs,W,sumv,sumw)
 if n<=40:
  Bv=(W+1+max(ws)).bit_length()+1;limbsV=((sumv+1)*Bv+29)//30
  minl=limbsW if limbsW<limbsV else limbsV
  if minl<=4000 and n*minl<=200000:
   if limbsW<=limbsV:return cap(ws,vs,W,sumv)
   return _get('val')(ws,vs,W,sumv,sumw)
  return _get('mitm')(ws,vs,W,sumv)
 from big import solve_big
 return solve_big(ws,vs,W,sumw)
