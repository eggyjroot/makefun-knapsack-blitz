from _bisect import bisect_right as _br
def _frontier(ws,vs,W,VB):
 mask=(1<<VB)-1;lim=(W+1)<<VB;subs=[0]
 for w,v in zip(ws,vs):
  d=(w<<VB)|v
  subs+=[s+d for s in subs]
  subs.sort()
  mx=-1
  subs=[x for x in subs if x<lim and (v2:=x&mask)>mx and (mx:=v2) is not None]
 return subs
def _mitmfull(ws,vs,W):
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
def _mitm(ws,vs,W):
 n=len(ws)
 dens=[v/w for w,v in zip(ws,vs)]
 order=sorted(range(n),key=dens.__getitem__,reverse=True)
 sd=[dens[i] for i in order]
 if n>1 and (sd[-1]<=0 or max(sd[k+1]/sd[k] for k in range(n-1))>1.0-1e-12):
  for k in range(1,n):
   j=k
   while j>0 and vs[order[j]]*ws[order[j-1]]>vs[order[j-1]]*ws[order[j]]:
    order[j-1],order[j]=order[j],order[j-1];j-=1
 sw=[ws[i] for i in order];sv=[vs[i] for i in order]
 pw=[0]*(n+1);pv=[0]*(n+1)
 for i in range(n):pw[i+1]=pw[i]+sw[i];pv[i+1]=pv[i]+sv[i]
 b=_br(pw,W)-1
 if b>=n:return pv[n]
 wb=sw[b];vb=sv[b];slack=W-pw[b]
 ub=(pv[b]*wb+vb*slack)//wb
 lb=pv[b];rem=slack
 for k in range(b+1,n):
  if sw[k]<=rem:rem-=sw[k];lb+=sv[k]
 if wb<=W and vb>lb:lb=vb
 if lb>=ub:return lb
 gap_num=pv[b]*wb+vb*slack-lb*wb
 cws=[];cvs=[];fw=0;fv=0
 for i in range(b):
  if sv[i]*wb-sw[i]*vb<=gap_num:cws.append(sw[i]);cvs.append(sv[i])
  else:fw+=sw[i];fv+=sv[i]
 cws.append(wb);cvs.append(vb)
 for i in range(b+1,n):
  if sw[i]*vb-sv[i]*wb<=gap_num:cws.append(sw[i]);cvs.append(sv[i])
 if len(cws)>22:return _mitmfull(ws,vs,W)
 return fv+_mitmfull(cws,cvs,W-fw)
