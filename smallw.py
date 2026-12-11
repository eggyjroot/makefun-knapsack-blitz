def _smallw(ws,vs,W,cap):
 if len(ws)>400:
  from heapq import heapify,heapreplace
  buckets=[[] for _ in range(W+1)];thr=[0]*(W+1);ks=[0]*(W+1);seen=[]
  for w,v in zip(ws,vs):
   if v<=thr[w]:continue
   b=buckets[w];lb_=len(b)
   if lb_==0:ks[w]=W//w;seen.append(w)
   if lb_<ks[w]:
    b.append(v)
    if lb_+1==ks[w]:heapify(b);thr[w]=b[0]
   else:heapreplace(b,v);thr[w]=b[0]
  bws=[];bvs=[]
  for w in seen:
   b=buckets[w];b.sort();L=len(b);i=0
   while i<L:
    j=i+1
    while j<L and b[j]==b[i]:j+=1
    c=j-i;v=b[i]
    if c<3:bws+=[w]*c;bvs+=[v]*c
    else:
     t=1
     while c:
      tt=t if t<c else c;bws.append(w*tt);bvs.append(v*tt);c-=tt;t<<=1
    i=j
  return cap(bws,bvs,W,sum(bvs))
 return cap(ws,vs,W,sum(vs))
