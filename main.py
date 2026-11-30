import json,math,os
from statistics import median as m
I=os.environ['MAKEFUN_INPUT_DIR'];O=os.environ['MAKEFUN_OUTPUT_DIR']
for f in os.listdir(I):
 if f.endswith('.in'):
  d=json.load(open(os.path.join(I,f)));t=d['timestamps'];y=[math.log10(v)for v in d['values']]
  s=sorted(y);g,a,b=max(((p-q,q,p)for q,p in zip(s,s[1:])if q<=-.7),default=(0,0,0));h=(a+b)/2 if g>=.15 else None
  at,ay=zip(*[(p,q)for p,q in zip(t,y)if h is None or q>h])
  l='no_change';o=None
  if len(at)<15 or at[-1]-at[0]<14:l='insufficient_data'
  else:
   n=len(at);bs=[(at[a],m(ay[a:b]))for k in range(16)for a,b in[(k*n//16,(k+1)*n//16)]if b>a]
   bl=[c for _,c in bs];b0=m(bl[:3]);en=max(bl[-3:]);q=en-b0
   ga=max(.07,5*m([abs(bl[i+1]-bl[i])for i in range(len(bl)-1)]))
   el=[i for i,v in enumerate(ay)if v>b0+ga]
   if el:
    t0=at[el[0]];tp=at[el[0]-1]if el[0]else t0
    if len(el)<=5 and at[-1]-(tp+t0)/2<7:l='insufficient_data'
    else:
     cb=next((i for i in range(len(bl)-1)if bl[i]>b0+ga/2 and bl[i+1]>b0+ga/2),None)
     if cb is not None:
      r=max(bl[cb:])-b0
      if r>ga:
       an=bs[cb-1][0]if cb else bs[0][0]
       def c(L):
        for i in range(len(ay)-1):
         if at[i]>=an and ay[i]>L and ay[i+1]>L:return i
        return-1
       if q<.6*r:l='spike_recovery';o=at[c(b0+.5*r)]
       elif at[c(b0+.8*q)]-at[c(b0+.1*q)]>=10:
        l='sustained_rise';x1=at[c(b0+.25*q)];x2=at[c(b0+.5*q)];o=min(max(2*x1-x2,at[0]),x1)
       else:l='step_stable';o=at[c(b0+.5*q)]
  json.dump({'label':l,'onset_time':o},open(os.path.join(O,f[:-2]+'out'),'w'))
