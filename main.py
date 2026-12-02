import json,os
from statistics import median as m
def f(t,y):
 t,y=zip(*([x for x in zip(t,y)if x[1]>.178]or zip(t,y)));n=len(t)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 q=n//15;B=[m(y[i:i+q])for i in range(0,n,q)];b=m(B[:3]);e=m(B[-3:])/b
 c=next((i for i in range(len(B)-1)if B[i]>b*1.084<B[i+1]),len(B)-1);r=max(B[c:])/b
 X=lambda L:next((i for i in range(max(c-1,0)*q or 1,n)if y[i]>L<m(y[i:i+5])),n-1)
 T=lambda i:(t[i-1]+t[i])/2
 p=max(y[-6:]);i=X((b*p)**.5)
 if p>b*1.175 and 1<n-i<7 and t[-1]-T(i)<7:return'insufficient_data',None
 if r<=1.175:return'no_change',None
 u=T(X(b*e**.25));w=T(X(b*e**.5))
 if e<r**.6:return'spike_recovery',T(X(b*r**.5))
 if w-u<4:return'step_stable',w
 return'sustained_rise',max(2*u-w,t[0])
for F in os.listdir('/input'):
 d=json.load(open('/input/'+F));l,o=f(d['timestamps'],d['values'])
 json.dump({'label':l,'onset_time':o},open('/output/'+F[:-2]+'out','w'))
