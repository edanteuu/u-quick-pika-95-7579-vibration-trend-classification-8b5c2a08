import json,os
from statistics import median as m
def f(t,y):
 t,y=zip(*([x for x in zip(t,y)if x[1]>.2]or zip(t,y)));n=len(t)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 q=n//15;B=[m(y[i:i+q])for i in range(0,n,q)];b=m(B[:3]);e=m(B[-3:])/b
 k=len(B)-1;c=next((i for i in range(k)if B[i]>b*1.084<B[i+1]),k);r=max(B[c:])/b
 X=lambda L:next((i for i in range(max((c-1)*q,1),n)if y[i]>L<m(y[i:i+5])),n-1)
 T=lambda i:(t[i-1]+t[i])/2
 p=max(y[-6:]);i=X((b*p)**.5)
 if p>b*1.175 and 1<n-i<7 and t[-1]-T(i)<7:return'insufficient_data',None
 L=b*r**.5;R=sum(1 for i in range(k+1)if B[i]>L>=B[i-1]and B[i-2]<=L)
 if r<1.176 or e<r**.6:return('spike_recovery',T(X(L)))if R<2 and r>1.25 else('no_change',None)
 u=T(X(b*e**.25));h=X(b*e**.5);w=T(h);v=T(X(b*e**.75))
 if v-u<6:return'step_stable',w
 i=h
 while i>1 and m(y[i:i+5])>b*e**.05:i-=1
 return'sustained_rise',max(T(i)-3,2*u-w,t[0])
for F in os.listdir('/input'):
 d=json.load(open('/input/'+F));l,o=f(d['timestamps'],d['values'])
 json.dump({'label':l,'onset_time':o},open('/output/'+F[:-2]+'out','w'))
