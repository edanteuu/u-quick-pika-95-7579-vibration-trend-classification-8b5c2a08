import json,os,math
from statistics import median as m
def f(t,y):
 t,y=zip(*([(p,q)for p,q in zip(t,y)if q>-.75]or zip(t,y)));n=len(t)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 B=[m(y[k*n//15:(k+1)*n//15])for k in range(15)];b=m(B[:3]);e=m(B[-3:])-b
 p=max(y[-6:]);z=b+.5*(p-b);R=[i for i in range(n)if y[i]>z and t[i]>t[-1]-9]
 if R and 1<len(R)<6 and y[-1]>z and t[-1]-(t[R[0]-1]+t[R[0]])/2<7 and p-b>.07:return'insufficient_data',None
 c=next((i for i in range(14)if B[i]>b+.07/2<B[i+1]),14);r=max(B[c:])-b
 if r<=.07:return'no_change',None
 X=lambda L:next((t[i]for i in range(max(c-1,0)*n//15,n)if y[i]>L<m(y[i:i+5])),t[-1])
 if e<.6*r:return'spike_recovery',X(b+.5*r)
 u=X(b+.25*e);w=X(b+.5*e)
 if w-u>=4:return'sustained_rise',max(2*u-w,t[0])
 return'step_stable',w
for F in os.listdir('/input'):
 d=json.load(open('/input/'+F));l,o=f(d['timestamps'],[*map(math.log10,d['values'])])
 json.dump({'label':l,'onset_time':o},open('/output/'+F[:-2]+'out','w'))
