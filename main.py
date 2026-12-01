import json as j,os,math
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
os.makedirs(O,exist_ok=True)
def m(a):
 s=sorted(a);l=len(s);return(s[l//2]+s[~l//2])/2
f=[x for x in os.listdir(I)if'.in'in x][0]
d=j.load(open(I+'/'+f));t=d['timestamps'];v=d['values'];y=[*map(math.log10,v)];n=len(y);s=sorted(y);g=0.;q=-1
for i in range(1,n-6):
 if s[i+1]-s[i]>g:g,q=s[i+1]-s[i],i
Q=lambda:[(a,b)for a,b in zip(t,y)if b>h]
p=list(zip(t,y))
if g>=.15 and q>=0:
 h=(s[q]+s[q+1])/2
 if g>=.75:p=Q()
 else:
  A=-1e18;B=1e18
  for a,b in zip(t,y):
   if b<=s[q]and a>A:A=a
   if b>s[q]and a<B:B=a
  c=sum(a>B for a,b in zip(t,y)if b<=s[q]);d=sum(a<A for a,b in zip(t,y)if b>s[q])
  if c>=3 and d>=3:p=Q()
yy=[b for _,b in p]
k=[i for i in range(len(yy))if abs(yy[i]-m(yy[max(0,i-2):i+3]))<=.35]
p=[p[i]for i in k];tt=[a for a,_ in p];yy=[b for _,b in p];n=len(p)
ys=[m(yy[max(0,i-3):i+4])for i in range(n)]
L='no_change';o=None
if n<15 or tt[-1]-tt[0]<14:L='insufficient_data'
else:
 A=[[0.]*(n+1)for _ in range(5)]
 for i,(a,b)in enumerate(zip(tt,yy)):
  for x,w in enumerate((a,b,a*a,a*b,b*b)):A[x][i+1]=A[x][i]+w
 def F(a,b):
  c=b-a;u=A[1][b]-A[1][a];return A[4][b]-A[4][a]-u*u/c if c else 0.
 def G(a,b):
  c=b-a;D=lambda k:A[k][b]-A[k][a];u,v,w,x,z=map(D,range(5));e=c*w-u*u
  if abs(e)<1e-12:return 0.,v/c
  r=(c*x-u*v)/e;return r,(v-r*u)/c
 W=range(5,n-6);kj=min(W,key=lambda k:F(0,k)+F(k,n));ej=F(0,kj)+F(kj,n);dj=(A[1][n]-A[1][kj])/(n-kj)-A[1][kj]/kj
 e=1e18;kh=5;sl=0.;sy=A[1][n];syy=A[4][n]
 for k in W:
  u=tt[k];c=n-k;S0=A[0][n]-A[0][k];S1=A[1][n]-A[1][k];sh=S0-u*c;w=A[2][n]-A[2][k]-2*u*S0+u*u*c;x=A[3][n]-A[3][k]-u*S1;D=n*w-sh*sh
  if abs(D)<1e-9:continue
  b=(sy*w-sh*x)/D;r=(n*x-sh*sy)/D;E=syy-b*sy-r*x
  if E<e:e=E;kh=k;sl=r
 eh=e;b0=m(yy[:max(7,n//8)]);pk=sum(sorted(yy)[-3:])/3;lt=m(yy[-7:])
 sp=pk-b0>.15 and pk-lt>.09 and lt-b0<.2 and sum(x>lt+.1 for x in yy)>=3
 sj,_=G(kj,n);sp2,_=G(0,kj)
 sr=(sj>.0025 and sj*(tt[-1]-tt[kj])>.15)or(sp2>.0025 and sp2*(tt[kj]-tt[0])>.15)
 def R():
  if max(sl,sj,sp2)<.008:return tt[kh]
  k=min(kh,kj);z=ys[:max(5,k)];b=m(z);E=m(ys[-3:])
  if E-b<.2:return tt[k]
  H=max(z)-b;T=b+max(.05*(E-b),H+.01);i=next((x for x in range(n-1,k-1,-1)if ys[x]<=T),None)
  return(tt[i]+tt[i+1])/2 if i is not None and i<n-1 else tt[k]
 def C(k):return n-k>=7 and tt[-1]-tt[k]>=14 and k>=5
 if sp:
  i=next((x for x in range(1,n-1)if yy[x]>b0+.12 and yy[x+1]>b0+.12),None)
  if i is not None and C(i):L='spike_recovery';o=(tt[i-1]+tt[i])/2
  elif i is not None:L='insufficient_data'
 elif eh<ej and sl>.0025 and sl*(tt[-1]-tt[kh])>.12:
  if C(kh):L='sustained_rise';o=R()
  else:L='insufficient_data'
 elif dj>.06:
  if sr:
   if C(kj)or C(kh):L='sustained_rise';o=R()
   else:L='insufficient_data'
  elif C(kj):L='step_stable';o=tt[kj-1]+min((tt[kj]-tt[kj-1])/2,1.)
  else:
   z=yy[kj:];u=sum(b>A[1][kj]/kj+.12 for b in z)
   if 2<=u<=5 and tt[-1]-(tt[kj-1]+tt[kj])/2<7:L='insufficient_data'
   elif z and z[-1]<z[0]-.1:L='no_change'
   else:L='insufficient_data'
 else:L='no_change'
open(O+'/'+f[:-3]+'.out','w').write(j.dumps({'label':L,'onset_time':o})+'\n')
