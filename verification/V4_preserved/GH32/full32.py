import numpy as np,itertools as it
for p,rs,ss in [(71,[0,1,2,20,45,60,64],[7,21,26,39,11,17,31,51]),(89,[0,1,2,33,53,62,80],[3,6,19,74,12,23,41,82])]:
 chi=np.array([0]+[1 if pow(i,(p-1)//2,p)==1 else -1 for i in range(1,p)])
 n=list(chi).index(-1)
 def sign(x):return 1 if x==1 else n
 R=np.array([[0,1]]+[[-sign(chi[(x-ss[0])%p]),x*sign(chi[(x-ss[0])%p])] for x in rs])%p
 Z=np.array([[z,1] for z in ss])
 def get(T):
  for a,b in it.product(range(p),repeat=2):
   for c in ([(-1-a*a)*pow(b,-1,p)%p] if b else (range(p) if (a*a+1)%p==0 else [])):
    J=np.array([[a,b],[c,-a]])
    s=[]
    for x,y in T@J%p:
     for v,w in T:
      if (x*w-y*v)%p==0:
       s.append(chi[(x*pow(int(v),-1,p) if v else y*pow(int(w),-1,p))%p]);break
     else:break
    if sorted(s)==[-1,-1,1,1]:return T[np.argsort(s)[::-1]],J
 R,J=zip(*[get(R[i:i+4]) for i in (0,4)])
 Z,K=zip(*[get(Z[i:i+4]) for i in (0,4)])
 E=np.zeros((32*p,32*p),dtype=np.uint8);x,y=np.indices((p,p))
 def fix(T):
  T=T.copy()
  for i in [0,2]:
   a,b=T[i];c,d=T[i+1];v=int((a*d-b*c)%p)
   T[i+1]=T[i+1]*sign(chi[v])*pow(v,-1,p)%p
  return T
 def row(r):
  a,b=r;v=pow(int(a or b),-1,p)
  return np.array([r,[0,v] if a else [-v,0]])
 def col(z):
  a,b=z;v=pow(int(a or b),-1,p)
  return np.array([[0,a],[-v,b]] if a else [[v,a],[0,b]])
 for a,b,m,c,d,l,s,r,t,u in it.product(range(2),repeat=10):
  H=np.diag([sign((-1)**(a+u)),1]);L=np.diag([pow(int(H[0,0]),-1,p),1])
  U=fix((R[m]*np.array([1,sign((-1)**u)]*2)[:,None])@H%p)
  V=fix((Z[r]*np.array([1,sign((-1)**a)]*2)[:,None])@L%p)
  def pair(T,k,i,fun):
   F=T[2*k:2*k+2];v=int(round(np.linalg.det(F)))%p;G=np.diag([1,v]);return fun(G[i])@np.diag([1,pow(v,-1,p)])@F%p
  (A,B),(C,D)=pair(U,c,d,row)@L@np.linalg.matrix_power(J[m],t)@np.linalg.matrix_power(K[r].T,b)@H@pair(V,s,l,lambda z:col(z).T).T%p
  assert chi[B]==(-1)**(a*l+m*r+b*s+c*t+d*u)
  i=p*(16*a+8*b+4*m+2*c+d);j=p*(16*l+8*s+4*r+2*t+u)
  E[i:i+p,j:j+p]=(D*x*x-2*x*y+A*y*y)*pow(int(2*B),-1,p)%p
 E.tofile('mat'+str(p))
 print(p,'checked signs')
