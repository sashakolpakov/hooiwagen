"""Constrained logarithmic Hessian assembled from shared embedding-row products."""
import numpy as np
from scipy.linalg import solve_triangular
from math import log
class Hessian:
 def __init__(self,F,cap,N):
  self.mean=F.mean(axis=0);self.q,self.r=np.linalg.qr(F-self.mean)
  self.cols=np.triu_indices(F.shape[1]);i,j=self.cols
  self.pairs=np.ascontiguousarray(self.q[:,i]*self.q[:,j])
  self.threshold=log(cap)-log(N)/len(F)
 def solve(self,Z,warm,steps=6):
  q=self.q;r=self.r;mb=self.mean;n=len(Z);k=r.shape[0];indices=self.cols;ii,jj=indices;diag=np.arange(k)
  T=solve_triangular(r.T,(Z-mb).T,lower=True).T;U=solve_triangular(r.T,Z.T,lower=True).T
  dot=lambda a,b:np.einsum('ij,ij->i',a,b)
  V=warm@r.T
  fac=lambda x,t:1+x@q.T-dot(x,t)[:,None]
  f=fac(V,T);bad=(f.min(axis=1)<1e-7)|(dot(V,U)>1+1e-11)
  V[bad]=0
  for _ in range(steps):
   f=fac(V,T);s=np.log(np.maximum(f,1e-300)).mean(axis=1)
   active=np.flatnonzero(s<=self.threshold+1e-8)
   if not len(active):break
   ta,ua,va=T[active],U[active],V[active];inv=1/f[active];a=inv*inv
   vq=a@q;aq=a.sum(axis=1)
   g=inv@q-inv.sum(axis=1)[:,None]*ta
   hs=a@self.pairs-vq[:,ii]*ta[:,jj]-ta[:,ii]*vq[:,jj]+(aq[:,None]*ta[:,ii])*ta[:,jj]
   H=np.empty((len(active),k,k));H[:,ii,jj]=hs;H[:,jj,ii]=hs
   H[:,diag,diag]+=np.maximum(1.,H[:,diag,diag].max(axis=1))[:,None]*1e-11
   a2=np.linalg.solve(H,np.stack((g,ua),axis=-1))
   step=a2[:,:,0];normal=a2[:,:,1];slack=np.maximum(0.,1-dot(ua,va))
   step=step-(np.maximum(0.,dot(ua,step)-slack)/np.maximum(dot(ua,normal),1e-100))[:,None]*normal
   direction=(step@q.T-dot(step,ta)[:,None])*inv
   size=np.minimum(1.,.975/np.maximum(-direction.min(axis=1),1e-100))
   for _ in range(8):
    bad=np.log1p(direction*size[:,None]).sum(axis=1)<0
    if not np.any(bad):break
    size[bad]*=.5
   V[active]+=step*size[:,None]
  return solve_triangular(r,V.T).T,np.log(np.maximum(fac(V,T),1e-300)).mean(axis=1)
