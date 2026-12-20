"""Independent lower certificates, allowing the reference body to choose
a different active power sign for each joint at each step."""
from itertools import product
import numpy as np
def envelope(P,Q):
 # For any sign mask s of Q, max_t min_j{P_j·t - Q_j·s} lower bounds
 # min_w {sum positive(wP) - wQ·s}. Any t in the box is valid.
 # All masks s that could matter are included, even incompatible ones.
 n,s,k=P.shape
 vary=(Q.min(1)<0)&(Q.max(1)>0)
 nvar=vary.sum(1)
 ans=np.empty(n)
 for m in np.unique(nvar):
  rows=np.where(nvar==m)[0]
  u=P[rows];v=Q[rows]
  masks=np.broadcast_to((v.min(1)>=0)[:,None,:],(len(rows),2**m,k)).copy()
  if m:
   cols=np.nonzero(vary[rows])[1].reshape(len(rows),m)
   masks[np.arange(len(rows))[:,None,None],np.arange(2**m)[None,:,None],cols[:,None,:]]=np.asarray(list(product([False,True],repeat=int(m))),dtype=bool)
  T=(u>0)*1.
  # Extremal signs and subgradients drawn from five feasible vertices.
  dots=T@u.transpose(0,2,1)
  costs=(1.*masks)@v.transpose(0,2,1)
  diff=dots[:,:,None,:]-costs[:,None,:,:]
  match=(1.*masks)@(u-v).transpose(0,2,1)
  bound=np.maximum(diff.min(3).max(1),match.min(2))
  # Interpolate the vertex planes toward the currently underweighted corner.
  D=np.concatenate([diff,match[:,None,:,:]],axis=1).transpose(0,2,1,3)
  A=D.reshape(-1,D.shape[-2],s)
  arr=np.arange(len(A))
  q=A[arr,A.min(2).argmax(1)]
  for _ in range(4):
   a=A[arr,np.argmax(A[arr,:,q.argmin(1)],axis=1)]
   d=a-q;ratios=[]
   for i in range(s):
    for j in range(i):
     den=d[:,j]-d[:,i]
     ratios.append(np.clip(np.divide(q[:,i]-q[:,j],den,out=np.zeros(len(q)),where=abs(den)>1e-12),0.,1.))
   alpha=np.stack([np.zeros(len(A)),np.ones(len(A)),*ratios],1)
   line=q[:,None,:]+alpha[:,:,None]*d[:,None,:]
   q=line[arr,line.min(2).argmax(1)]
  ans[rows]=np.maximum(bound,q.min(1).reshape(len(rows),-1)).min(1)
 return ans
