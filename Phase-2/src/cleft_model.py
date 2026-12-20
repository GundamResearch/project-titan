"""Exact shared-corner cell surfaces for Q1-Q2 in their preserved positions.
No smoothing, no morphological operations, keep voxel contacts within a region.
"""
import numpy as np
from cleft import slab,lo,isolate,one,closest
from surfaces import tm,S,X,export,dump
def cells(a,d):
 faces=[]
 for i in range(3):
  u,v=np.eye(3,dtype=int)[[(i+1)%3,(i+2)%3]]
  for sign in [1,-1]:
   b=np.roll(a,-sign,axis=i)
   z=np.moveaxis(b,i,0);z[-1 if sign==1 else 0]=False
   p=np.argwhere(a&~b)
   p[:,i]+=int(sign>0)
   f=np.stack([p,p+u,p+u+v,p+v],axis=1)
   faces.append(f if sign>0 else f[:,::-1])
 nodes,idx=np.unique(np.concatenate(faces).reshape(-1,3),axis=0,return_inverse=True)
 q=idx.reshape(-1,4)
 t=np.vstack((q[:,[0,1,2]],q[:,[2,3,0]]))
 m=tm.Trimesh(vertices=(nodes+lo-.5)*d*np.array([1.,-1.,-1.]),faces=t,process=False)
 assert np.isclose(m.volume,a.sum()*np.prod(d))
 return m
def build():
 v,d=one('sacrum','B40s')
 a,b=isolate(v[slab],700)
 e=closest(a,b,d)
 first=cells(a,d);second=cells(b,d)
 g=tm.util.concatenate([first,second])
 c=g.bounds.mean(axis=0)
 g.vertices=(g.vertices-c)*.001
 name='YPM57100_Q12'
 data=export(name+'_view',g)
 points=[]
 for i in 'pq':points.append(np.array([e[i+str(k)]for k in range(3)]))
 p,q=points
 delta=(q-p)
 end=np.sign(delta)*.5
 def mm(point):return point*d*np.array([1.,-1.,-1.])-c
 x,y=mm(p+end),mm(q-end)
 assert np.isclose(np.linalg.norm(x-y),e['clear_mm'])
 import scipy.spatial
 # Both examples are cell corners when none of the three coordinates coincide.
 assert all(delta!=0)
 h=scipy.spatial.cKDTree(g.vertices[:len(first.vertices)])
 z=h.query(g.vertices[len(first.vertices):])[0].min()*1000
 assert abs(z-e['clear_mm'])<1.e-6
 notes=dict(display=data,first_faces=len(first.faces),first_vertices=len(first.vertices),
 credit='Schachner et al. YPM 57100. Dryad 10.5061/dryad.ghx3ffbjm, CC0. Poposaurus gracilis.',
 interpretation='Cropped CT. Closed voxel display, B40s > 700, 26-neighbour labels. No smoothing. Includes taphonomic breaks, digital edges and artificial cuts. Multiple incident faces can occur along an edge. No FE, fusion or soft tissue claim.',
 spacing_mm=d,indices='[stack, transverse col, height row] in source sacrum. Metres = (indices * spacing_mm * [1,-1,-1] - center_mm) / 1000.',
 center_mm=c,closest_as_cell_mm=[x.tolist(),y.tolist()],clearance_mm=e['clear_mm'],tied_nearest=e['tied'])
 dump(S/'Recorded'/(name+'.json'),notes)
 print(data,z)
if __name__=='__main__':build()
