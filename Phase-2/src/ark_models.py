"""Register visual-hull hypotheses for UA-2016-13-40 separately in a common frame.
All three options are artificial projection intersections, never scans or FE inputs.
"""
from ark_outline import planes,intersect,oriented,DATA
from surfaces import S,X,M,dump,export,tm,marching_cubes
from scipy import ndimage as ndi
import numpy as np
import shutil
policies=dict(six='(A AND B) AND (D AND E) AND (C AND F)',four='(A AND B) AND (D AND E)',outer_four='(A OR B) AND (D OR E)')
def models():
 dest=S/'Recorded';pitch=.50
 masks,axis=planes(pitch)
 for ext in ('.json','.png'):
  source=DATA/('Suarez_2021_F18'+ext)
  shutil.copyfile(source,dest/source.name)
 np.savez_compressed(dest/'UA40_projections.npz',**oriented(),axis_mm=axis,**{'grid_'+k:a for k,a in masks.items()})
 for tag,rule in policies.items():
  n,proj,grid=intersect(masks,tag,volume=True)
  label,nc=ndi.label(grid,ndi.generate_binary_structure(3,1))
  parts=np.bincount(label.ravel())[1:];main=1+parts.argmax()
  assert parts.max()/n>.9995
  v,f,_,_=marching_cubes((label==main).astype(np.uint8),level=.5,spacing=(pitch,)*3,allow_degenerate=False,gradient_direction='descent')
  mesh=tm.Trimesh(vertices=(v.astype(float)+axis[0])/1000,faces=f,process=False)
  name='UA40_'+tag
  b=export(name+'_view',mesh)
  print(name,n,len(parts),n-parts.max(),b,flush=True)
  assert b['multi_edges']==b['boundary_edges']==0 and abs(b['signed_ml']/(n*pitch**3/1000)-1)<.002
  meta=dict(name=name,original='UA-2016-13-40, also listed with suffix 040',credit='Suarez et al. (2021), PeerJ 9:e12242, fig. 18A–F, doi:10.7717/peerj.12242/fig-18, CC BY 4.0',operation=rule,
   meaning='Hypothesis about bounded space, not a scan, reconstruction of the articular surface, measurement of bone volume, or adult dimension.',
   orientation='Posterior +X, anatomical right +Y, dorsal +Z by hypothesis. Independent bounding box centres coincident. Units m.',
   processing='8-connected components (RGB min < 240), binary hole fill in 2D masks, scale 85 px per 10 mm. Boolean voxel set. Display mesh of largest 6-connected component at 0.5 isovalue.',
   pitch_mm=pitch,space_ml=n*pitch**3/1000,discarded_voxels=n-parts.max(),components=nc,display=b)
  dump(dest/(name+'.json'),meta)
if __name__=='__main__':models()
