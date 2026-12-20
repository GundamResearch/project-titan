"""B4 supplementary transfer check. Recover central bar endpoints from the
original embedded raster on PDF p. 4, not error bars. No force data inferred.
"""
from paths import *
from pypdf import PdfReader
from PIL import ImageDraw
import pandas as pd,numpy as np
def check():
 p=ROOT/'history/freeze_v6/LOCK.json'
 assert digest(p)=='c745e82a6333220d3c69a3af0748e07e7c3bee9a23be566139cb5275d3293e32'
 for k,v in read_json(p)['files'].items():assert digest(p.parent/k)==v
def groups(mask):
 j=np.flatnonzero(mask)
 return [(int(xx[0]),int(xx[-1]))for xx in np.split(j,np.where(np.diff(j)>1)[0]+1)if len(xx)]
def extract(p,threshold=65,quorum=.52,draw=False):
 # Each panel has its own axis. Advancing in y moves ventrally.
 im=p.copy();a=np.array(p,dtype=int)
 assert a.shape==(2225,2049,3)
 art=ImageDraw.Draw(im);stages=['intact','dorsal','ventral','lateral','short','ligament']
 obs=[];axes=[]
 for i,(y1,y2) in enumerate([(0,650),(736,1400),(1490,2160)]):
  for j,(x1,x2) in enumerate([(99,1010),(1136,2030)]):
   idx=i*2+j;stage=stages[idx];r=a[y1:y2,x1:x2]
   grey=(r.min(-1)>125)&(r.max(-1)<242)&(np.ptp(r,axis=-1)<12)
   lines=groups(grey.sum(1)>340)
   z=np.array([.5*(a0+b)for a0,b in lines])
   target=np.array([35,25,15,5,0,-5,-15,-25,-35,-45])
   assert len(z)==len(target)
   c,orig=np.polyfit(target,z,1);axerr=np.max(abs(z-(c*target+orig))/-c)
   assert 7.6<-c<8.1 and axerr<.2
   axes.append(dict(panel='ABCDEF'[idx],stage=stage,offset_px=orig+y1,px_per_deg=-c,largest_grid_residual_deg=axerr))
   sat=np.ptp(r,axis=-1)
   # Detect column centre coordinates using a reference threshold. Then use
   # the inner 21 pixels of each bar for the independent edge thresholds.
   span=groups((sat>62).sum(0)>23)
   assert len(span)==(12 if idx==5 else 13)
   for k,(a0,b)in enumerate(span):
    x=round((a0+b)*.5)
    col=sat[:,x-10:x+11]
    ix=np.flatnonzero((col>threshold).mean(1)>=quorum)
    if len(ix)<=25:raise ValueError(('color threshold leaves incomplete bar',idx,k,threshold,quorum,len(ix)))
    yA=ix[0]-.5;yB=ix[-1]+.5
    # The lower endpoint can lie above zero, particularly intact C12-15.
    D=(yA-orig)/c;V=-(yB-orig)/c
    obs.append(dict(panel='ABCDEF'[idx],stage=stage,n=[3,2,2,2,2,1][idx],joint=k+(4 if idx==5 else 3),
        dorsal_deg=D,ventral_gain_axis_deg=V,x_px=x+x1,top_px=y1+yA,bottom_px=y1+yB))
    for y in (yA,yB):
     art.line([(x+x1-16,y+y1),(x+x1+16,y+y1)],fill='#10301f',width=5)
     art.line([(x+x1-15,y+y1),(x+x1+15,y+y1)],fill='#57ff82',width=2)
 if draw:
  (OUT/'work/audit').mkdir(parents=True,exist_ok=True)
  im.save(OUT/'work/audit/B4_overlay.png')
 return pd.DataFrame(obs),pd.DataFrame(axes)
def compare(d):
 rows=[];obs=[]
 for key,before,after in [('ligament','short','ligament'),('dorsals','intact','dorsal'),('ventrals','dorsal','ventral')]:
  ta=d[d.stage==before].set_index('joint');tb=d[d.stage==after].set_index('joint')
  ix=ta.index.intersection(tb.index);dV=tb.ventral_gain_axis_deg[ix]-ta.ventral_gain_axis_deg[ix]
  dD=tb.dorsal_deg[ix]-ta.dorsal_deg[ix]
  obs+= [dict(removal=key,joint=i,dV_deg=dV[i],dD_deg=dD[i],contrast_deg=dV[i]-dD[i])for i in ix]
  rows.append(dict(removal=key,joints=len(ix),before_n=int(ta.n.iloc[0]),after_n=int(tb.n.iloc[0]),
     mean_V_deg=dV.mean(),mean_D_deg=dD.mean(),difference_deg=(dV-dD).mean(),count_V_gt_half_degree=sum(dV>.5),
     count_min=sum(dV-1.>.5),count_max=sum(dV+1.>.5),dV_min=dV.min(),dV_max=dV.max()))
 y=pd.DataFrame(rows);g,h,j=[i for _,i in y.iterrows()]
 def score(u):
  return [bool(g.mean_V_deg>u),bool(g.difference_deg>2*u),
    bool([g.count_V_gt_half_degree,g.count_min][u]*3>2*g.joints),
    bool(h.mean_V_deg>u and h.difference_deg>2*u),bool(j.mean_D_deg>u and -j.difference_deg>2*u)]
 return y,pd.DataFrame(obs),{'B4'+chr(97+i):dict(pass_central=a,robust_pass=b) for i,(a,b) in enumerate(zip(score(0),score(1)))}
def main():
 check()
 pic=PdfReader(RAW/'PMC3743800.1.pdf').pages[3].images[0].image.convert('RGB')
 r,ax=extract(pic,draw=True)
 y,obs,sc=compare(r);err=[];flip=0
 for cut in (44,58,65,76,95):
  for frac in (.40,.55,.65,.75):
   try:rr,_=extract(pic,cut,frac)
   except ValueError as exc:
    print(exc,flush=True)
    continue
   zz,_,q=compare(rr)
   err.append(abs((rr[['dorsal_deg','ventral_gain_axis_deg']]-r[['dorsal_deg','ventral_gain_axis_deg']]).values).max())
   flip+=sum(int(sc[k]['pass_central']!=q[k]['pass_central']) for k in q)
 sc.update(max_endpoint_dispersion_deg=max(err),changes_across_segmentation=flip,segmentation_tests=len(err),rejected=20-len(err))
 for df,n in [(r,'B4_centres'),(ax,'B4_axes'),(obs,'B4_joints'),(y,'B4_contrasts')]:csvout(df,RES/(n+'.csv'))
 save_json(RES/'B4_score.json',sc)
 print(y.round(3).to_string(index=False));print(sc)
if __name__=='__main__':main()