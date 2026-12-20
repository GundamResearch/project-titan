"""Post-lock alternative geometry digitized from Dempsey et al. supplementary Fig S1C.
The mount is not raw fossil evidence. Ambiguous landmarks are perturbed in a design sweep.
"""
from __future__ import annotations
import zipfile,io
from PIL import Image,ImageDraw,ImageFont
from mechanics import *
from network import *
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import solve
from coupled import *
def source():
 z=zipfile.ZipFile(RAW/'BRV-100-1829-s002.docx')
 im=Image.open(io.BytesIO(z.read('word/media/image1.png'))).convert('RGB')
 assert im.size==(1584,1249)
 return im.crop((0,662,1584,984))
def digitize():
 im=source();rgb=np.asarray(im,dtype=float);f=(rgb[:,:,2]<225)&(rgb[:,:,0]-rgb[:,:,2]>10)
 v=np.vstack([m.vertices for k,m,*_ in load_meshes('sail')])
 left,right=np.where(f.any(0))[0][[0,-1]]
 scale=(right-left)/np.ptp(v[:,0]);x0=left-scale*v[:,0].min()
 q=published()[1]
 # y origin from the two published CoM icons. x calibration is independently checked against them.
 icons=np.array([[933.,180.],[946.,191.]])
 xz=np.array([[r['source_x'],r['source_z']] for r in [q[1],q[0]]])
 y0=np.mean(icons[:,1]+scale*xz[:,1]);res=(icons-[x0,y0])*[1,-1]/scale-xz
 m=pd.read_csv(ROOT/'data/mount_landmarks.csv')
 ytop=[];xtop=[]
 for i in m.itertuples():
  y,x=np.where(f[:162,i.window_left:i.window_right]);ytop.append(y.min());xtop.append(np.median(x[y<=y.min()+3])+i.window_left)
 m['tip_y']=ytop;m['tip_x_auto']=xtop
 m['x']=(m.tip_x_visual-x0)/scale;m['z']=(y0-m.centrum_y)/scale;m['z_tip']=(y0-m.tip_y)/scale
 m['z_arch_proxy']=(y0-m.approx_arch_y)/scale
 m['h_obs']=m.z_tip-m.z
 env=pd.read_csv(DATA/'envelope_acro.csv')
 m['h0']=np.interp(m.x,env.x,env.low)-m.z;m['mesh_top']=np.interp(m.x,env.x,env.high)
 m['mount_minus_mesh']=m.z_tip-m.mesh_top
 csvout(m,DATA/'mount_route.csv')
 meta=dict(scale_px_per_m=scale,x_origin=x0,y_origin_crop=y0,crop_top=662,x_left=int(left),x_right=int(right),residual_markers_m=res.tolist(),RMS_top_m=np.sqrt(np.mean(m.mount_minus_mesh**2)),max_mismatch_m=max(abs(m.mount_minus_mesh)))
 save_json(DATA/'mount_calibration.json',meta)
 # A localized annotation of the CC BY source for checking placement; never used as a simulated skeleton.
 fig=im.crop((902,0,1430,230)).resize((1584,690),Image.Resampling.LANCZOS)
 draw=ImageDraw.Draw(fig,'RGBA')
 for j in m.itertuples():
  x=(j.tip_x_visual-902)*3
  draw.line([(x,j.tip_y*3),(x,j.centrum_y*3)],(0,110,125,126),width=2)
  for y,color in [(j.tip_y,'#ca4e28'),(j.centrum_y,'#15334a'),(j.approx_arch_y,'#40978b')]:
   y*=3;draw.ellipse([x-5,y-5,x+5,y+5],fill=color,outline='white',width=1)
  draw.text((x-8,j.tip_y*3-27),str(j.guide),fill='#15334a',font=ImageFont.load_default(17))
 draw.rectangle((0,615,1584,690),fill=(255,255,255,242))
 draw.text((18,624),'Dempsey et al. (2025), Fig. S1C, detail, CC BY 4.0.  Overlay by TITAN.',fill='#15334a',font=ImageFont.load_default(22))
 draw.text((18,658),'Orange: apparent tip.   Blue: estimated joint axis.   Green: uncertain arch boundary.   Indices are model guides.',fill='#15334a',font=ImageFont.load_default(18))
 fig.save(FIG/'source_overlay.png')
 return m,meta
def mount_basis(m):
 b=read_basis()
 x=m.x.to_numpy();v=np.column_stack([x,np.zeros(len(x)),m.z])
 b['nodes']=v;b['joints']=(v[1:]+v[:-1])/2
 b['h0']=m.h0.to_numpy();b['h1']=np.maximum(m.h_obs.to_numpy(),b['h0'])
 for j,k in enumerate(['sail','hump']):
  parts,_=build(k);ds=distal(parts,b)
  for a in ([0,1]if j==0 else [2]):
   for i,name in enumerate(['Head','Neck','Torso','Arms','Sail']):
    if (a==1)!=(name=='Sail'):continue
    b['bygroup'][a,i]=sum(ds[o]for o in ds if (o==name or name=='Arms'and o in ['Forearm','UpperArm','Hand']))
 b['dist']=b['bygroup'].sum(1)
 return b
def stats_geo(b,base,version):
 lo=net(b,False,'shear',base=base);hi=net(b,True,'shear',base=base)
 ratio=energies(hi['K'])/energies(lo['K'])
 r=[]
 for key in ['short','muscle']:
  p=loading(b,key,root_fraction=base)
  r.append(pack(p))
 a,h=r
 return dict(version=version,mode1=ratio[0],mode13=ratio[-1],force_ratio=h['peak_extensor_N']/a['peak_extensor_N'],active_kg_ratio=h['required_muscle_kg']/a['required_muscle_kg'],root_moment_ratio=h['peak_interior_root_Nm']/a['peak_interior_root_Nm'] if a['peak_interior_root_Nm']>1.e-8 else np.nan,high_root_Nm=h['peak_interior_root_Nm'],low_root_Nm=a['peak_interior_root_Nm'])
def main():
 m,meta=digitize();print(meta)
 b=mount_basis(m)
 np.savez_compressed(DATA/'mount_basis.npz',**b)
 rows=[stats_geo(read_basis(),.34,'original'),stats_geo(b,.34,'plate'),stats_geo(b,(m.z_arch_proxy-m.z).to_numpy()/b['h0'],'plate_arch_proxy')]
 print(pd.DataFrame(rows).round(4).to_string(index=False))
 csvout(pd.DataFrame(rows),RES/'mount_alternative.csv')
 # same x locations and weight integration. Vary centre height, tip visibility and line smoothing.
 rng=np.random.default_rng(191250)
 X=[]
 for j in range(512):
  noise=gaussian_filter1d(rng.normal(0.,.034,22),.8)+rng.uniform(-.025,.025)
  tip=gaussian_filter1d(rng.normal(0.,.017,22),.6)
  g=b.copy();v=b['nodes'].copy();v[:,2]+=noise
  g['nodes']=v;g['joints']=(v[1:]+v[:-1])/2
  g['h0']=b['h0']-noise;g['h1']=np.maximum(b['h1']+tip-noise,g['h0'])
  base=rng.uniform(.2,.50)
  if min(g['h0'])<.048:continue
  X.append(dict(index=j,root_fraction=base,**stats_geo(g,base,'perturbed')))
 csvout(pd.DataFrame(X),RES/'mount_perturbations.csv')
 print('plate perturbations',len(X),pd.DataFrame(X)[['mode1','mode13','force_ratio','root_moment_ratio']].quantile([.05,.50,.95]).round(3).to_string())
if __name__=='__main__':main()