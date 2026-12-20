"""Optional local source audit. Tabulate transect dimensions from two publications.
No page, drawing or pixel array is included with the derived tables.
"""
import os,sys,hashlib,json,argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
from scipy.stats import theilslopes
import pypdfium2 as pdf
R=Path(__file__).resolve().parents[1]
OUT=R/'views/input'
QA=R/'work/qa'
def img(path,page,res):
    d=pdf.PdfDocument(str(path)); p=d[page-1]
    im=p.render(scale=res*2).to_pil().convert("L")
    return np.array(im,dtype=float),dict(page=page,unit_render_scale=res,oversample=2,points=list(p.get_size()),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
def observed(im,x,y):
    return map_coordinates(im,(2*y+.5,2*x+.5),order=1,mode='nearest')
def sample(im,p,n,ray,threshold,coherence=4,span=.75,limit=None):
    # Mark a boundary with ink support across nearby lines, then find the outer extent.
    p=np.array(p);n=np.array(n);w=np.arange(-ray,ray+.01,.125)
    xy=p+n*w[:,None]
    probe=xy[None]+np.arange(-2,3)[:,None,None]*span/2*np.r_[-n[1],n[0]]
    dark=(observed(im,*np.moveaxis(probe,2,0))<threshold).sum(0)>=3
    if limit is not None:dark &= (xy[:,0]>limit[0])&(xy[:,0]<limit[1])
    i=np.flatnonzero(np.convolve(dark.astype(int),np.ones(coherence,dtype=int),'valid')>=coherence)
    if not i.size:raise ValueError((p,ray))
    vals=w[i[0]]-.0625,w[i[-1]+coherence-1]+.0625
    return vals
def frames():
    return {'S7':([244,1135],[244,840],87),'S8':([384,1130],[384,831.5],42),
            'H19B':([682,1040],[503,743],67)}
def read(im,fmt,name):
    b,t,rad=frames()[name];b,t=np.array(b,float),np.array(t,float)
    if fmt=='fitted':
        q=scan(im,name,'design',b,t,rad,135)
        x=[r['mid'] for r in q];z=[r['h']for r in q]
        a,y,*_=theilslopes(x,z,method='joint')
        d=(t-b)/np.linalg.norm(t-b);w=np.r_[-d[1],d[0]]
        b+=w*y;t+=w*(a+y)
    elif fmt in ['left','right']:
        side=1 if fmt=='right'else -1
        t[0]+=side*5;b[0]-=side*5
    elif fmt=='inside':
        vec=(t-b)*.06;t-=vec;b+=vec
    elif fmt!='design':raise KeyError(fmt)
    return [r for cut in [90,135,180]for r in scan(im,name,fmt,b,t,rad,cut)]
def scan(im,name,fmt,b,t,rad,cut):
    h=np.linalg.norm(t-b);d=(t-b)/h;n=np.r_[-d[1],d[0]]
    rows=[]
    for step in range(4,37):
        frac=step/40
        q=b+frac*(t-b)
        limit=dict(S7=(181.,335.),S8=(338.,429.)).get(name)
        u,v=sample(im,q,n,rad,cut,coherence=6 if name!='H19B'else 4,limit=limit)
        if limit:assert q[0]+u*n[0]-limit[0]>2 and limit[1]-q[0]-v*n[0]>2
        assert u<0<v and min(u+rad,rad-v)>0,(name,fmt,step,cut,u,v)
        a=q+u*n;c=q+v*n
        rows.append(dict(view=name,axis=fmt,cut=cut,h=frac,pixels=h,x=q[0],y=q[1],
                         left=u,right=v,span=v-u,mid=(u+v)/2,x0=a[0],y0=a[1],x1=c[0],y1=c[1]))
    return rows
def controls(s,h):
    # Historical centrum measurements at approximate mid-body, isolated from neighbors.
    lines=[('D6',107,249,450,67),('C9',168,743,600,81),('Ca11',141,552,1057,81)]
    rows=[]
    for nm,m,x,y,ray in lines:
        for shift in range(-8,9,2):
            for cut in [90,135,180]:
                l,r=sample(s,[x,y+shift],[1,0],ray,cut,coherence=5)
                assert l>-ray and r<ray,(nm,l,r)
                rows.append(dict(element=nm,mm=m,offset=shift,cut=cut,px=r-l,low=x+l,high=x+r))
    for row in [-1,0,1]:
        for cut in [90,135,180]:
            a,b=sample(h,[383+row,1240],[0,1],80,cut,coherence=3)
            rows.append(dict(element='H_bar',mm=100,offset=row,cut=cut,px=b-a,low=1240+a,high=1240+b))
    return pd.DataFrame(rows)
def preview(s,h,rows):
    # Local inspection only. Display overlays do not enter the calculation or distribution.
    import matplotlib.pyplot as plt
    f,axes=plt.subplots(1,3,figsize=(8,6),layout='constrained',gridspec_kw={'width_ratios':[1.5,.83,2.25]})
    for ax,key,(x,u,y,v) in zip(axes,frames(),[(178,330,827,1141),(345,422,819,1141),(455,755,705,1080)]):
        img=s if key!='H19B'else h
        ax.imshow(img[y*2:v*2,x*2:u*2],cmap='gray',extent=(x-.5,u-.5,v-.5,y-.5))
        for r in rows.query("view==@key and axis=='design' and cut==135").itertuples():
            ax.plot([r.x0,r.x1],[r.y0,r.y1],lw=.35,color='tab:orange')
            ax.scatter([r.x0,r.x1],[r.y0,r.y1],color='cyan',s=5)
        ax.set_title(key)
    f.savefig(QA/'profiles_QA.png',dpi=140);plt.close()
def main():
    a=argparse.ArgumentParser()
    a.add_argument('plate',nargs='?',type=Path,default=Path(os.environ.get('TITAN_V1','..'))/'data/raw/stovall1950.pdf')
    a.add_argument('bulletin',nargs='?',type=Path,default=R/'work/search/harris1998.pdf')
    a.add_argument('--verify',action='store_true')
    a.add_argument('--preview',action='store_true')
    args=a.parse_args()
    s,S=img(args.plate,33,2.4);h,H=img(args.bulletin,28,2.)
    S.update(source='Stovall and Langston 1950, plate 4. DOI 10.2307/2421859',printed=728)
    H.update(source='Harris 1998, bulletin 13, figure 19B. https://nmdigital.unm.edu/digital/api/collection/bulletins/id/1052/download',printed=28)
    rows=pd.DataFrame([r for name in frames()for f in ['design','fitted','left','right','inside']for r in read(h if name=='H19B'else s,f,name)])
    ctrl=controls(s,h)
    if args.preview:preview(s,h,rows)
    parts={k:df.to_csv(index=False,lineterminator='\n',float_format='%.10g')for k,df in [('measures.csv',rows),('scale.csv',ctrl)]}
    parts['meta.json']=json.dumps(dict(plate=S,bulletin=H,frames=frames()),indent=2)
    OUT.mkdir(exist_ok=True,parents=True)
    for n,v in parts.items():
        if args.verify:assert (OUT/n).read_text(encoding='utf8')==v,n
        else:(OUT/n).write_bytes(v.encode())
    print(len(rows),len(ctrl),'verified' if args.verify else 'recorded')
if __name__=='__main__':main()
