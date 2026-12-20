"""Recovered projected proportions in a single calibrated-in-pixels mount photograph.
Profile intensity samples are attributed separately under CC BY-SA 2.0.
"""
from pathlib import Path
import json,sys,os,hashlib
import numpy as np,pandas as pd
from PIL import Image
from scipy.ndimage import map_coordinates,gaussian_filter1d
R=Path(__file__).resolve().parents[1]
P=Path(os.environ.get('TITAN_OUT',str(R)))/'probe'
SRC=R/'probe/input'
C=R/'work/search'
guide=np.array([[[2297.,284.],[2271.,567.]],[[2224.,253.],[2182.,570.]],[[2143.,225.],[2107.,555.]]])
depth=np.arange(4,35)/40.
U=np.arange(-62,62.125,.25)
screen=['normal','horizontal','up_8','down_8','tilt_CW','tilt_CCW']
key='db50c673c335304a60ec53245ae60f6a20b239b35a7c4e398d138598dd4eefb7'
def transects(k,s):
    a,b=guide[k]
    base=a+depth[:,None]*(b-a)
    d=b-a
    n=np.array([d[1],-d[0]])/np.linalg.norm(d)
    if s=='horizontal':n=np.array([1.,0.])
    if s=='up_8':base[:,1]-=8
    if s=='down_8':base[:,1]+=8
    if s.startswith('tilt'):
        t=np.deg2rad(5. if s=='tilt_CW'else -5.)
        n=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])@n
    return base,n
def profiles(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==key
    # Local image patch, integer pixel centers with no implicit resize.
    with Image.open(path)as f:
        assert f.size==(4155,2131)
        r=np.asarray(f.crop((1950,90,2420,680)).convert('L'),dtype=float)
    bands=[]
    for s in screen:
        links=[]
        for k in range(3):
            base,n=transects(k,s)
            xy=base[:,None,:]+U[None,:,None]*n
            y=map_coordinates(r,[xy[:,:,1]-90,xy[:,:,0]-1950],order=1,mode='constant',cval=-1.)
            assert y.min()>=0
            links.append(np.rint(y*32).astype('uint16'))
        bands.append(links)
    return np.array(bands)
def measurement(a,t):
    mid=len(a)//2
    if max(a[mid-4:mid+5])>=t:return None
    q=[]
    for z in [a[mid::-1],a[mid:]]:
        ok=np.flatnonzero(np.convolve((z>=t).astype('int32'),np.ones(17,dtype='int32'),mode='valid')==17)
        if not len(ok):return None
        first=int(ok[0])
        if not 40<=first<=216:return None
        assert z[first-1]<t<=z[first]
        p=(first-1+(t-z[first-1])/(z[first]-z[first-1]))/4
        g=gaussian_filter1d(z,4,order=1)
        loc=first-20+np.argmax(g[first-20:first+21])
        if (z[:max(0,first-20)]>=t).sum()>=16:return None
        q.append((float(p),float(loc*.25)))
    return q
def record(d):
    out=[]
    for k,s in enumerate(screen):
        for i in range(3):
            xy,n=transects(i,s)
            for t in [105,135,165]:
                for j,u in enumerate(depth):
                    z=measurement(d[k,i,j]/32.,t)
                    a=dict(method=s,threshold=t,post=i+1,depth=u,valid=z is not None)
                    if z is not None:
                        (l,h),(r,q)=z
                        a.update(width=l+r,gradient=h+q,
                             left_x=xy[j,0]-l*n[0],left_y=xy[j,1]-l*n[1],
                             right_x=xy[j,0]+r*n[0],right_y=xy[j,1]+r*n[1])
                    out.append(a)
    return pd.DataFrame(out)
def readout(t):
    data=[]
    for (s,k),v in t[t.valid].groupby(['method','threshold']):
        def report(tag,m,a,b):
            df=v.pivot(index='depth',columns='post',values=m)
            if 1 not in df or 2 not in df:return
            h=df.loc[(df.index>=a)&(df.index<=b),[1,2]].dropna()
            u,w=h[1],h[2]
            n=len(h)
            row=dict(method=s,threshold=k,region=tag,start=a,end=b,measure=m,count=n,possible=int(((depth>=a)&(depth<=b)).sum()))
            if n>=5:
                row.update(width1=u.median(),width2=w.median(),ratio=u.median()/w.median(),
                    paired=(u/w).median(),minimum=(u/w).min(),maximum=(u/w).max())
                for e in [1,2,3]:
                    row['low'+str(e)]=(u.median()-2*e)/(w.median()+2*e)
                    row['high'+str(e)]=(u.median()+2*e)/(w.median()-2*e)
            data.append(row)
        for m in ['width','gradient']:
            for nm,l,r in [('central',.35,.65),('upper',.25,.50),('lower',.5,.75),('plate',.10,.70),('all',.10,.85)]:
                report(nm,m,l,r)
    return pd.DataFrame(data)
def inspect(path,t):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    f,ax=plt.subplots(figsize=(6,7))
    im=Image.open(path).crop((2050,180,2400,598))
    ax.imshow(im,extent=[2049.5,2399.5,597.5,179.5])
    for z in t.query("valid and method=='normal' and threshold==135").itertuples():
        c='#ffc652'if z.depth<.35 or z.depth>.65 else'#3fefff'
        ax.plot([z.left_x,z.right_x],[z.left_y,z.right_y],c=c,lw=.7,marker='.',ms=2)
    ax.tick_params(labelsize=8)
    f.tight_layout()
    f.savefig(R/'work/qa/mount_check.png',dpi=150)
def main():
    target=SRC/'Raleigh_profiles.npz'
    path=Path(os.environ.get('TITAN_RALEIGH',str(C/'collection3.jpg')))
    if '--save'in sys.argv:
        if target.exists():raise FileExistsError('locked input already present')
        np.savez_compressed(target,light=profiles(path))
    with np.load(target,allow_pickle=False)as q:d=q['light']
    if '--original'in sys.argv:assert np.array_equal(d,profiles(path))
    assert d.shape==(6,3,len(depth),len(U))
    v=record(d)
    if '--inspect'in sys.argv:inspect(path,v)
    b=readout(v)
    P.mkdir(exist_ok=True)
    for name,u in [('edges',v),('ratios',b)]:u.to_csv(P/('Raleigh_'+name+'.csv'),index=False,float_format='%.14g',lineterminator='\n')
    print(b.query("threshold==135 and method=='normal'").round(4).to_string(index=False))
if __name__=='__main__':main()

