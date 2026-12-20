"""O1/O2. Published projections, detached pieces and a partial shaft.
All measured dimensions are of the plates. No claim to remeasure a specimen.
"""
from pathlib import Path
import json,os,sys
import numpy as np,pandas as pd
from functools import lru_cache
R=Path(__file__).resolve().parents[1];SOURCE=R/'views/input'
D=Path(os.environ.get('TITAN_OUT',str(R)))/'views';D.mkdir(exist_ok=True,parents=True)
def csv(n,rows):pd.DataFrame(rows).to_csv(D/(n+'.csv'),index=False,lineterminator='\n',float_format='%.14g')
def dump(n,d): (D/(n+'.json')).write_text(json.dumps(d,indent=2,allow_nan=False,default=lambda u:u.item()),encoding='utf8')
@lru_cache(1)
def source():
    x=pd.read_csv(SOURCE/'measures.csv');s=pd.read_csv(SOURCE/'scale.csv')
    assert len(x)==3*5*3*33 and (x.span>0).all()
    assert np.max(np.abs(np.hypot(x.x0-x.x1,x.y0-x.y1)-x.span))<2.e-6
    return x,s.assign(ratio=s.mm/s.px)
@lru_cache(1)
def calibration():
    p,s=source()
    k=s[s.cut==135].groupby('element').ratio.median().to_dict()
    k.update(page=25.4*8/72/2.4,piece=300/295,centra=np.median([k[t]for t in ('D6','C9','Ca11')]))
    return k
def physical(nm,orient='design',cut=135,factor=None):
    p,_=source()
    u=p[(p.view==nm)&(p['axis']==orient)&(p.cut==cut)].sort_values('h')
    if factor is None:factor='H_bar' if nm=='H19B'else 'piece'
    r=calibration()[factor]
    h=u.h.to_numpy()
    z=(h-h[0])*float(u.pixels.iloc[0])*r
    return h,z,u.left.to_numpy()*r,u.right.to_numpy()*r
def rotated(h,z,a,b,ang):
    # +x is the right side of the lateral view. The shaft leans toward -x.
    c=np.cos(np.radians(ang));s=np.sin(np.radians(ang))
    def coord(x):return c*x-s*z,c*z+s*x
    l,zl=coord(a);r,zr=coord(b)
    # Admit only complete horizontal transects with one crossing at each side.
    y=z*c
    def hit(p,q,v):
        j=np.flatnonzero((np.minimum(q[:-1],q[1:])<=v)&(np.maximum(q[:-1],q[1:])>v))
        if len(j)!=1:return np.nan
        i=j[0]
        return p[i]+(v-q[i])*(p[i+1]-p[i])/(q[i+1]-q[i])
    return np.array([hit(r,zr,v)-hit(l,zl,v)for v in y])
def main():
    p,s=source();cal=calibration()
    rows=[];x23=[];typ=[]
    for key,u in s.groupby(['element','cut']):
        kin=u.element.iloc[0]
        rows.append(dict(source=kin,cut=key[1],n=len(u),nominal_mm=u.mm.iloc[0],
                         median_px=u.px.median(),low=u.ratio.min(),mm_per_px=u.ratio.median(),high=u.ratio.max()))
    csv('calibrations',rows)
    for (nm,o,c),q in p.groupby(['view','axis','cut']):
        unit=['H_bar'] if nm=='H19B'else [v for v in cal if v!='H_bar']
        for k in unit:
            h,z,a,b=physical(nm,o,c,k);w=b-a
            lo=np.median(w[h<=.30]);hi=np.median(w[h>=.70]);mid=np.median(w)
            typ.append(dict(view=nm,axis=o,cut=c,scale=k,mm_per_px=cal[k],length=z[-1]/.80,min_mm=w.min(),
                            low_mm=lo,median_mm=mid,top_mm=hi,max_mm=w.max(),top_over_low=hi/lo,
                            error_76=(lo/76-1)if nm=='S7'else None,error_98=(hi/98-1)if nm=='S7'else None,
                            error_60=(mid/60-1)if nm=='H19B'else None))
        if nm=='H19B':
            for angle in [0.,15.,23.,np.rad2deg(np.arctan(179/297)),35.]:
                v=w if angle==0. else rotated(h,z,a,b,angle)
                x23.append(dict(axis=o,cut=c,angle=angle,n=np.isfinite(v).sum(),minimum=np.nanmin(v),
                                median=np.nanmedian(v),maximum=np.nanmax(v),qualified=np.nanmedian(v)/60-1))
    csv('projected',typ);csv('oblique',x23)
    t=pd.DataFrame(typ)
    main=t[(t['axis']=='design')&(t.cut==135)&(t.scale.isin(['piece','H_bar']))]
    print(main.to_string(index=False)); x=pd.DataFrame(x23)
    g=x[(x['axis']=='design')&(x.cut==135)]
    print(g.to_string(index=False))
    a=main[main.view=='S7'].iloc[0]
    b=main[main.view=='H19B'].iloc[0]
    m=physical('S8')[3]-physical('S8')[2]
    n=physical('S7')[3]-physical('S7')[2]
    direct=dict(O1=bool(abs(a.error_76)<=.15 and abs(a.error_98)<=.15 and a.top_mm>a.low_mm),
                O2=bool(abs(b.error_60)<=.2),lo_ratio=(m/n).min(),median_ratio=np.median(m/n),hi_ratio=(m/n).max(),
                normal=b.median_mm,angled=g.loc[g.angle==23,'median'].item(),scales=cal)
    dump('plate_score',direct)
    print(direct)
if __name__=='__main__':main()
