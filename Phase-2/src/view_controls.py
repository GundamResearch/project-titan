"""Transfer direction and magnitude ratios into the three isolated geometric examples.
Compare prismatic controls of equal height and matched volume or median widths.
"""
from view_elastic import *
from forcing import array as vectors
import view_elastic as orig
PROFILE=orig.contours
def constant(case,mode):
    (v,x,y,a,b),L=PROFILE(case)
    c=np.median(a);d=np.median(b)
    # Product of linearly interpolated half-widths integrates exactly by the Simpson rule.
    mean=np.sum(np.diff(v)*(a[:-1]*b[:-1]+(a[1:]+a[:-1])*(b[1:]+b[:-1])+a[1:]*b[1:]))/6
    if mode=='volume':c,d=c*np.sqrt(mean/(c*d)),d*np.sqrt(mean/(c*d))
    return np.array([v,0.*v,0.*v,np.full_like(v,c),np.full_like(v,d)]),L
def compare(job):
    nm,shape,control=job
    pars=(nm,shape,1,0,1.,True,0.,'design',.3,135)
    assert control in ['median','volume']
    # This substitution is local to the process and always restored.
    try:
        orig.contours=lambda k,*args:constant(k,control)
        u=orig.run(pars)
    finally:orig.contours=PROFILE
    return u
def output(item):
    return np.array([[item[f'c{min(i,j):02d}{max(i,j):02d}']for j in (0,2,3,5)]for i in (0,2,3,5)])
def select(d):
    return d[(d.level==1)&(d.base_mm==0)&(d.width==1)&(d.drift)&(d.registration==0)&(d['axis']=='design')&(d.nu==.30)&(d.threshold==135)]
def main():
    candidates=list(product(['S78','H19B','H21'],['ellipse','rect'],['volume','median']))
    results=batch(compare,candidates,'o4',3)
    q=pd.read_csv(D.parent/'probe/shared_pulls.csv')
    u=vectors(q[q.pattern=='upper'])
    v=u[['x1','z1','x2','z2']].to_numpy()*[-1,-1,1,1]
    assert np.max(abs((v**2).sum(1)-1.))<1.e-12
    imports=[]
    for idx,job in enumerate(candidates):
        name,style,kind=job;entry=results[idx]
        imports.append(dict(case=name,section=style,control=kind,matrix=output(entry),volume=entry['volume_m3']))
    d=select(pd.read_csv(D/'piece_response.csv'))
    m=select(pd.read_csv(D/'piece_checks.csv')).set_index(['case','section'])
    for _,row in d.iterrows():
        imports.append(dict(case=row['case'],section=row['section'],control='profile',matrix=output(row),
                           volume=m.loc[(row['case'],row['section']),'volume_m3']))
    rows=[]
    for z in imports:
        C=z['matrix']
        w=np.sum((v@C)*v,axis=1)
        m=np.sum((v[:,:2]@C[:2,:2])*v[:,:2],axis=1)+np.sum((v[:,2:]@C[2:,2:])*v[:,2:],axis=1)
        assert np.all(w>0.)and np.all(m>0.)
        a=u.copy()
        for h in ('case','section','control','volume'):a[h]=z[h]
        a['W']=w;a['D']=m;a['Q']=w/m;rows.append(a)
    g=pd.concat(rows,ignore_index=True)
    b=['case','section','frame','height','test','mirror','interior']
    p=g.pivot(index=b,columns='control',values=['volume','W','D','Q'])
    x=p.index.to_frame(index=False)
    for stat,name in p.columns:x[stat+'_'+name]=p[(stat,name)].to_numpy()
    for stat in ('Q','W','D','volume'):
        for k in ['volume','median']:x[stat+'_vs_'+k]=x[stat+'_profile']/x[stat+'_'+k]
    assert np.max(abs(x.volume_vs_volume-1.))<1.e-8
    a=x.groupby(['case','section','frame','height','test']).agg(n=('Q_profile','size'),Qmin=('Q_profile','min'),
      Qmed=('Q_profile','median'),Qmax=('Q_profile','max'),Qratio=('Q_vs_volume','median'),Wratio=('W_vs_volume','median'),Dratio=('D_vs_volume','median'),
      Qratio_mid=('Q_vs_median','median'),Wratio_mid=('W_vs_median','median')).reset_index()
    csv('piece_pulls',x);csv('piece_total',a)
    print(a.query('section=="ellipse" and frame=="focal" and height=="high" and test in ["AP","both"]').round(5).to_string(index=False))
if __name__=='__main__':main()
