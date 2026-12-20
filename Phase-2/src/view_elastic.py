"""O3. Original-view scenarios. Uniform parameter-height tractions on both faces.
AP/ML registrations are hypothetical. Solver in iso3, H27 in quadratic.
"""
from view_profiles import *
from iso3 import response,batch
from quadratic import quadratic
from itertools import product
def contours(nm,o='design',c=135,register=0.,breadth=1.,drift=True):
    if nm=='H21':
        r=pd.read_csv(R/'data/2A3.csv').sort_values('y_px',ascending=False)
        h,z=(940-r.y_px.values)/840,(940-r.y_px.values)/3.05
        l=(r.A_left.values-310)/3.05;q=(r.A_right.values-310)/3.05
        u=(r.B_left.values-750)/3.05;v=(r.B_right.values-750)/3.05
    else:
        h,z,l,q=physical('H19B' if nm=='H19B' else 'S7',o,c)
        if nm=='S78':
            _,_,u,v=physical('S8',o,c)
        else:
            assert nm=='H19B'
            v=np.full(len(h),19.5);u=-v
    assert np.all(np.diff(z)>0)
    t=z/z[-1]
    u,v=(np.interp(t+register,t,d)for d in (u,v))
    a,b=(q+l)*.5,(v+u)*.5
    if not drift:a*=0.;b*=0.
    return np.array([t,a-a[0],b-b[0],.5*(q-l),.5*(v-u)*breadth]),z[-1]
def geometry(case,return_grid=False):
    nm,section,n,offset,scale,drift,shift,o,nu,cut=case
    (v,x,y,a,b),L=contours(nm,o,cut,shift,scale,drift)
    nx,ny,m=[(3,2,1),(5,3,1),(7,4,1),(8,5,2)][n]
    # Each adjacent measured pair is linearly interpolated. Refinement preserves geometry.
    ls=np.r_[-offset/L,0,v,.35,.55,.70,.90,1].round(12)
    if offset:ls=np.r_[ls,np.linspace(-offset/L,0,1+int(np.ceil(offset/10)))].round(12)
    ls=np.unique(ls);ls=np.r_[np.concatenate([np.linspace(p,q,2*m,endpoint=False)for p,q in zip(ls,ls[1:])]),1.]
    h=ls[None,None,:]
    x,y,a,b=(np.interp(ls,v,u)for u in (x,y,a,b))
    i=np.linspace(-1,1,2*nx+1)[:,None,None];j=np.linspace(-1,1,2*ny+1)[None,:,None]
    if section=='ellipse':X=x+a*i*np.sqrt(1-.5*j*j);Y=y+b*j*np.sqrt(1-.5*i*i)
    else:
        assert section=='rect'
        X=x+a*i;Y=y+b*j
    Z=h*L+offset
    xyz=1.e-3*np.stack(np.broadcast_arrays(X,Y,Z),axis=-1);shape=xyz.shape[:3]
    if return_grid:return xyz,ls
    xyz=xyz.reshape(-1,3)
    g=np.arange(len(xyz)).reshape(shape)
    ix=g[0:-1:2,0:-1:2,0:-1:2].reshape(-1,1)
    conn=ix+g[:3,:3,:3].transpose(2,1,0).ravel()
    w=np.ones(ny*2+1);w[1:-1]=2;w[1::2]=4;w/=w.sum()
    q=np.zeros((len(ls),2))
    for k,(p0,p1)in enumerate([(.70,.90),(.35,.55)]):
        for z in range(0,len(ls)-1,2):
            if ls[z]<p0-1.e-10 or ls[z+2]>p1+1.e-10:continue
            q[z:z+3,k]+=np.array([1.,4.,1.])*(ls[z+2]-ls[z])/(6*(p1-p0))
        assert abs(q[:,k].sum()-1)<1.e-10 and abs(q[:,k]@ls-.5*(p0+p1))<1.e-10
    # Each of four uniform face loads has 3 directional components.
    F=np.zeros((len(xyz),3,12))
    for side,u in enumerate([0,-1]):
        for k in range(2):
            for t in range(3):F[g[u],t,k*6+side*3+t]=np.outer(w,q[:,k])
    assert np.allclose(F.sum(0),np.tile(np.eye(3),(1,4)),rtol=0.,atol=2e-13)
    for s in [0,6]:
        assert np.max(abs(F[:,0,s:s+4:3].T@xyz[:,1:]-F[:,0,s]@xyz[:,1:]))<1e-11
    return xyz,conn,F,[g[:,:,0].ravel()]
def scores(C):
    out={}
    tests=[('balanced',0,3,1.),('shift_right',0,9,1.),('shift_left',6,3,1.),('imbalance_right',0,3,2.),('imbalance_left',0,3,.5)]
    for name,i,j,f in tests:
        y=np.zeros(len(C));y[i]=-1;y[j]=f
        den=np.diag(C)@y**2
        q=y@C@y
        out['W_'+name]=q;out['D_'+name]=den;out['Q_'+name]=q/den
        assert q>0
    out.update(correlation=C[0,3]/np.sqrt(C[0,0]*C[3,3]),opt_force_ratio=C[0,3]/C[3,3])
    for tag in ['shift','imbalance']:
        out[tag+'_factor']=min(out['Q_'+tag+'_'+name]for name in ('right','left'))/out['Q_balanced']
    out['pass_Q']=bool(out['Q_balanced']<.05)
    out['pass_shift']=bool(out['shift_factor']>5)
    out['pass_imbalance']=bool(out['imbalance_factor']>5)
    return out
names='case section level base_mm width drift registration axis nu threshold'.split()
def run(u):
    xyz,conn,f,feet=geometry(u)
    C,T,m,X,d=response(xyz,conn,f,feet,nu=u[8],assembler=quadratic)
    z=dict(zip(names,u));z.update(scores(C))
    z.update(height_mm=xyz[:,2].max()*1000,**d,**{f"c{i:02d}{j:02d}":C[i,j]for i,j in zip(*np.triu_indices(len(C)))})
    return z
def tasks():
    for nm,s in product(['S78','H19B','H21'],['ellipse','rect']):
        base=[nm,s,1,0,1.,True,0.,'design',.3,135]
        changes={2:[0,1,2],3:[100,200],4:[.75,1.25,2.],5:[False],8:[.2,.4]}
        if nm!='H19B':changes[6]=[-.05,.05]
        if nm!='H21':changes.update({7:['left','right','inside','fitted'],9:[90,180]})
        for key,values in changes.items():
            for v in values:
                a=base.copy();a[key]=v
                yield tuple(a)
def main():
    arg=list(tasks())
    if '--pilot'in sys.argv:arg=[a for a in arg if a[2]==0]
    print('O3',len(arg),flush=True)
    z=pd.DataFrame(batch(run,arg,'o3',3))
    core=z[(z.width==1.)&(z.base_mm==0)&(z.drift)&(z.registration==0)&(z.nu==.30)&(z.threshold==135)&(z['axis']=='design')]
    print(core.iloc[:,:3].join(core[['Q_balanced','Q_shift_right','Q_imbalance_right','shift_factor','imbalance_factor','pass_Q']]).to_string(index=False))
    if '--pilot'in sys.argv:return
    csv('piece_checks',z[names+['height_mm','dof','cells','jac_ratio','jac_min','volume_m3','residual','max_force','max_moment','cross','reciprocity']])
    csv('piece_response',z[names+[k for k in z if len(k)>=3 and k[0]=='c' and k[1:].isdigit()]])
    csv('piece_work',z[names+list(scores(np.eye(12)).keys())])
    print(z.groupby(['case','section'])[['pass_Q','pass_shift','pass_imbalance']].mean())
if __name__=='__main__':main()
