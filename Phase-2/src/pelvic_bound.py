"""Attachment, load and passive boundary on the corrected mount fits.
No imposed angular spring across loaded gaps. The high first position ensures
the scalar correction is independent of the other eight positions.
"""
from mass_bounds import *
from fractions import Fraction as F
from height_surface import operator,task
from prism import Bar,mounting
from transfer import PITCH,EA
from bernstein import Body,cum
from dataclasses import replace
from functools import lru_cache
import math
def frac(x):return F(float(x))
def dot(c,d):return sum(x*y for x,y in zip(c,d))
def opp(d):return [-x for x in d]
def work(C,f,g):return dot(f,C@g)
def upper_section(h):
    # Average traction over 80-100% of vertical height.
    A=h.num;n=h.nz
    w=np.array([q-r for q,r in zip(cum(n,F(1)),cum(n,F(4,5)))],dtype=object)
    assert w.sum()==1
    P=np.kron(np.eye(2,dtype=object),np.kron(w[:,None],np.eye(2,dtype=object)))
    c=(P.T@A@P)/h.d
    assert np.array_equal(c,c.T)
    return c
@lru_cache(None)
def tail(f):
    a,v,w=mounting()
    b=a[0].short(f)
    bars=[replace(b,x=b.x-i*PITCH)for i in [2,1,0]]
    A,z=operator(task(b,1));C=upper_section(Body(A,z['nz']))
    axes=np.vstack([v[0]-[i*PITCH,0.]for i in [2,1,0]]+[v[1]])
    return bars,C,(axes[:-1]+axes[1:])*.5,z
def face(b,s):
    h=frac(b.h)*F(9,10)
    return [frac(b.x)+h*frac(b.slope)+s*frac(b.a)/2,frac(b.z)+h]
def geometry(b,d,j):
    p=face(b,1);q=face(d,-1);y=[v-t for v,t in zip(q,p)]
    a=(p[1]-frac(j[1]))*y[0]-(p[0]-frac(j[0]))*y[1]
    assert a>0
    return [x/a for x in y],dot(y,y)**2/(a*a)
def numtxt(v):
    if isinstance(v,F):return str(v)
    if isinstance(v,list):return [numtxt(x)for x in v]
    if isinstance(v,dict):return {k:numtxt(x)for k,x in v.items()}
    return v
@lru_cache(None)
def system(tag,f):
    q,posts=unit(tag)
    P0,C,axes,checks=tail([.4,1.][f])
    pt,_,_,_=tail(1.)
    p0=[Bar(**u)for u in q['bars'][f][:2]]
    bars=P0+p0
    t=pt+[Bar(**q['bars'][1][0])]
    V=[frac(EA*np.linalg.norm(a.at(.9,1)-b.at(.9,-1)))for a,b in zip(t,t[1:])]
    H=upper_section(posts[f][0])
    U=[C,C,C,H]
    vectors=[];diagonal=[];edges=[]
    for i in range(3):
        u,g=geometry(bars[i],bars[i+1],axes[i])
        if i:edges.append(-work(U[i][:2,2:],vectors[-1],u))
        x=work(U[i][2:,2:],u,u);y=work(U[i+1][:2,:2],u,u)
        diagonal.append([x,y,g/V[i]])
        vectors.append(u)
    u,d=geometry(*p0,q['axes'][0])
    link=-work(H[:2,2:],vectors[-1],u)
    assert link<0 and max(edges)<0
    a,b,c=[sum(x)for x in diagonal]
    k,l=edges
    assert min(a,b,c)>0 and min(b-k*k/a,b-k*k/(a-diagonal[0][2]))>0
    results=dict(clamp=c-diagonal[2][0],tie=c-l*l/(b-k*k/(a-diagonal[0][2])),
        ordinary=c-l*l/(b-k*k/a),one=c-l*l/b,open=c)
    values=list(results.values())
    assert values[0]>0 and values==sorted(values)
    return dict(A=results,per_moment=link,entry_face=diagonal[2],self=diagonal,cross=edges,
           V=V,axis_check=axes.tolist(),sacral_qa=checks)
def correction(a,b,m,k):
    if k=='locked':return -b*b/a
    return (a*m*m+2*b*m-k*b*b)/(1+k*a)
def pair(d,kind):
    rows=[]
    for f in range(2):
        cfg=system(d['case'],f)
        j=kind if isinstance(kind,str)else kind[f]
        a=cfg['A'][j]
        b=cfg['per_moment']*frac(d['load'][f][0])
        m=frac(d['drive'][f])
        rows.append((a,b,m))
    return rows
def poly(base,p,control):
    (a,b,m),(u,v,r)=p
    if control=='drive':
        return [base,2*(b*m-v*r),a*m*m-u*r*r]
    if control=='k':
        return [base,base*(a+u)+v*v-b*b,base*a*u+a*v*v-u*b*b]
    if control=='passive':
        return [base,base*u+v*v,F(0)]
    raise KeyError(control)
def root_bounds(coeff):
    # All nonnegative roots. Rational enclosure by directed integer square root.
    c,b,a=coeff
    if a==0:
        assert b or c
        if not b or -c/b<0:return []
        return [[-c/b,-c/b]]
    d=b*b-4*a*c
    if d<0:return []
    q=10**58
    y=math.isqrt((d.numerator*q*q)//d.denominator)
    z=F(y,q);h=z if z*z==d else F(y+1,q)
    assert z*z<=d<=h*h
    out=[]
    for sign in ([1,-1]if d else[1]):
        lo,hi=sorted([(-b+sign*x)/(2*a)for x in [z,h]])
        if hi<0:continue
        assert lo>=0 or c==0
        assert hi-lo<F(1,10**15)
        out.append([max(lo,F(0)),hi])
    return sorted(out)
def bracket(lo,hi,p,which):
    rr=[root_bounds(poly(b,p,which))for b in [lo,hi]]
    assert len(rr[0])==len(rr[1])
    r=[]
    # For a level set of a continuous scalar function the crossing moves
    # monotonically with a vertical translation unless two roots coalesce.
    for i in range(len(rr[0])):
        l=min(rr[0][i][0],rr[1][i][0]);u=max(rr[0][i][1],rr[1][i][1])
        assert l>0 and (not i or l>r[-1][1])
        r.append([l,u])
    return r
def rounded(bounds,digits):
    if not bounds:return None,None
    a,b=bounds;f=10**digits
    return math.floor(a*f)/f,math.ceil(b*f)/f
def solve(d):
    tag=d['case'];z=d['fixed']['delta']
    lo,hi=F(z['lo']),F(z['hi'])
    assert lo*hi>0
    rows=[];details={}
    for label,model in [('clamp','clamp'),('tie','tie'),('ordinary','ordinary'),('one','one'),('open','open'),
                        ('favorable',('open','clamp')),('adverse',('clamp','open')),('relaxed',('open','clamp'))]:
        p=pair(d,model)
        k=bracket(lo,hi,p,'passive'if label=='relaxed'else'k')
        x=bracket(lo,hi,p,'drive')if label!='relaxed'else []
        base=float((lo+hi)/2)
        if label=='relaxed':
            u,v,r=p[1];lim=base+float(v*v/u)
        else:
            lim=base+float(sum((1-2*i)*correction(a,b,F(0),'locked')for i,(a,b,m)in enumerate(p)))
        row=dict(case=tag,load=d['kind'],posterior=label,start=base,limit=lim,nK=len(k),nD=len(x))
        for stem,data,digits in [('k',k,3),('d',x,9)]:
            for j in range(2):
                l,u=rounded(data[j]if len(data)>j else [],digits)
                row[stem+str(j)+'L']=l;row[stem+str(j)+'U']=u
        for side,(a,b,m)in zip(['S','H'],p):
            row.update({side+'a':float(a),side+'b':float(b),side+'m':float(m)})
        rows.append(row)
        details[label]=dict(coefficients=[list(t)for t in p],stiffness=k,drive=x)
    return rows,details
def main():
    data=json.loads((P/'mass_bounds.json').read_bytes())
    assert len(data)==9
    rows=[];det={};meta={}
    for tag in ['trace','focal','all']:
        meta[tag]=[system(tag,f)for f in range(2)]
    for d in data:
        group,z=solve(d)
        rows.extend(group);det[d['case']+'_'+d['kind']]=z
        print(d['case'],d['kind'],'tie',group[1]['k0L'],group[1]['k0U'],'drive',group[1]['d0L'],group[1]['d1L'],flush=True)
    write('pelvic_operator.json',numtxt(dict(models=meta,roots=det)))
    csv('pelvic_envelope',rows)
if __name__=='__main__':main()

