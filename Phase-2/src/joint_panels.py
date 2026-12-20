"""Figure S14. Signed counts for actual placement levels and diagnostic margins."""
from si_panels import *
def get():
    z=pd.read_csv(ROOT/'experiments/interaction/tables/joint.csv')
    i=['case','level','factor','x','y','height']
    z['height']=z[['s','d']].min(axis=1)//10
    u=z[z.s==900].set_index(i).U2.to_frame('forward').join(z[z.d==900].set_index(i).U2.rename('exchange')).reset_index()
    assert len(u)==4410 and (u.forward>u.exchange).all()
    u['score']=np.minimum(u.forward,-u.exchange)
    u['reverse']=u.score>0
    u['st']=np.sign(u.forward.astype(float))+np.sign(u.exchange.astype(float))
    x=u.groupby('height').reverse.sum().tolist()
    assert x==[1470,1260,843],x
    return u
def make(zh=False):
    u=get()
    def l(a,b):return b if zh else a
    if zh:mpl.rcParams['font.family']=['Microsoft YaHei','Arial','DejaVu Sans']
    f=fig(8.8)
    tl=['−7.44','−3','−1','0','1','3','7.44']
    for n,d in enumerate([89,88,87]):
        start=16+n*56
        t=u[u.height==d]
        h=box(f,start,12,48,45)
        g=t.groupby(['x','y'])
        unique=g['reverse'].sum().sort_index()
        assert len(unique)==49
        at=list(sorted(t.x.unique()))
        h.set_xlim(-.5,6.5);h.set_ylim(-.5,6.5)
        for ax in h.spines.values():ax.set_visible(False)
        for (x,y),a in g:
            i=at.index(x);j=at.index(y)
            count=int(a.reverse.sum())
            assert len(a)==30
            assert count in (0,3,30)
            sign='+'if a.st.mean()>0 else '−'
            c='#126962' if count==30 else '#efd29b'if count else '#f4e5de'if sign=='+'else '#e1e7f1'
            h.add_patch(Rectangle((i-.49,j-.49),.98,.98,fc=c,ec='white',lw=.4))
            label='30'if count==30 else str(count)if count else sign
            tag(h,i,j,label,white if count==30 else ink,7.35 if count else 9.6,'center',weight='bold' if count!=30 else 'normal')
        h.set_xticks(range(7),tl);h.set_yticks(range(7),tl if n==0 else [])
        h.tick_params(axis='both',length=0,pad=3,labelsize=7.4)
        if n==0:h.set_ylabel(l('Dorsal offset (mm)','背侧偏移量（mm）'))
        h.set_xlabel(l('Cranial offset (mm)','向头端偏移量（mm）'))
        head(f,start-.4,6,'ABC'[n],f'90% ↔ {d}%')
        val=int(t.reverse.sum())
        f.text((start+24)/180,1-75/H(f),f'{val:,} / 1,470',ha='center',weight='bold',fontsize=9.4,color=ink)
    f.text(.526,1-84/H(f),l('Reversals out of 30 per cell       +  Tall lower in both orders       −  Tall higher in both orders',
    '每格显示 30 次对调中的反转次数       +  两种顺序下高背储能均较低       −  均较高'),ha='center',fontsize=8,color=gray)
    if zh:
        f.savefig(ROOT/'report/plates/joint.png',dpi=330);plt.close(f)
    else:export(f,14)
if __name__=='__main__':
    make()
    if '--zh'in sys.argv:make(True)
