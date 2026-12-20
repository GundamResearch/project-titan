"""TITAN. Linked illustrations of the added slack, contact and structural tests."""
from plates import *
def panels(f,y,labels):
 for i,(l,r)in enumerate(labels):
  tag(f,3,y[i],chr(65+2*i),l)
  tag(f,92,y[i],chr(66+2*i),r)
def twin(f,y,h=46):
 return [axes(f,x,y,69,h)for x in [16.5,106.]]
def segment(ax,x,y,c,marker='o',ls='-',ms=3):
 ax.plot(x,y,ls=ls,marker=marker,color=c,ms=ms,markeredgewidth=.75,lw=1.2)
def preload():
 f=new(173)
 panels(f,[6,88],[('Stiffness after settling','Share of gravity moment'),('Exact proportional assistance','A smaller attachment footprint')])
 x,y=twin(f,19,45)
 z,w=twin(f,104,44)
 d=table('restlength_tangents').query('multiplier==1 and k_joint==0 and rule=="area" and load=="gravity"')
 q=table('restlength_independent').query('level==2').drop_duplicates('name')
 for k,c,m,l in [('outline',blue,'o','-'),('extended',teal,'s','--')]:
  s=d.query('name==@k').sort_values('pre')
  segment(x,s.pre*100,s.force_gain,c,m,l)
  p=q.query('name==@k').iloc[0];x.plot(3,p.force_gain,marker='o',ms=5.3,mfc='none',color=ink,lw=0,mew=.7)
 ref(x);x.set(xticks=[.5,3,6,10],xlabel='Free shortening (%)',ylabel='High / low stiffness',ylim=(.74,1.16),xlim=(-.2,10.5))
 legends(f,51,13,[('9 gaps',blue,'-','o'),('10 gaps',teal,'--','s'),('P2',ink,'','o')])
 p=table('restlength_gaps').query('name=="extended" and rule=="area" and multiplier==1')
 for k,c,m,l in [('low',blue,'o','-'),('high',rust,'s','--')]:
  d=p.query('route==@k')
  segment(y,d.gap,d.fraction*100,c,m,l)
 y.set(xticks=[1,2,4,6,8,10],xlim=(.45,10.45),ylim=(0,55),xlabel='Gap from pelvic end',ylabel='Resisted moment (%)')
 legends(f,140,13,[('Low',blue,'-','o'),('High',rust,'--','s')])
 label(y,1.1,46,'3% shorter',ink,8.2)
 label(y,1.1,40,'10 gaps',ink,8.2)
 u=table('restlength_inverse').query('rule=="area" and multiplier==1 and body=="native" and cap==.03')
 vals=[]
 for i,(k,n) in enumerate([('low','outline'),('high','outline'),('low','extended'),('high','extended')]):
  d=u.query('name==@n and route==@k')
  a=100*d[~d.allow_slack].balanced_fraction.item()
  b=100*d[d.allow_slack].balanced_fraction.item()
  z.plot([i-.15,i+.15],[a,b],color=mid,lw=.8)
  z.scatter([i-.15],[a],s=23,marker='o',fc=blue,ec='white',lw=.5,zorder=4)
  z.scatter([i+.15],[b],s=20,marker='s',fc=rust,ec='white',lw=.5,zorder=4)
  label(z,i+.12,b+.7,f'{b:.2f}',rust,8.1,'center',b=1)
 z.set(xticks=np.arange(4),xticklabels=['Low','High','Low','High'],yticks=[0,2,4,6,8],ylim=(-.6,9.7),xlim=(-.5,3.5),ylabel='Balanced at all gaps (%)')
 z.axvline(1.5,color=grid,lw=.8)
 ft(f,34,158,'9 gaps',8.5,sub,0,'center');ft(f,68,158,'10 gaps',8.5,sub,0,'center')
 legends(f,49,97,[('No initial slack',blue,'','o'),('Slack allowed',rust,'','s')])
 s=table('restlength_uniform').query('pre==.03 and multiplier==1 and name=="extended"')
 for j,(key,c,m)in enumerate([('area',teal,'o'),('volume',purple,'s'),('common_foot',rust,'D'),('each_foot',blue,'^')]):
  d=s.query('rule==@key').set_index('route')
  a,b=100*d.loc[['low','high'],'min_share'].values
  xx=np.array([0.,1.])+(.05*j-.075)
  w.plot(xx,[a,b],color=c,lw=1.15,marker=m,ms=4,ls=['-','--','-.',':'][j])
 w.set(xlim=(-.2,1.2),ylim=(0,11),ylabel='Lowest joint share (%)',xticks=[0,1],xticklabels=['Low','High'],yticks=[0,2,4,6,8,10])
 legends(f,137,97,[('Area',teal,'-','o'),('Volume',purple,'--','s'),('Common cap',rust,'','D'),('Local caps',blue,'','^')],2)
 rule(f,3,177,81.2)
 ft(f,90,167.4,'Same posture throughout. Panels B–D allow 3% shortening. Only C requires identical support fractions.',8.45,sub,0,'center')
 present(f,'S1')
def contact():
 f=new(174)
 panels(f,[6,89],[('Exchange the route and mass','Five rules and all common mixtures'),('Optimizing the two bodies','One cycle, different allocations')])
 a,b=twin(f,21,43)
 c,d=twin(f,104,44)
 z=table('force_mixtures').query('n==4800').sort_values('reference_J')
 rank=np.arange(1,len(z)+1)
 for k,col,mk,off in [('mass_low_route_J',rust,'o',-.16),('route_high_body_J',teal,'s',.16)]:
  a.scatter(rank+off,z[k]/1000,s=7,color=col,marker=mk,ec='none')
 a.plot(rank,z.reference_J/1000,lw=1.,c=ink)
 ref(a,0)
 a.set(xlim=(-1,49),ylim=(-.8,2.26),ylabel='Work change (kJ / stride)',yticks=[-.5,0,.5,1,1.5,2],xticks=[1,12,24,36,47],xlabel='Pair ranked by reference change')
 legends(f,51,14,[('Mass',rust,'','o'),('Route',teal,'','s'),('Both',ink,'-')])
 x=z.sort_values('common_min_J')
 b.fill_between(rank,x.common_min_J/1000,x.common_max_J/1000,fc='#bee7dd')
 b.plot(rank,x.common_max_J/1000,c=teal,lw=.9)
 b.plot(rank,x.common_min_J/1000,c=teal,lw=.9)
 b.vlines(rank,x.five_min_J/1000,x.five_max_J/1000,lw=1.,color=blue)
 b.set(xticks=[1,12,24,36,47],xlim=(-1,49),ylim=(0,2.),ylabel='High − low (kJ / stride)',xlabel='Pair ranked by mixture minimum')
 label(b,10,.155,'Minimum  +0.260',teal,8.4,b=1)
 legends(f,141,14,[('Five fixed rules',blue,'-'),('All mixtures',teal,'-')])
 y=z.sort_values('both_best_J')
 c.fill_between(rank,y.independent_min_J/1000,y.independent_max_J/1000,fc='#e5e9ed')
 c.plot(rank,y.independent_min_J/1000,c=gray,lw=.9)
 c.plot(rank,y.independent_max_J/1000,c=gray,lw=.9)
 c.plot(rank,y.both_best_J/1000,color=teal,ls='-',lw=1.5)
 c.set(xlim=(-1,49),ylim=(-5.35,7.25),yticks=[-4,-2,0,2,4,6],xticks=[1,12,24,36,47],ylabel='High − low (kJ / stride)',xlabel='Pair ranked by difference of minima')
 ref(c,0)
 legends(f,51,97,[('Unmatched range',gray,'-'),('Both minimized',teal,'-')])
 label(c,3.5,4.35,'Minimum  +0.651  at optima',teal,8.25,b=1)
 dat=table('force_mixture_trace')
 for j,lo in enumerate([.19,.69]):d.axvspan(lo*100,(lo+.12)*100,color=sand,alpha=.9,lw=0)
 v=dat.u*100
 d.fill_between(v,dat.min_common_W/1e3,dat.max_common_W/1e3,color='#a9d9d2')
 d.plot(v,dat.reference_W/1000,color=blue,lw=1.)
 d.set(xlim=(0,100),xticks=[0,25,50,75,100],ylabel='Limb power change (kW)',xlabel='Stride phase (%)')
 ref(d,0)
 legends(f,141,97,[('Reference',blue,'-'),('Mixture limits',teal,'-')])
 rule(f,3,177,82.5)
 ft(f,90,167,'Each dot or vertical range is a motion pair. Work is positive joint work. The trace isolates hindlimb contributions.',8.2,sub,0,'center')
 present(f,'S4')

def twist():
 f=new(172)
 panels(f,[6,88],[('Attachment pairs in dorsal view','Twist stiffness with joint support'),('Relative effect of elevation','The transverse position matters')])
 a=axes(f,6,20,79,45,False)
 a.set(xlim=(-.005,.225),ylim=(-.043,.044),aspect='equal')
 z=table('bilateral_locations').query('layout=="outer" and high==1 and gap==1')
 for r,(kind,c) in enumerate([('parallel',blue),('crossed',rust)]):
  s=z.query('mode==@kind')
  p=s.iloc[0]
  x0=r*.114+.019;x1=x0+p.to_x-p.from_x
  w=.040
  for i,x in enumerate([x0,x1]):
   a.add_patch(Rectangle((x-.016 if i==0 else x,-.02),.016,.04,facecolor=light,edgecolor=gray,lw=.9))
   for y in [-.014,.014]:
    a.plot([x,x],[y-.004,y+.004],lw=3.5,color=teal,solid_capstyle='butt')
  for j in s.itertuples():
   a.plot([x0,x1],[j.from_y,j.to_y],color=c,lw=1.45,solid_capstyle='round',ls='-'if j.side==0 else '--')
  label(a,(x0+x1)/2,.031,kind.capitalize(),c,9.0,'center',b=1)
  label(a,(x0+x1)/2,-.031,f'{1000*p.L:.1f} mm link',sub,8.1,'center')
 ft(f,45.5,71.5,'One elevated gap. Width 40 mm. Centers 14 mm off midline.',8.2,sub,0,'center')
 b=axes(f,106,20,69,44)
 x=table('bilateral_tangent').query('level==1 and scheme=="equal_EA" and K_joint==1200000 and layout in ["outer","central"]').set_index('mode')
 for j,(m,c)in enumerate([('twist_low',blue),('twist_high',teal)]):
  p=np.arange(3)+(j-.5)*.23
  v=x.loc[['central','parallel','crossed'],m].values/1.e3
  b.vlines(p,59,v,color=c,lw=1.1);b.scatter(p,v,color=c,s=22,marker=['o','s'][j],zorder=3)
  label(b,p[2]+(j-.5)*.17,v[2]+1.85-j*.45,f'{v[2]:.2f}',c,8.15,['right','left'][j],b=1)
 b.set(xlim=(-.5,2.65),ylim=(58,79),xticks=[0,1,2],xticklabels=['Central','Parallel','Crossed'],yticks=[60,65,70,75],ylabel='End stiffness (kN m / rad)')
 ref(b,60)
 legends(f,140,13,[('Low',blue,'','o'),('High',teal,'','s')])
 c,d=twin(f,104,44)
 df=table('bilateral_tangent').query('level==1 and mode=="crossed" and layout=="outer"')
 for k,col,m,l in [('equal_EA',teal,'o','-'),('equal_volume',purple,'s','--'),('footprint',rust,'^','-.')]:
  s=df.query('scheme==@k').sort_values('K_joint')
  segment(c,range(4),s.twist_ratio.values,col,m,l)
 c.set(xlim=(-.2,3.18),ylim=(.954,1.45),xticks=range(4),xticklabels=['0.012','0.12','1.2','12'],ylabel='High / low end stiffness',xlabel='Pitch coefficient (MN m / rad)')
 ref(c);legends(f,51,97,[('Equal EA',teal,'-','o'),('Volume',purple,'--','s'),('Cap',rust,'-.','^')])
 t=table('bilateral_tangent').query('level==1 and mode=="crossed" and K_joint==1200000')
 for k,col,m,l in [('equal_EA',teal,'o','-'),('equal_volume',purple,'s','--'),('footprint',rust,'^','-.')]:
  x=t.query('scheme==@k').set_index('layout').loc[['inner','middle','outer']]
  segment(d,[4.8,10.,14.],(x.twist_ratio.values-1)*100,col,m,l)
 d.set(xlim=(3.9,15.1),ylim=(-1.75,1.5),xticks=[4.8,10,14],ylabel='Change with elevation (%)',xlabel='Offset from midline (mm)')
 ref(d,0)
 ft(f,140,97,'Same key as C   /   Pitch coefficient 1.2 MN m / rad',8.2,sub,0,'center')
 rule(f,3,177,81.3)
 ft(f,90,167,'The crossed paths can pass through each other in this idealization. Their existence in the animal is unknown.',8.35,sub,0,'center')
 present(f,'S2')
def structural():
 f=new(180)
 tag(f,3,6,'A','Longitudinal stress under 1 N')
 tag(f,93,6,'B','Deflection per unit load')
 tag(f,93,92,'C','Standing stress screen')
 palette=LinearSegmentedColormap.from_list('axial',[blue,'#92afce','#f8f7f1','#e7a67c',rust])
 post=axes(f,16,20,62,122)
 post.grid(False)
 for nm,i,x0 in [('1.000',0,-77),('1.289',1,77)]:
  a=np.load(DATA/('solid_field_'+nm+'.npz'))['data']
  a=a[abs(a[:,1])<1e-7]
  assert len(a)==15*108
  # Direct Gauss samples in the sagittal plane. No extrapolation to nodes.
  q=post.tricontourf(a[:,0]*1000+x0,a[:,2]*1000,a[:,4]/1e3,levels=np.linspace(-16,16,33),cmap=palette,extend='neither')
  s=.5*84.1735
  t=s*float(nm)
  post.plot(np.array([-s,-t,t,s,-s])+x0,[0,570,570,0,0],color=sub,lw=.65)
  arrow(post,(x0-27,594),(x0+27,594),ink,1.,6.)
  label(post,x0,625,['Prism','Flared'][i],sz=8.4,ha='center',b=1)
 post.set(xlim=(-164.66,164.66),ylim=(-4,644),xticks=[-77,77],xticklabels=['1.000','1.289'],yticks=[0,100,200,300,400,500,570],ylabel='Height from fixed root (mm)',xlabel='Tip / root AP width')
 post.spines.bottom.set_visible(False);post.tick_params(axis='x',length=0,pad=5)
 bar=f.add_axes([19/180,16/180,56/180,3.2/180])
 cb=f.colorbar(q,cax=bar,orientation='horizontal',ticks=[-16,-8,0,8,16]);cb.outline.set_linewidth(.45)
 cb.ax.tick_params(labelsize=8.)
 ft(f,48,157.6,'Longitudinal normal stress (kPa)',8.4,ink,0,'center')
 b=axes(f,106,22,69,46)
 z=table('solid_h27').query('level==2')
 for r,c,m in [(1.,blue,'o'),(98/76,teal,'s')]:
  t=z[np.isclose(z.taper,r)].sort_values('height_m')
  h=t.height_m
  b.plot(h,t.cx*1e6,c=c,lw=1.35,ls='-' if r==1. else '--')
  p=table('solid_tet10');s=p[np.isclose(p.taper,r)]
  b.scatter(s.height_m,s.cx*1e6,color=c,marker=m,s=19,ec='white',lw=.45,zorder=4)
  if r==1.:b.plot(h,t.cb*1e6,c=rust,lw=.85,ls=(0,(1.25,1.7)))
 b.set(xlim=(.01,.77),ylim=(0,None),xlabel='Free height (m)',ylabel='AP compliance (µm / N)')
 legends(f,140,14,[('Prism',blue,'-','o'),('Flared',teal,'--','s'),('Beam',rust,':')])
 ft(f,140,83,'Markers show tetrahedral checks.',8.1,sub,0,'center')
 c=axes(f,106,108,69,46)
 for k,col,m in [('short',blue,'o'),('muscle',rust,'s')]:
  t=table('active_guides').query('load=="stand" and profile==@k')
  x=t.guide;y=t.axial_plus_bending_MPa
  c.plot(x[1:-1],y.iloc[1:-1],marker=m,ms=3,lw=1.1,color=col)
  c.scatter(x.iloc[[0,-1]],y.iloc[[0,-1]],fc='white',ec=col,s=23,marker=m,zorder=5)
 ref(c,100)
 label(c,19.6,117,'100 MPa',sub,8.25,'right')
 c.set(xlim=(-.85,21.85),xticks=[0,4,8,12,16,21],ylim=(0,250),yticks=[0,50,100,150,200,250],xlabel='Support from pelvis toward head',ylabel='Section demand (MPa)')
 legends(f,139,100,[('Low',blue,'-','o'),('Muscle',rust,'-','s')])
 ft(f,140,171.4,'Open symbols include fivefold sharing at each end.',8.15,sub,0,'center')
 present(f,'S3')
def parity():
 f=new(177)
 panels(f,[6,90],[('Whole-body work at parity','Mass carried for no extra work'),('Two distributions of the same mass','Sensitivity of a narrow saving')])
 a,b=twin(f,20,45)
 c,d=twin(f,105,45)
 x=table('work_parity_curves').query("pattern=='alternating' and amp==4 and phase==0")
 a.fill_between(x.added_kg,x.low_J,x.high_J,fc='#c9e9e2')
 a.plot(x.added_kg,x.low_J,c=teal);a.plot(x.added_kg,x.high_J,c=teal)
 a.plot(x.added_kg,x.nearest_J,c=blue,lw=1.3)
 a.set(xlim=(-8,415),ylim=(-740,1130),xticks=range(0,401,100),yticks=[-500,0,500,1000],xlabel='Added mass (kg)',ylabel='Work change (J / stride)')
 ref(a,0)
 z=table('work_parity').query('n==4800').sort_values('reference_kg')
 q=z.iloc[-1]
 a.scatter([q.reference_kg],[0],s=18,c=blue,zorder=4)
 label(a,14,848,'Alternating, 4°, 0°',ink,8.3,b=1)
 label(a,183,-363,'174 kg',blue,8.25,b=1)
 legends(f,50,13.5,[('Reference',blue,'-'),('Common mixtures',teal,'-')])
 rank=np.arange(1,48)
 b.vlines(rank,z.first_kg,z.last_kg,color=teal,lw=1.)
 b.scatter(rank,z.reference_kg,color=blue,s=8,zorder=3)
 ref(b,q.thin_kg)
 label(b,2,314,'Thin layer, 290 kg',ink,8.2)
 b.set(xlim=(-.5,48.5),ylim=(0,332),yticks=[0,100,200,300],xticks=[1,12,24,36,47],xlabel='Pair ranked by reference crossing',ylabel='Added mass at parity (kg)')
 legends(f,141,13.5,[('Reference',blue,'','o'),('Range',teal,'-')])
 u=table('work_distribution').query('n==4800 and mandatory_share==0').pivot(index=['pattern','amp','phase'],columns='distribution',values='attained_J').sort_values('scaled')
 c.vlines(rank,u.scaled,u.thin,color=mid,lw=.9)
 for series,m,color in [('scaled','o',blue),('thin','s',rust)]:
  c.scatter(rank,u[series],marker=m,c=color,ec='none',s=10,zorder=3)
 ref(c,0)
 label(c,5.4,188,'+174 J',rust,8.1,b=1)
 label(c,2.6,-50,'−5 J',blue,8.1,b=1)
 c.set(xlim=(-.5,48.5),ylim=(-90,878),yticks=[0,200,400,600,800],xticks=[1,12,24,36,47],ylabel='Minimum change (J / stride)',xlabel='Pair ranked by scaled minimum')
 legends(f,52,98.5,[('Scaled to 290 kg',blue,'','o'),('Thin',rust,'','s')])
 e=table('work_distribution').query("n==19200 and mandatory_share<=.02 and distribution=='scaled'")
 for name,col,m,ls in [('attained_J',blue,'o','-'),('lower_bound_J',teal,'s','--')]:
  segment(d,e.mandatory_share*100,e[name],col,m,ls)
 d.set(xlim=(-.05,2.1),ylim=(-6.6,6.6),xticks=[0,.5,1,1.5,2],yticks=[-6,-3,0,3,6],xlabel='Required reference share (%)',ylabel='Work change (J / stride)')
 ref(d,0)
 label(d,.02,4.9,'Alternating, 4°, 0°',ink,8.3,b=1)
 legends(f,141,98.5,[('Attained',blue,'-','o'),('Lower bound',teal,'--','s')])
 rule(f,3,177,82.1)
 ft(f,90,171,'The elevated path is present even at zero additional mass. Each comparison holds motion fixed.',8.45,sub,0,'center')
 present(f,'S5')
def motion_search():
 f=new(179)
 panels(f,[6,90],[('Contact admits different movements','Work at the same motion'),('When each body chooses separately','One additional choice can change the sign')])
 a,b=twin(f,21.,44)
 c,d=twin(f,105,45)
 q=table('movement_choice').query('n==19200 and guard').copy()
 z=q.query('seed==0 and split=="nearest"').sort_values('speed')
 x=np.arange(3)
 for k,t,col,m in [('low',-.22,blue,'o'),('high',0.,rust,'s'),('common',.22,teal,'D')]:
  a.vlines(x+t,0,z[k].values,lw=1.45,colors=col)
  a.scatter(x+t,z[k],c=col,s=18,marker=m,zorder=3)
  if k=='common':
   for j,y in enumerate(z[k]):label(a,x[j]+t+.05,y+98,str(y),teal,8.1,ha='center',b=1)
 a.set(xticks=x,xticklabels=['1.80','2.05','2.30'],ylim=(0,1500),xlim=(-.5,2.55),yticks=[0,300,600,900,1200,1500],ylabel='Admitted of 4096',xlabel='Speed (m/s)')
 legends(f,51,14,[('Low',blue,'','o'),('High',rust,'','s'),('Both',teal,'','D')])
 for split,cm,j,marker in [('nearest',blue,-.1,'o'),('ramp',teal,.1,'s')]:
  g=q.query('seed==0 and split==@split').sort_values('speed')
  b.vlines(x+j,g.paired_min_J/1000,g.paired_max_J/1000,color=cm,lw=1.3)
  b.scatter(x+j,g.median_paired_J/1000,c=cm,s=24,marker=marker,zorder=3)
  data=q.query('split==@split and speed==2.3').set_index('seed').loc[[61841597,19381417,0]]
  c.vlines(x+j,0,data.own_delta_J/1e3,color=cm,lw=1.4)
  c.scatter(x+j,data.own_delta_J/1e3,c=cm,s=24,marker=marker,zorder=3)
 b.set(xticks=x,xticklabels=['1.80','2.05','2.30'],ylim=(-.15,2.55),xlim=(-.55,2.55),yticks=[0,.5,1.,1.5,2.,2.5],ylabel='High − low (kJ / stride)',xlabel='Speed (m/s)')
 legends(f,141,14,[('Reference',blue,'-','o'),('Gradual',teal,'-','s')]);ref(b,0)
 c.set(xticks=x,xticklabels=['A','B','Pooled'],xlim=(-.55,2.6),yticks=[0,1.,2.,3.],ylim=(-.82,3.2),ylabel='Difference of minima (kJ)',xlabel='Candidate menu at 2.30 m/s')
 label(c,1.25,-.53,'−0.451',teal,8.2,b=1)
 label(c,1.02,.34,'+0.017',blue,8.2,b=1)
 ref(c,0);legends(f,51,98,[('Reference',blue,'-','o'),('Gradual',teal,'-','s')])
 v=table('movement_margin').query('n==19200 and dx_mm>=0')
 for k,col,m in [(False,rust,'o'),(True,teal,'s')]:
  pts=v[v.low_admit==k];segment(d,pts.dx_mm,pts.new_difference_J*.001,col,m,ms=3.4)
 d.axvspan(.028,.029,color=blue,alpha=.35)
 ref(d,0)
 d.set(xlim=(-.004,.104),ylim=(-.74,1.18),xticks=[0,.025,.05,.075,.10],xticklabels=['0','.025','.050','.075','.100'],yticks=[-.5,0,.5,1],ylabel='Difference of minima (kJ)',xlabel='Additional foot advance (mm)')
 label(d,.039,.56,'5 mm margin met',teal,8.35,b=1)
 label(d,.039,-.42,'0.028 to 0.029 mm',blue,8.15,b=1)
 legends(f,141,98,[('Low excluded',rust,'-','o'),('Low admitted',teal,'-','s')])
 rule(f,3,177,82.3)
 ft(f,90,171.5,'Candidate sets constrain the optima. Panel D tests the gradual allocation in menu B at 2.30 m/s.',8.4,sub,0,'center')
 present(f,'S6')
if __name__=='__main__':
 for i,fn in enumerate([preload,twist,structural,contact,parity,motion_search]):
  if not any(k.isdigit()for k in sys.argv) or str(i+1)in sys.argv:fn()
