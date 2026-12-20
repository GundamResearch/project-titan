from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
import json
D=Path(__file__).resolve().parent
navy='#162f42'; green='#006c64';red='#a73b1e';gray='#526573';pale='#d9e6e5'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'xtick.color':gray,'ytick.color':gray,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42})
def save(fig,n):
 for ext in ['png','pdf']:fig.savefig(D/f'Fig{n}.{ext}',dpi=320,bbox_inches='tight',pad_inches=.10)
 plt.close(fig)
g=json.loads((D/'geometry.json').read_text())
fig,aa=plt.subplots(2,1,figsize=(8.2,5.5),gridspec_kw={'height_ratios':[1.25,1]},layout='constrained')
for ax,f in zip(aa,[1,0]):
 data=g['all'+str(f)];posts=data['bars']
 for j,b in enumerate(posts):
  h,w,x,z,s=map(b.get,['h','a','x','z','slope'])
  ax.fill([x-w/2,x+w/2,x+w/2+s*h,x-w/2+s*h],[z,z,z+h,z+h],color=('#88a6bd' if j<3 else '#81b8ab'),edgecolor=navy,lw=.65)
  ax.text(x+s*h,z+h+.03,('S'+str(3-j) if j<3 else 'D'+str(j-2)),ha='center',fontsize=8,weight='bold' if j in (2,3) else 'normal')
  if j<12:
   l=.9 if j<3 else (12-j)/10
   r=.87 if j==2 else l
   u=posts[j+1]
   ax.plot([x+s*l*h+w/2,u['x']+u['slope']*r*u['h']-u['a']/2],[z+l*h,u['z']+r*u['h']],color=red if j==2 else navy,lw=2.3 if j==2 else 1.35,marker='o',ms=2)
   ax.scatter(*data['axes'][j],marker='x',color=red if j==2 else gray,s=24)
 ax.set_aspect('equal');ax.set_xlim(0,2.34);ax.set_ylim(-.11,1.17 if f else .90);ax.axis('off')
 ax.plot([1.84,2.24],[-.07,-.07],color=navy,lw=2);ax.text(2.04,-.035,'0.4 m',ha='center',fontsize=9)
 ax.text(0,1.02,'A    Tall reconstruction' if f else 'B    Shortened control',transform=ax.transAxes,weight='bold',fontsize=12)
save(fig,1)
tab=pd.read_csv(D/'counts.csv')
names={'archive':'Reference','common':'Common moments','gap':'Matched per gap','common_gap':'Both controls','sacral_axis':'Axis with sacrum','dorsal_axis':'Axis with dorsals','half_C':'Half compliance','double_C':'Twice compliance','minus2':'Tall moments −2%','plus2':'Tall moments +2%','D1_split':'D1 uncoupled','only_D1':'Only D1 coupled','none':'None coupled','split_common_gap':'D1 off + both controls','none_common_gap':'None + both controls'}
fig,axs=plt.subplots(1,3,figsize=(8.2,5.2),layout='constrained')
for ax,q in zip(axs,[89,88,87]):
 a=tab[tab.d_pct==q].set_index('scenario').loc[list(names)]
 for y,(sc,r) in enumerate(a.iterrows()):
  c=green if y<10 else red
  ax.barh(y,r.offsets_all,color=c,height=.52)
  ax.text(r.offsets_all+1.3,y,str(int(r.offsets_all)),va='center',fontsize=9)
 ax.set_yticks(range(len(names)),list(names.values())if q==89 else [],fontsize=9)
 ax.tick_params(length=0);ax.set_xlim(0,57);ax.set_xticks([0,25,49]);ax.invert_yaxis()
 ax.set_title(f'90% and {q}%',weight='bold',fontsize=11);ax.spines['left'].set_visible(False)
 ax.axhline(9.5,c=gray,lw=.6)
fig.supxlabel('Offsets passing in both refits on all three meshes (out of 49)',fontsize=10)
save(fig,2)
t=pd.read_csv(D/'margin.csv');b=pd.read_csv(D/'corner_summary.csv')
fig,axs=plt.subplots(1,2,figsize=(8.6,4.6),layout='constrained')
colors=LinearSegmentedColormap.from_list('margin',[red,'#faefe9','#fdfdfb','#d4edeb',green])
for i,ax in enumerate(axs):
 a=(t[t.d_pct==87] if not i else b).pivot(index='y',columns='x',values='min_pct' if not i else 'minimum_pct').sort_index(ascending=False)
 ax.set_facecolor('#e9edef')
 ax.imshow(a,cmap=colors,vmin=-30,vmax=30)
 for (row,col),v in np.ndenumerate(a.to_numpy()):
  if np.isfinite(v):ax.text(col,row,f'{v:+.1f}',ha='center',va='center',fontsize=8,color='white' if abs(v)>21 else navy)
 labels=['−7.44','−3','−1','0','1','3','7.44']
 ax.set_xticks(range(7),labels,fontsize=8);ax.set_yticks(range(7),labels[::-1],fontsize=8)
 ax.set_xlabel('Cranial shift (mm)');ax.set_ylabel('Dorsal shift (mm)' if i==0 else '')
 ax.set_title(['A    Ten intact scenarios','B    Joint perturbations'][i],fontsize=11,loc='left',weight='bold')
 for k in np.arange(.5,6):ax.axhline(k,color='white',lw=1);ax.axvline(k,color='white',lw=1)
save(fig,3)

