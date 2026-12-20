"""Offline exhibition data. Extract exact CSV fields and retain source-row numbers."""
import gzip,base64,json,shutil,os
import numpy as np,pandas as pd
from paths import *
def array(path,query=None,cols=None):
 d=pd.read_csv(path);d['source_row']=np.arange(2,2+len(d))
 if query:d=d.query(query)
 if cols:d=d[cols.split()+['source_row']]
 return json.loads(d.to_json(orient='records',double_precision=13,force_ascii=False))
def make():
 D={}
 def tab(name,q=None,col=None):return array(RES/(name+'.csv'),q,col)
 D['inc']=tab('incremental_work',"dx==0 and method=='native' and multiplier==1 and rule in ['area','volume']")
 D['incPts']=tab('incremental_profiles')
 D['outlines']=array(DATA/'mount_sections.csv')
 D['mt']=array(DATA/'mount_route.csv','guide<=10')
 D['icross']=tab('incremental_roots',"dx==0 and multiplier==1 and rule in ['area','volume']")
 D['align']=tab('alignment',"scheme in ['area','volume','conservative','rigid','isolated']")
 D['roots']=tab('alignment_crossings')
 D['lengths']=tab('long_links',"budget=='same_section' and pattern in [1,13]")
 D['flex']=tab('active_equilibrium','cells==24')
 D['ostrich']=tab('B4_contrasts')
 D['section']=tab('sharing_threshold','pattern==1')
 D['APmm']=float(pd.read_csv(RES/'budget_sections.csv').iloc[0].ap_mm)
 D['stations']=array(DATA/'guide_nodes.csv',"species=='acro'")
 D['statics']=tab('statics')
 D['cuts']=tab('cuts')
 D['guides']=tab('guide_loads')
 D['mass']=tab('mass_scenarios')
 D['modes']=tab('modal_network',"region=='trunk'")
 D['rods']=tab('rod_patterns',"cells==24 and shortening==.03")
 D['pressure']=tab('space_budget',"angle==3 and fibre_ratio==.55")
 D['motion']=tab('work_resolved','n==4800','match pattern amp phase n split feasible low_mass_kg high_mass_kg low_margin_m high_margin_m low_total_J high_total_J delta_total_J delta_leg_J delta_axial_J low_reason high_reason low_max_mu high_max_mu')
 D['controls']=tab('comparison')
 D['transfer']=tab('host_transfer')
 D['summary']=tab('B1_summary',"group=='pooled'")
 D['croc']=tab('B2_declines')
 D['checks']=read_json(RES/'holdout_score.json')
 D['dynamics']=tab('dynamic_response','baseline_scale==1')
 D['tensors']=tab('torsion','assumed_prestretch==0 and halfwidth_m==.018')
 D['intrinsic']=tab('axial_sweep',"match=='native' and amplitude_deg==0")
 D['regions']=tab('network_ranges')
 D['excursion']=tab('exact_excursion')
 D['transient']=tab('head_trace')
 D['surface']=tab('response_surface')
 D['thresholds']=tab('thresholds',"load in ['stand','pull'] and matching!='ballast'")
 D['workBounds']=tab('force_mixtures','n==4800')
 D['preGap']=tab('restlength_gaps','multiplier==1')
 D['preK']=tab('restlength_tangents','multiplier==1 and pre==.03 and k_joint==0 and load=="gravity"')
 D['preInv']=tab('restlength_inverse','multiplier==1 and cap==.03 and body=="native" and allow_slack')
 D['bilat']=tab('bilateral_tangent','level==1')
 D['bands']=tab('bilateral_locations')
 D['parity']=tab('work_parity','n==4800')
 D['paritySeries']=tab('work_parity_curves')
 D['distribution']=tab('work_distribution','n==4800 and mandatory_share==0 and distribution=="thin"')
 D['menu']=tab('movement_choice','n==19200')
 D['pad']=tab('movement_margin','n==19200')
 D['version']='1.4 / 2026-12-18'
 return D
def wrap_glb(M):
 # Optional local GLB browser transport, kept in the model archive on I:.
 # The public paper data tables and fallback do not depend on it.
 def enc(p):return base64.b64encode(gzip.compress(p.read_bytes(),compresslevel=6,mtime=0)).decode()
 files=['TITAN_animated','TITAN_axial','TITAN_muscle']
 dst=M/'Exports/TITAN_web.js'
 with dst.open('w',encoding='ascii')as h:
  h.write('window.TITAN_mesh={')
  for key,name in zip(['life','axial','muscle'],files):h.write(key+':"'+enc(M/'Exports'/(name+'.glb'))+'",\n')
  h.write('};\n')
 print('web 3D transport',dst.stat().st_size)
def build():
 lab=OUT/'lab';a=lab/'assets';a.mkdir(exist_ok=True,parents=True)
 d=make();p=a/'readings.js'
 p.write_text('window.TITAN='+json.dumps(d,ensure_ascii=False,separators=(',',':'),allow_nan=False)+';',encoding='utf8')
 print(p.stat().st_size,'bytes local tables', {k:len(v)for k,v in d.items()if isinstance(v,list)})
 if 'TITAN_3D'in os.environ and OUT==ROOT:
  m=Path(os.environ['TITAN_3D'])
  if (m/'Exports/TITAN_animated.glb').exists():
   if not (m/'Exports/TITAN_web.js').is_file() or (m/'Exports/TITAN_web.js').stat().st_mtime<max(f.stat().st_mtime for f in (m/'Exports').glob('TITAN_*.glb')):wrap_glb(m)
   from PIL import Image
   for tag,name in [('Animal','animal'),('Paths','axial'),('Anatomy','muscle')]:
    im=Image.open(m/'Previews'/(tag+'.png'));im.thumbnail((1570,780))
    im.save(a/(name+'.webp'),quality=91,method=5)
  dep=ROOT/'work/js/node_modules'
  if dep.is_dir():
   for old,new in [('@fontsource-variable/source-sans-3/files/source-sans-3-latin-wght-normal.woff2','source-sans.woff2'),('@fontsource-variable/source-sans-3/LICENSE','Source-Sans-OFL.txt'),('three/LICENSE','Three-MIT.txt')]:
    shutil.copyfile(dep/old,a/new)
if __name__=='__main__':build()