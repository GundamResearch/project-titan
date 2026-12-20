"""Test the numerical outputs and compare a replay to the unmodified reference.
The tolerances here define numerical portability, not confidence in fossil reconstructions.
"""
import sys,os,math,json,hashlib
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/'src'),str(Path(__file__).resolve().parents[1])]
import numpy as np
import pandas as pd
from paths import *
from reproduce import check_locks
def table(n):return pd.read_csv(RES/(n+'.csv'))
checks=[]
def require(k,condition):
 if not condition:raise AssertionError(k)
 checks.append(k)
def physics():
 s=pd.read_csv(DATA/'source_reconstruction.csv')
 require('four deposited endpoints',len(s)==4 and abs(s.error_kg).max()<1e-7 and abs(s[['error_x','error_z']]).max().max()<1e-9)
 a=pd.read_csv(DATA/'oriented_shells.csv')
 require('two volume integrations',a.oriented_m3.min()>0 and a.rel_err_volume.max()<1e-9 and a.rel_err_inertia.max()<1e-8)
 a=table('mass_scenarios')
 z=a.query("matching=='native'").set_index('profile')
 require('published envelopes',abs(z.loc['sail','kg']-7203.54221546)<1e-5 and abs(z.loc['fat','kg']-8364.090821387)<1e-5)
 require('matched masses',all(q.kg.max()-q.kg.min()<1.e-6 for _,q in a[a.matching!='native'].groupby('matching')))
 require('positive centroidal inertia',(a.Ipitch>0).all() and (a.Iroll*a.Iyaw>a.Ixz**2).all())
 s=table('statics')
 require('complete load grid',len(s)==108 and (s.peak_extensor_N>=0).all())
 require('all cuts',len(table('cuts'))==21*len(s) and len(table('guide_loads'))==22*len(s))
 st=s.query("matching=='native' and load=='stand'").set_index('profile')
 require('support contrast',st.loc['fat','peak_extensor_N']>st.loc['short','peak_extensor_N']>st.loc['muscle','peak_extensor_N'])
 d=table('active_equilibrium')
 require('deformed equilibrium',d.max_residual_m.max()<1e-7 and d.independent_max_tip_difference_m.max()<1e-7 and d.base_moment_error_Nm.max()<1e-4)
 require('analytic compliance',table('uniform_theory').err.max()<1e-11)
 d=table('modal_network').query("region=='trunk' and model=='prism' and topology=='shared' and not equal_volume").sort_values('mode')
 require('stiffness reversal',len(d)==13 and 3.7<d.iloc[0].gain<3.8 and .3<d.iloc[-1].gain<.35)
 d2=table('modal_network').query("region=='trunk' and model=='elastic' and topology=='shared' and not equal_volume").sort_values('mode')
 require('cantilever and solid differ',len(d2)==13 and d2.iloc[0].gain>3.7 and .28<d2.iloc[-1].gain<.30)
 require('solid check across solvers',abs(table('solid_tet10').cx_rel_to_H27fine).max()<.02)
 require('patch check across solvers',abs(table('face_independent').query('level==2').difference_rel).max()<.0011)
 require('outline check across solvers',abs(table('outline_independent').query('refinement==2').error_relative).max()<.00012)
 b=table('bilateral_independent').query("level==2 and mode=='crossed'").iloc[0]
 require('failed torsion forecast retained',.985<b.high_low<.995 and abs(b.ratio_error)<.0002 and not read_json(RES/'bilateral_forecast.json')['J2'])
 c=table('controlled').query("case=='outline' and load=='gravity' and k_Nm_rad==0").iloc[0]
 require('motion versus load control',c.imposed_gain>1>c.force_gain and abs(c.force_gain*c.high_compliance-c.low_compliance)<1e-12)
 r=read_json(RES/'response_validation.json')
 require('dynamic integration',r['unstable']==0 and r['max_adaptive_diff_m']<1e-7 and r['max_energy_residual']<1e-3)
 d=table('inverse_work_convergence').query('n==11520')
 require('work balance',abs(d.net_J).max()<1e-4 and d.power_RMS_relative.max()<1.e-6)
 require('stance and segment lengths',table('gait').foot_drift_m.max()<1e-6 and table('gait').leg_error_m.max()<1e-6)
 d=table('work_resolved').query("n==4800 and split=='nearest' and feasible")
 p=d.query("match=='native'");h=d.query("match=='ballast'")
 require('on contact-feasible intersection',len(p)==47 and p.delta_total_J.min()>850 and p.delta_axial_J.max()<0 and p.delta_leg_J.min()>0)
 require('mass placement flips sign',d.query("match=='fixed'").delta_total_J.max()<0 and h.delta_total_J.min()<0<h.delta_total_J.max())
 c=table('work_resolved_convergence').query('n_coarse==4800').iloc[0]
 require('resolved work convergence',c.flips==0 and c.common==235 and c.max_delta_error_J<.9)
 w=table('force_mixtures').query('n==4800')
 require('common contact mixtures',len(w)==47 and w.common_lower_bound_J.min()>0 and (w.common_min_J+1e-6>=w.common_lower_bound_J).all() and w.max_cone_excess_N.max()<1e-5)
 require('independent contact mixtures',w.independent_min_J.max()<0 and w.independent_max_J.min()>0 and w.both_best_lower_bound_J.min()>0)
 require('path exchange closure',max(abs(w.mass_low_route_J+w.route_high_body_J-w.reference_J))<1.e-6 and max(abs(w.mass_high_route_J+w.route_low_body_J-w.reference_J))<1.e-6)
 require('sign-cell LP check',table('force_mixture_lp').error.max()<1e-3)
 r=table('restlength_independent').query('level==2')
 require('independently preloaded solids',len(r)==4 and max(abs(r.force_rel))<.0001 and max(abs(r.slack_rel))<.0004 and min(r.min_eig)>0)
 c=table('restlength_uniform').query("rule=='area' and multiplier==1 and pre==.03")
 require('neutral equilibrium and energy gradient',c['fd_K_1e-06'].max()<1e-6 and c['fd_M_1e-06'].max()<1e-6 and c['linear_all_upper'].all() and min(c.linear_min_influence)>0)
 u=table('restlength_inverse')
 require('inverse recovery and failed prediction',u.cycle_error.max()<1e-6 and not read_json(RES/'restlength_score.json')['R5'])
 m=table('work_parity').query('n==4800')
 require('mass parity at 47 low-passive pairs',len(m)==47 and m.reference_kg.min()>9 and m.reference_kg.max()<174 and (m.first_kg<=m.reference_kg).all() and (m.reference_kg<=m.last_kg).all())
 require('outer bounds on both crossings',(m.first_lower_kg<m.first_kg).all() and (m.last_upper_kg>m.last_kg).all() and m.proof_at_lower_J.max()<0 and m.proof_at_upper_J.min()>0)
 require('narrow exception at the same number of kg',(m.thin_amount_min_J<0).sum()==1 and (m.spread>2).sum()==9 and not read_json(RES/'work_parity_score.json')['M3'])
 s=table('work_distribution')
 require('mass distribution matters',s.query("distribution=='thin' and n==4800").lower_bound_J.min()>172 and s.query("distribution=='scaled' and n==19200 and mandatory_share==.02").lower_bound_J.min()>4.7)
 a=table('work_parity_audit')
 require('virtual-power and ground-force audit',a.work_error_J.abs().max()<1.e-4 and a.virtual_power_error_W.max()<1.e-6 and a.fresh_shift_kg.abs().max()<.11 and a.corner_moment_error_Nm.max()<.001)
 k=read_json(RES/'movement_score.json')
 require('guarded separate menus',k['positive_in_paired']==k['admitted_common']==2348 and k['K1'] and k['K2'] and k['K3'] and not k['K4'])
 v=read_json(RES/'movement_choice_score.json')
 require('candidate rejection audit',v['any_geometric_admissions_after_screen']==0 and v['omitted_rechecked']==8130 and v['min_paired_J']>290)
 d=table('movement_choice').query("n==19200 and speed==2.3 and split=='ramp' and guard")
 require('finite-menu reversal retained',d.own_delta_J.min()<-450 and d.query('seed==0').own_delta_J.item()>1100)
 d=table('movement_margin').query("n==19200")
 require('pad-position perturbation',d.query('dx_mm==0').new_difference_J.item()<-450 and d.query('dx_mm==.1').new_difference_J.item()>910)
 d=table('field_displacements')
 require('nodal displacements and equilibrium',len(d)==154 and d.patch_error_m.max()<1.e-8 and d.force_residual_N.max()<1.e-4 and d.moment_residual_Nm.max()<1.e-4 and d.max_mm.max()<6.12)
 require('independent strain energy',table('field_energy').error_J.max()<1.e-6)
 require('biological holdouts',len(table('B1_individual'))==67 and read_json(RES/'holdout_score.json')['B3c_pass'] is None and not read_json(RES/'B4_score.json')['B4c']['pass_central'])
 require('design volume',read_json(RES/'global_design.json')['calls']==18874368 and len(table('sobol_all'))==896)
 if (RES/'hardware_error.csv').is_file():
  d=table('hardware_error')
  require('accelerated FP64',d[d.pair.str.startswith('cuda64')].max_abs_div_max_true.max()<1.e-11)
  require('accelerated FP32 sanity only',d[d.pair.str.startswith('cuda32')].max_abs_div_max_true.max()<1.e-5)
  t=read_json(RES/'hardware.json')
  require('SIMD and CUDA recorded',t['zmm_instructions_body']>0 and t['threads_seen_total']>1 and t['packed_vector_blocks']>0 and t['kernel']['double']['registers']>0)
 else:
  require('portable reference',read_json(OUT/'portable.json')['samples']==18874368)
 if '--tables-only' not in sys.argv:
  from pypdf import PdfReader
  for i in [*range(1,9),'S1','S2','S3','S4','S5','S6']:
   val=PdfReader(FIG/f'Figure{i}_2col.pdf')
   require('print plate '+str(i),len(val.pages)==1 and abs(float(val.pages[0].mediabox.width)*25.4/72-180)<.01 and len(val.pages[0].extract_text())>80)
  require('packaged experiment', (OUT/'lab/TITAN-Lite.html').stat().st_size>500000)
def compare_one(p,q,rel):
 info=dict(path=rel,values=0,ignored_timing_columns=[],byte_match=digest(p)==digest(q),max_abs=0.,max_scaled=0.,worst_index=None)
 def check(k,a,b):
  a=np.asarray(a);b=np.asarray(b)
  if a.shape!=b.shape:raise ValueError('Shape change '+rel+' '+k)
  info['values']+=a.size
  if a.dtype.kind in 'iuf' and b.dtype.kind in 'iuf':
   if not np.array_equal(np.isfinite(a),np.isfinite(b)):raise ValueError('NaN/inf change '+rel+' '+k)
   np.testing.assert_allclose(a,b,rtol=1.e-7,atol=1.e-8,equal_nan=True,err_msg=rel+' '+k)
   with np.errstate(invalid='ignore'):
    err=np.where(np.isfinite(a),np.abs(a.astype(float)-b.astype(float)),0.)
    relerr=np.where(np.isfinite(a),err/(1+np.abs(a)),0.)
   info['max_abs']=max(info['max_abs'],float(np.max(err,initial=0)))
   peak=float(np.max(relerr,initial=0))
   if peak>info['max_scaled']:info.update(max_scaled=peak,worst_index=k+' #'+str(np.argmax(relerr)))
  elif not np.array_equal(a,b):raise AssertionError('Non-numeric difference '+rel+' '+k)
 def js(k,a,b):
  if isinstance(a,dict):
   assert isinstance(b,dict) and set(a)==set(b),k
   for m in a:js(k+'/'+m,a[m],b[m])
  elif isinstance(a,list):
   assert isinstance(b,list) and len(a)==len(b),k
   for i,(x,y)in enumerate(zip(a,b)):js(k+'/'+str(i),x,y)
  else:check(k,a,b)
 if p.suffix=='.npz':
  with np.load(p,allow_pickle=False) as x,np.load(q,allow_pickle=False) as y:
   assert set(x.files)==set(y.files),rel
   for k in x.files:check(k,x[k],y[k])
 elif p.suffix=='.csv':
  x=pd.read_csv(p,low_memory=False);y=pd.read_csv(q,low_memory=False)
  assert x.shape==y.shape and list(x)==list(y),rel
  info['rows']=len(x);info['columns']=len(x.columns)
  for k in x:
   if k=='wall_s':
    info['ignored_timing_columns'].append(k)
   elif x[k].dtype.kind in 'OUS' or y[k].dtype.kind in 'OUS':
    check(k,x[k].fillna('<missing>').astype(str),y[k].fillna('<missing>').astype(str))
   else:check(k,x[k],y[k])
 elif p.suffix=='.json':js('',read_json(p),read_json(q))
 return info
def compare():
 records=[];omitted=[]
 for base in ('results','data/derived'):
  for p in sorted((ROOT/base).glob('*')):
   if p.suffix not in ['.csv','.npz','.json']:continue
   rel=p.relative_to(ROOT).as_posix();other=OUT/rel
   if p.name in {'hardware_benchmark.csv','hardware_error.csv','hardware.json','scan_speed.json'}:
    omitted.append(rel);continue
   if not other.is_file():raise FileNotFoundError(rel)
   records.append(compare_one(p,other,rel))
 info=dict(compared=len(records),values=sum(x['values']for x in records),byte_matches=sum(x['byte_match']for x in records),max_scaled=max(x['max_scaled']for x in records),by_extension={e:sum(x['path'].endswith(e)for x in records)for e in ['csv','npz','json']},rtol=1e-7,atol=1.e-8,excluded_device_diagnostics=omitted)
 print(info)
 return dict(**info,details=records)
def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled.')
 locks=check_locks()
 physics()
 print('PASS',len(checks),'acceptance groups.')
 if ROOT!=OUT:
  save_json(OUT/'comparison.json',{'locks':locks,'physics':checks,'replay':compare()})
 elif (ROOT/'CHECKSUMS.sha256').is_file():
  lines=(ROOT/'CHECKSUMS.sha256').read_text(encoding='utf8').splitlines()
  for line in lines:
   code,f=line.split('  ',1)
   assert digest(ROOT/f)==code,f
  print('PASS',len(lines),'manifest entries.')
if __name__=='__main__':main()
