"""Frozen checks, with no refitting. Directional tests have very small samples."""
from predict import *
from lxml import etree as etree
from pypdf import PdfReader
def verify_freeze():
 lock=ROOT/'history/freeze_v1/LOCK.json'
 assert digest(lock)=='27b08a6093a741950150b8d5d313348ee146b12c95e608f6fff09be2012cb24b'
 data=read_json(lock)
 for p,h in data['files'].items():
  assert digest(ROOT/p.replace('\\','/'))==h,p
 return data
def volume():
 book=pd.read_csv(ROOT/'history/freeze_v1/B1_volume_predictions.csv')
 obs=pd.concat([ext(k,'score')for k in SPLITS],ignore_index=True).set_index('Taxa')
 book['actual_m3']=[obs.loc[i.taxon,i.segment+'_SkinVol'] for i in book.itertuples()]
 book['used']=(book.cvh_m3>0)&(book.actual_m3>0)&np.isfinite(book.actual_m3)&np.isfinite(book.cvh_m3)
 book['signed_pct']=np.where(book.used,100*(book.pred_m3/book.actual_m3-1),np.nan)
 book['abs_pct']=book.signed_pct.abs()
 book['bare_abs_pct']=np.where(book.used,100*abs(book.cvh_m3/book.actual_m3-1),np.nan)
 csvout(book,RES/'B1_individual.csv')
 out=[]
 for label in ['pooled','avian','reptile_to_croc']:
  for seg,g in (book if label=='pooled'else book[book.transfer==label]).groupby('segment'):
   out.append(dict(group=label,segment=seg,N=g.used.sum(),excluded=(~g.used).sum(),median_APE=g.abs_pct.median(),median_PE=g.signed_pct.median(),max_APE=g.abs_pct.max(),bare_median_APE=g.bare_abs_pct.median()))
 table=pd.DataFrame(out)
 csvout(table,RES/'B1_summary.csv')
 a=table[table.group=='pooled'].set_index('segment').median_APE
 print(table.round(2).to_string(index=False))
 return {'B1a_torso_median_APE_pct':a.Torso,'B1a_pass':a.Torso<25,'B1b_neck_median_APE_pct':a.Neck,'B1b_pass':a.Torso<a.Neck}
def croc():
 # Page 14, Fig 6. Six series colours read from the vector legend, not inferred from outcomes.
 # In each panel the same transform applies to the two line slopes so scales cancel.
 p=PdfReader(str(RAW/'PMC4680616.1.pdf')).pages[13];ops=p.get_contents().operations
 ls=[];c=()
 for i,(v,k)in enumerate(ops):
  if k==b'SCN':c=tuple(round(float(a),4)for a in v)
  if k!=b'l'or len(v)!=2 or abs(v[1])<90 or abs(v[0])<5:continue
  tr,typ=ops[i-4];assert typ==b'cm' and list(tr[:4])==[1,0,0,1] and list(ops[i-3][0])==[0,0]
  x,y=map(float,tr[-2:]);dx,dy=map(float,v)
  treatment={(0.7608,0.6,0.4196):'osteoderms_removed',(0.1059,0.3725,0.4706):'epaxials_removed'}.get(c)
  if treatment is None:continue
  spec=1 if y>650 else 2;mode='dorsal'if x<211 else 'lateral' if x<332 else 'ventral'
  ls.append(dict(specimen=spec,mode=mode,treatment=treatment,op=i,x_pt=x,y_pt=y,dx_pt=dx,dy_pt=dy,abs_slope=abs(dy/dx)))
 df=pd.DataFrame(ls);assert len(df)==12
 csvout(df,RES/'B2_vector_lines.csv');rec=[]
 for (s,mode),g in df.groupby(['specimen','mode']):
  k=g.set_index('treatment')
  a=k.loc['epaxials_removed'];b=k.loc['osteoderms_removed']
  # Conservative visual endpoint perturbation, not biological confidence bounds.
  def bound(a,b,e):
   return 1-((abs(a.dy_pt)+e)/(a.dx_pt-e))/((abs(b.dy_pt)-e)/(b.dx_pt+e))
  rec.append(dict(specimen=s,direction=mode,decline=1-a.abs_slope/b.abs_slope,decline_lo=bound(a,b,.20),decline_hi=bound(a,b,-.20)))
 rc=pd.DataFrame(rec);csvout(rc,RES/'B2_declines.csv')
 avg=rc.groupby('direction').mean();print(rc.round(5).to_string(index=False))
 # Table 5 does not disaggregate both animals. Retain a parallel check, not in place of Figure 6.
 tb=etree.parse(str(RAW/'PMC4680616.1.xml')).xpath('//table-wrap[@id="RSOS150439TB5"]//tbody/tr')
 t=[[''.join(c.itertext())for c in row] for row in tb[-2:]]
 assert 'epaxial' in t[1][0]
 vent=avg.loc['ventral','decline'];dors=avg.loc['dorsal','decline']
 return dict(B2a_ventral_decline=vent,B2a_pass=vent>0,B2b_dorsal_decline=dors,B2b_pass=vent>dors,B2c_pass=.1<=vent<=.35,B2c_perturbation=avg.loc['ventral',['decline_lo','decline_hi']].tolist(),table5_check={n:1-float(t[1][j])/float(t[0][j])for n,j in [('dorsal',2),('lateral',4),('ventral',6)]})
def bates():
 f=etree.parse(str(RAW/'PMC2639725.1.xml'))
 def table(n):
  return [[''.join(c.itertext()).strip().replace('−','-')for c in row]for row in f.xpath('//table-wrap[@id="pone-0004532-t%03d"]//tbody/tr'%n)]
 t4=table(4);whole=next(r for r in t4 if r[0]=='Whole Body');hat=next(r for r in t4 if r[0]=='HAT')
 row=next(r for r in table(8)if 'Acrocanthosaurus' in r[0] and r[1]=='Best estimate')
 assert row[6]==whole[4] and row[3]==hat[4]
 m=float(whole[3]);x,z=map(float,row[7].split(','))
 assert whole[-1]=='-'
 hatmass=float(hat[3]);hatI=float(hat[5].split(',')[-1])
 answers=[]
 for r in pd.read_csv(ROOT/'history/freeze_v1/B3_published_challenge.csv').itertuples():
  # Exploratory substitute reports a different quantity, never used to pass B3c.
  ps,_=build('hump' if r.endpoint=='fat'else 'sail')
  Q=sum(p.Q for p in ps if p.group not in ['Thigh','Shank','MT','PD'])
  im=inert(Q)[1,1]
  answers.append(dict(endpoint=r.endpoint,bates_whole_kg=m,bates_whole_hip_x=x,bates_whole_hip_z=z,pred_kg=r.kg,pred_x=r.x,pred_z=r.z,relative_mass_error=r.kg/m-1,x_error_m=r.x-x,z_error_m=r.z-z,bates_hat_kg=hatmass,bates_hat_pitch=hatI,pred_hat_kg=Q[0,0],pred_hat_pitch=im,relative_hat_pitch_per_kg_error=(im/Q[0,0])/(hatI/hatmass)-1))
 csvout(pd.DataFrame(answers),RES/'B3_comparison.csv');print(answers)
 a=answers[0]
 return dict(B3a_pass=abs(a['relative_mass_error'])<=.20,B3a_mass_error=a['relative_mass_error'],B3b_pass=abs(a['x_error_m'])<=.20,B3b_AP_error=a['x_error_m'],B3c_pass=None,B3c_reason='Whole-body inertia absent in Table 4. Separate exploratory HAT comparison retained. Table 8 labels 14545, matching Table 4 absolute CoM and taxon (14345).')
def synthetic():
 df=pd.read_csv(ROOT/'history/freeze_v1/S1_inputs.csv')
 b=read_basis();a=df.axis_shift_m.to_numpy()[:,None];z=b['nodes'][:,2]+a
 dx=np.diff(b['nodes'][:,0]);t=df.fill.to_numpy()[:,None]
 def at(v):return df[v].to_numpy()[:,None]
 def eval_one(high):
  f=t if high else 0.
  r=at('fraction')*(b['h0']-a)+high*at('engage')*(b['h1']-b['h0'])
  cg=b['joints'][:,0];dz=np.diff(z+r,axis=1)
  d=b['dist'];m=(d[0,:,0,0]+high*d[1,:,0,0])*(1-f)+f*d[2,:,0,0]
  mx=(d[0,:,1,0]+high*d[1,:,1,0])*(1-f)+f*d[2,:,1,0]
  mext=(mx-m*cg)*(G+at('up_mps2'))+(b['skull'][2]-b['joints'][:,2]-a)*at('Fx_N')-(b['skull'][0]-cg)*at('Fz_N')
  tx=np.maximum(0,mext)/(.5*(r[:,:-1]+r[:,1:]))
  T=tx*np.sqrt(1+(dz/dx)**2)
  B=np.abs(np.diff(tx,axis=1))*r[:,1:-1]
  return T.max(1),B.max(1)
 T0,B0=eval_one(False);T1,B1=eval_one(True)
 df['T_ratio']=T1/T0;df['B_ratio']=B1/B0;df['lower_T']=T1<T0;df['higher_B']=B1>B0;df['joint']=df.lower_T&df.higher_B
 csvout(df,RES/'S1_outcomes.csv')
 summary=df.groupby(pd.cut(-df.Fz_N,[-1,2000,4000,6000]),observed=True).agg(n=('engage','size'),pT=('lower_T','mean'),pB=('higher_B','mean'),pJoint=('joint','mean')).reset_index()
 csvout(summary,RES/'S1_by_load.csv');print(summary.to_string(index=False))
 return dict(S1a= df.lower_T.mean(),S1a_pass=df.lower_T.mean()>.9,S1b=df.higher_B.mean(),S1b_pass=df.higher_B.mean()>.6,S1_joint=df.joint.mean())
def main():
 verify_freeze()
 outcomes={**volume(),**croc(),**bates(),**synthetic()}
 print(outcomes)
 save_json(RES/'holdout_score.json',outcomes)
if __name__=='__main__':main()