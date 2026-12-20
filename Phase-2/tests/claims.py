"""Find rows by unambiguous keys. Audit the main signs, units, identities and solver checks.
Can be run against the released directory or one fresh replay.
"""
from pathlib import Path
import json,sys,numpy as np,pandas as pd
from functools import lru_cache
R=Path(__file__).resolve().parents[1]
O=Path(sys.argv[1])if len(sys.argv)>1 else R/'results'
@lru_cache(None)
def get(k):return pd.read_csv(O/(k+'.csv'))
def obj(k):return json.loads((O/(k+'.json')).read_bytes())
def one(k,q):
 t=get(k).query(q)
 assert len(t)==1,(k,q,len(t))
 return t.iloc[0]
def near(x,y,tol=2.e-6):np.testing.assert_allclose(x,y,rtol=tol,atol=2.e-11)
def checks():
 a=obj('A_score');assert a['A1_pass']and not a['A2_pass']
 near(a['A1_error_fraction'],abs((160/173)/(92/88)-1))
 f=obj('CT_primary')
 assert f['B1'] and f['B2'] and f['n_spines']==9 and f['n_planes']==75
 near(f['ellipse_over_I']/f['rect_over_I'],3*np.pi/16)
 assert obj('CT_label')['values']['0']==154140672
 m=obj('M3_result')
 assert m['eligible_spines']==26 and m['specimens']==5 and m['E1']and m['E2']and m['E3']
 assert len(get('M3_cross'))==182
 e=obj('E4_result')
 assert not e['E4']and e['n_half']==10
 near(e['paired'],.71593485)
 g=obj('G_result')
 assert g['G1']and g['n_attenuated']==26 and g['max_direct_rel']<2.e-6
 assert obj('C_score')['C1']and obj('C_score')['C2']
 u=one('terminal',"level==1 and kind=='local' and pair=='open'")
 near([u.gain,u.imposed,u.peak_ratio],[.81485601,1.10943884,3.23973522])
 near(u.c_short/u.c_high,u.gain)
 y=obj('F_score')
 assert y['F1'] and y['F2'] and y['F3']
 near([y['fused'],y['unfused'],y['max_gain_change']],[196859.3985,197590.615,.00677820794])
 for key,val in [('lower',233216.96198),('upper',184626.54756),('bridge',196859.3985)]:
  q=one('one_port_bounds',"bound=='"+key+"'")
  assert q.nroot==1
  near(q['first'],val);near(q.a_s/q.a_h,u.gain)
  k=q['first'];near(q.a_s-q.c_s*k/(k+q.d_s),q.a_h-q.c_h*k/(k+q.d_h))
 assert len(get('dual_check'))==240 and get('dual_check').relative_error.max()<1.e-10
 sh=one('sharing_threshold',"where=='interior' and kd>1.e15")
 near(sh.threshold,.924807,tol=1.e-5)
 near(get('tilt').set_index('id').loc[[0,22,36,30],'locked'],[1.495143,.834225,1.010610,.842315])
 a=one('H_summary',"direction=='ventral' and variant=='primary'")
 assert (a.n,a.nmatched,a.nabove)==(3,3,3)
 near([a.paired_ratio,a.eta_median],[1.86872082,.255885287])
 assert one('H_summary',"direction=='ventral' and variant=='omit4'").n==2
 k=obj('K_score');assert k['K']and k['max_volume_delta']<1.e-8
 near(k['fixed'],[.615975891,.162084404])
 v=get('K_Q2_ratio').query("vertical==1 and level==2 and band=='middle'").sort_values('side')
 near(v.fixed_fraction,[.628053135,.135418961]);near(v.volume_m3_fraction,[1.,1.])
 near(v.floating_fraction,[.998074785,.998333253])
 r=get('K_transmission').query("solver=='Q2' and level==2 and band=='middle' and condition=='fixed' and E_factor==1").sort_values('side')
 near(r.max_abs_delta,[.00214571874,.0239660498])
 m=obj('M_score')
 assert not m['M_table_all']and not m['M_by_lines_all']and not m['any_sensitivity_2x']
 assert m['fit_line_max_relative']<.0003
 a=get('M_decision').sort_values('specimen')
 near(a['fit'],[.082658016,.040819846])
 assert a.n.sum()==12 and a.factor_min.min()>15 and a.factor_max.max()<51
 a=get('N_load')
 near(a.equal,a.native*(a.mass_native_kg/a.mass_low_kg)**2)
 assert a.alpha_common.min()>0.
 o=obj('O_score')
 assert o['O1_ventral']and o['O1_outboard']and o['O2']and o['n_decreases']==o['n_increases_absolute']==12
 for b in ['O_whole','O_whole_fine','O_whole_shift','P_whole','P_whole_shift']:
  a=get(b)
  near(a.paired,a.both/a.diag);near(a['both'],a.diag+2*a.cross)
  assert min(a.relative_both)>=.999999 and min(a.relative_diag)>=.999999 and max(a.relres)<2.e-7
  assert max(a.reciprocity)<1.e-6 and max(a.equilibrium)<2.e-6 and max(a.moment_error)<2.e-6
 for b in ['P_score','P_score_shift']:
  a=one(b,'n==76');assert (a.P1_count,a.P2_count,a.sites)==(4,11,12)
 assert one('P_by_element','n==76 and not criterion').stem=='MS_V6-7_caudal'
 q=obj('Q_audit')
 assert max(v['tangent_check']for v in q.values())<1.e-6
 p=one('R_bands',"frame==0 and bound=='bridge' and kd==0")
 near([p.low,p.high,p.g1],[.14913,1.47739,1.46839],tol=4.e-5)
 assert p.nroots==2 and p.g0<1<p.g1 and p.g150<1
 near(one('R_cuts',"frame==0 and bound=='lower'").first_full,283926.51)
 assert get('R_audit').n.sum()==2440 and max(get('R_audit').maxerr)<1.e-8
 s=get('sweep_counts').sum()
 assert s.n==1048576 and s.mass_flips==72629 and s.fused_flips==9 and s.over_005==0
 assert len(get('flips'))==9 and get('flips').cross.all()
 assert get('dense_check').max_scaled.max()<1e-7
 r=one('S_breaks',"frame==0 and base==0 and scale==.02 and entry_load==0 and mode=='-' and stop>1.e12")
 near(r.first_deg,.06316876356)
 assert len(get('S_contact'))==7560 and get('S_contact').max_rel_error.max()<1.e-10
 a=get('T_hulls').query("variant=='reference' and bar==85 and threshold==240 and pitch==.5").set_index('kind')
 near(a.loc[['four','six','outer_four'],'vol_ml'],[288.692,210.64475,384.75825])
 t=get('T_views').query("withheld and view in ['A','B','D','E']").pivot(index='view',columns='kind',values='iou')
 assert (t.six<t.four).all()
 near(t[['four','six']].mean(),[.847554622,.826674203])
 u=get('U_inverse').query("case=='native' and scale==1")
 assert not u.query('lam==0').I_eff.any()
 near(u.query("lam==1 and closing=='dorsal'").sort_values('panel').share,[.35109,.34831],tol=2.e-5)
 assert u.pixel_native.min()>.26 and u.pixel_native.max()<.32
 assert len(get('U_contact'))==5184 and get('U_contact').error.max()<1.e-9
 assert get('U_check').filter(like="err_").max().max()<1.e-6
 v=obj('V_score')
 assert not v['V1']and v['V2']and v['V3']and v['all_variants']==dict(V1=0,V2=7,V3=7)
 near([v['reduction'],v['rel_abs'],v['rel_iso'],v['rho']],[.06957489,1.03832638,2.77272405,.99759539])
 assert not get('V_voxel').different_cells.any()
 p=get('V_increment')
 near(p.leak,p.imbalance+p.rest)
 assert p.n_interval.max()<=1
 s=one('W_summary',"frame==0 and height=='high' and pattern=='common' and test=='both'")
 assert (s.n,s.n2,s.higher)==(336,242,1)
 w=get('W_cases');near(w.leak,w.imbalance+w.rest)
 assert one('W_summary',"frame==22 and height=='high' and pattern=='common' and test=='both'").n2==156
 g=get('X_grid')
 assert len(g)==7 and g.has_faces.all()and not g.overlap_cells.any()
 assert min(g.min_retained)>.98 and max(abs(g.all_volume-1.))<.002
 assert max(g.graph_error.dropna())<1.e-7 and g.iloc[-1].faces13==67
 x=get('X_fe')
 assert x.relres.max()<2.e-7 and x.null_error.max()<1.e-10
 near(x.unopposed_force,1.)
 y=obj('Y_score')
 assert y['Y1']and y['Y2']and y['free_gap_total']==600 and y['free_gap_activated']==0
 assert y['max_direct']<1.e-8 and y['max_body']<1.e-7
 u=one('Y_boundary',"frame==0 and level==1 and not body and K>1.e12 and contact=='fraction50'")
 near([u.maximal,u.gap_mm,u.cross],[1.222474,.275609,795410.6],tol=5.e-6)
 assert get('Y_check').n.sum()==2880 and get('Y_check').max_error_N.max()<1.e-8
 z=obj('Z_score');assert not z['Z1'] and z['Z2']and z['heights']==312 and z['strict']==181
 h=obj('Z_correction')
 assert not h['Z1'] and (h['apparent_zero'],h['resolved_zero'],h['silhouettes_overlap'])==(11,0,9)
 near([h['minimum_3D'],h['corrected_median'],h['corrected_Q12']],[1.04810562,.6,2.4])
 v=get('Z_oblique_effect');assert v.B1.all()and v.B2.all()and v.n_planes.tolist()==[75,74,72,68,66]
 z=get('Z_minimum')
 near(z.clear_mm,z.inward_check)
 near(z.query('threshold==700 and adjacency==26').clear_mm,[1.04810562,1.13277],tol=1.e-5)
 from extended import check
 check(O.parent/'extension')
 from passive_checks import check as more
 more(O.parent)
 from continuous_claims import check as continuous
 continuous(O.parent)
 from probe_claims import check as optical
 optical(O.parent)
 from views_claims import check as paired_geometry
 paired_geometry(O.parent)
 from pathway_claims import check as loads
 loads(O.parent)
 from junction_claims import check as mobile
 mobile(O.parent)
 print('PASS  |  numerical claims and controls from A through Z, all four projected frames and 1,048,576 primary draws')
if __name__=='__main__':checks()
