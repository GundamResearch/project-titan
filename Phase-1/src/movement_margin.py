"""Post hoc sensitivity to a near-threshold admission in the gradual transfer menu.
Vary fore-aft pad placement for only the previously selected movement, in both
bodies. Compare the original optima and the same menu with one extra proposal.
"""
from movement_search import *
def main():
 check()
 d=pd.read_csv(RES/'movement_choice.csv')
 m=d.query("n==19200 and speed==2.30 and seed==19381417 and guard and split=='ramp'").iloc[0]
 assert int(m.own_high_sample)==1580
 c=next(x for x in library(19381417)if x['speed']==2.3 and x['sample']==1580)
 dis=[-.10,-.05,-.02,0.,.01,.02,.025,.028,.029,.03,.04,.05,.10]
 cases=[(c|dict(pad_x=c['pad_x']+x*.001),t,'ramp')for t in [4800,9600,19200] for x in dis]
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  data=list(pool.map(worker,cases))
 q=pd.DataFrame(data)
 q['dx_mm']=dis*3
 q['best_low_J']=np.minimum(m.own_low_J,q.low_total_J.where(q.low_admit,np.inf))
 q['best_high_J']=np.minimum(m.own_high_J,q.high_total_J.where(q.high_admit,np.inf))
 q['new_difference_J']=q.best_high_J-q.best_low_J
 csvout(q,RES/'movement_margin.csv')
 print(q[q.n==19200][['dx_mm','low_margin_m','low_admit','low_total_J','high_total_J','new_difference_J']].round(8).to_string(index=False))
if __name__=='__main__':main()