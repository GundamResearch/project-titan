"""Resolution audit with exact stance events. Preserve earlier 720,1440 and 2880 tests."""
from robust_work import *
def main():
 cases=list(product(['native','fixed','ballast','trunk','tail'],['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.],[2400,4800]))
 cases+=list(product(['native'],['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.],[9600]))
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  out=[r for rows in pool.map(evaluate,cases,chunksize=2)for r in rows]
 d=pd.DataFrame(out);csvout(d,RES/'work_resolved.csv')
 a=d.groupby(['match','split','n']).delta_total_J.agg(['count','min','median','max'])
 csvout(a.reset_index(),RES/'work_resolved_summary.csv')
 print(a.round(3))
 records=[]
 for f1,N,f2,M in [('work_robustness',1440,'work_resolved',2400),('work_robustness',2880,'work_resolved',9600),('work_resolved',2400,'work_resolved',4800),('work_resolved',4800,'work_resolved',9600)]:
  z=pd.read_csv(RES/(f1+'.csv')).query('n==@N').merge(pd.read_csv(RES/(f2+'.csv')).query('n==@M'),on=['match','pattern','amp','phase','split'])
  err=abs((z.delta_total_J_x-z.delta_total_J_y).dropna())
  records.append(dict(n_coarse=N,n_fine=M,paired=len(z),common=len(err),flips=sum(z.feasible_x!=z.feasible_y),max_delta_error_J=err.max(),median_delta_error_J=err.median()))
 csvout(pd.DataFrame(records),RES/'work_resolved_convergence.csv')
 print(pd.DataFrame(records).to_string(index=False))
 print('peak relative balance error',d[['low_balance_rel','high_balance_rel']].max().max())
 print('nearest feasible margins',d.query("split=='nearest' and feasible").groupby(['match','n'])[['low_margin_m','high_margin_m']].min())
if __name__=='__main__':main()