"""Trace rounded headline numbers to uniquely selected published result records."""
from pathlib import Path
import csv,sys
R=Path(__file__).resolve().parents[1]
claims=[]
def trace(name,source,filters,field,reference,unit,divisor=1):
    source='results/'+source+'.csv'
    with (R/source).open(encoding='utf-8-sig',newline='') as f:
        rows=[(i,row)for i,row in enumerate(csv.DictReader(f),1)if all(row[k]==str(v)for k,v in filters.items())]
    assert len(rows)==1,(name,len(rows))
    i,row=rows[0]
    v=float(row[field])/divisor
    decimals=len(reference.partition('.')[2])
    assert f'{v:.{decimals}f}'==reference,(name,v,reference)
    claims.append([name,source,i,' & '.join(f'{k}={v}'for k,v in filters.items()),field,row[field],divisor,reference,unit])
for profile,force,moment in [('short','205.6','2.55'),('muscle','100.0','5.07')]:
    kw=dict(load='stand',profile=profile,cells=96)
    trace('Standing peak force / '+profile,'active_equilibrium',kw,'peak_kN',force,'kN')
    trace('Standing peak interior moment / '+profile,'active_equilibrium',kw,'interior_moment_Nm',moment,'kN m',1000)
for mode,ref in [(1,'3.740'),(13,'0.322')]:
    trace('Regular prescribed mode '+str(mode),'modal_network',dict(region='trunk',model='prism',topology='shared',equal_volume=False,mode=mode),'gain',ref,'ratio')
for mode,ref in [(1,'1.232'),(9,'0.255')]:
    trace('Projected prescribed mode '+str(mode),'outline_patterns',dict(case='outline',level=0,strips=1,crossed=False,rule='area',valid=True,pattern=mode),'gain',ref,'ratio')
trace('Common gravity direction / open end','controlled',dict(case='outline',k_Nm_rad=0,load='gravity'),'force_gain','0.815','ratio')
trace('Common gravity direction / hypothetical extension','bridge',dict(shift_m=0,rule='area',k_Nm_rad=0,condition='extended',sacral_multiplier=1,rigid=False,load='gravity'),'force_gain','1.098','ratio')
for match,field,ref in [('native','count','47'),('native','min','0.861'),('native','median','1.319'),('native','max','1.624'),('fixed','median','-1.782'),('trunk','median','-1.358'),('ballast','median','0.027'),('tail','count','0')]:
    count=field=='count'
    trace('Matched work / '+match+' / '+field,'work_resolved_summary',dict(match=match,split='nearest',n=4800),field,ref,'records' if count else 'kJ per stride',1 if count else 1000)
p=R/'docs/HeadlineValues.csv'
header=['quantity','input','record_number_starting_at_1_after_header','selection','column','raw_value','divide_by','rounded_value','unit']
if '--write' in sys.argv:
    with p.open('w',encoding='utf8',newline='')as f:csv.writer(f,lineterminator='\n').writerows([header,*claims])
with p.open('r',encoding='utf8',newline='') as f:
    assert list(csv.reader(f))==[header,*[list(map(str,row)) for row in claims]]
print('PASS',len(claims),'unique headline values and explicit selectors')
