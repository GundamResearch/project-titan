"""Local discovery audit. Never classify a failed query as a negative result.
Requires the inspection cache. No account, message or automated publication.
"""
from catalogue import R,C,E,LOG,doc,put
import pandas as pd, json,re
from lxml import html
def main():
 r=[json.loads(z)for z in LOG.read_text(encoding='utf8').splitlines()]
 def body(p):
  t=html.fromstring(p.read_bytes())
  v=t.xpath('//*[@id="content"]|//main|//*[@id="main-content"]')
  return ' '.join((v[0]if v else t).text_content().split())
 fetch={row['key']:row['requested_url']for row in r}
 bad=[];other=[]
 names={'catalog_dv':'DataverseNL','catalog_de':'GRO Data','catalog_ca':'Borealis','catalog_hal':'HAL',
  'catalog_osf':'OSF nodes (title)','catalog_paleox':'OSF preprints (title)','catalog_fos':'Paleobiology Database',
  'catalog_harvard':'Harvard Dataverse','catalog_dvau':'ADA Dataverse','catalog_fr':'Recherche Data Gouv',
  'catalog_ch':'data.swiss','catalog_eu':'OpenAIRE','catalog_gov':'Data.gov'}
 for x in r:
  name=x['key'];k=name.split('.')[0]
  reason=x.get('issue')
  if name in ['nc_isotope.pdf','catalog_dvau.json']:reason='HTML instead of the requested file'
  if reason:bad.append(dict(name=name,http=x.get('status'),reason=reason,requested=x['requested_url'],access=x['utc']))
  if k not in names:continue
  count=None
  if not reason:
   a=doc(k)
   if k in ('catalog_dv','catalog_de','catalog_ca'):count=a['data']['total_count']
   if k=='catalog_hal':count=a['response']['numFound']
   if k in ('catalog_osf','catalog_paleox'):count=len(a['data'])
   if k=='catalog_fos':count=len(a['records'])
  other.append(dict(name=names[k],records=count,http=x.get('status'),issue=reason,url=x['requested_url'],utc=x['utc']))
 put(bad,'failed_routes');put(other,'other_catalogues')
 pb=doc('catalog_fos')['records']
 put([dict(occurrence=a['oid'],reference=a['rid'],formation=a.get('sfm'),name=a.get('tna'),identified=a.get('idn'),citation=re.sub('<.*?>','',a['ref']))for a in pb],'pbdb')
 print('PBDB',len(pb),len(set(a['rid']for a in pb)))
 obj=[];checks=[]
 for p in sorted(C.glob('uam*.html')):
  if re.match('^uam_[0-9]+$',p.stem):
   a=body(p)
   obj.append(dict(number=re.search('Identifier (\\S+)',a)[1],title=a.split(' Dublin Core')[0],body_part={
    70701:'track',70744:'carapace',70801:'possible rib',70802:'skull',70803:'skull',70806:'humerus',70807:'humerus',
    70812:'tooth',70813:'tooth',70814:'tooth',70815:'tooth',70819:'neural arch, crocodilian',70820:'turtle elements',70829:'turtle fragment'}[int(p.stem[-5:])],
    genus_mentioned=bool(re.search('Acrocantho',a,re.I)),url=fetch[p.name]))
  if p.stem.startswith(('uamlookup_','uamsearch_','uampad_')):
   m=re.search(r'Browse Items \((\d+) total\)',body(p))
   checks.append(dict(query=p.stem,total_on_page=int(m[1])if m else None,metric='advertised item count',url=fetch[p.name]))
  if p.stem.startswith('uamCAST_'):
   targets=[q for q in html.fromstring(p.read_bytes()).xpath('//img/@src')if '/objects/'in q]
   checks.append(dict(query=p.stem,total_on_page=len(targets),metric='object thumbnails in HTML',url=fetch[p.name]))
 put(obj,'UAM_identifiers');put(checks,'UAM_queries')
 catalog=pd.read_csv(E/'catalogue_records.csv')
 reg=r'Acrocanth|14345|74646|93B-9|2016-13-0?40(?!\d)|2016-0013-0040'
 ms=catalog[catalog.repository.str.contains('MorphoSource')]
 assert not ms[ms.cache=='ms_ncsmpad'].title.str.contains(r'14345|Acrocanth',case=False).any()
 print(ms[ms.cache.str.match(r'ms_ua_(media|physical-objects)7|ms_uam_[01]_')].groupby('repository').uid.agg(['size','nunique']))
 put(ms[ms.title.str.contains(reg,case=False)|ms.cache.str.contains(r'ms_ncsmpad|ms_true|ms_tall|ms_ua_media[0-6]$')],'MS_specificity')
 d=pd.read_csv(E/'literature_queries.csv')
 g=d.groupby(['database','id','query'],as_index=False).agg(available_first=('available','first'),available_last=('available','last'),pages=('page','size'),received=('received','sum'))
 g['delta']=g.received-g.available_first
 put(g,'literature_coverage');print('Difference from first totals',g.delta.to_list())
 print(len(r),'log records',len(bad),'issues',len(obj),'objects',len(checks),'queries')
if __name__=='__main__':main()
