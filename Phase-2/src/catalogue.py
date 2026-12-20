"""Tabulate public metadata seen on the search date. Cache access only by default.
Repeat queries may change over time. Do not treat discovery records as papers read.
"""
from collect import *
import pandas as pd
from urllib.parse import urlsplit,parse_qs
from collections import Counter
E=R/'evidence'
def doc(k):return json.loads((C/(k+'.json')).read_bytes())
def first(a):return (a or [''])[0]
def plain(x):return re.sub(r'\s+',' ',re.sub('<[^>]+>','',str(x or ''))).strip()
def put(x,n):
 df=pd.DataFrame(x);df.to_csv(E/(n+'.csv'),index=False,lineterminator='\n')
 return df
def meta():
 r=[json.loads(z) for z in LOG.read_text(encoding="utf8").splitlines()]
 src={a['key'].split('.')[0]:a for a in r}
 result=[];idx=[]
 def add(repo,k,rows,total=None):
  data=src[k]
  idx.append(dict(repository=repo,cache=k,total=total,returned=len(rows),request=data['requested_url'],post=json.dumps(data['payload'])if data.get('payload')else'',hash=data['sha256'],access_utc=data['utc']))
  for uid,kind,name,url,note in rows:
   result.append(dict(repository=repo,cache=k,uid=uid,type=kind,title=plain(name),url=url,detail=plain(note)[:170]))
 for k in ['datacite2','datacite_p2','datacite_p3']:
  z=doc(k);q=[]
  for i in z['data']:
   a=i['attributes'];q.append([a['doi'],a['types']['resourceTypeGeneral'],a['titles'][0]['title'],'https://doi.org/'+a['doi'],a.get('publisher')])
  add('DataCite',k,q,z['meta']['total'])
 for k in ['zenodo2']+['zen_page'+str(j)for j in range(2,6)]:
  z=doc(k)['hits']
  add('Zenodo',k,[[i['id'],i['metadata']['resource_type']['type'],i['metadata']['title'],'https://zenodo.org/records/'+str(i['id']),'; '.join([b['key']for b in i.get('files',[])])[:155]]for i in z['hits']],z['total'])
 f=doc('figshare');add('Figshare','figshare',[[r['id'],r['defined_type_name'],r['title'],r['url_public_html'],r.get('doi')]for r in f])
 f=doc('dryad')
 add('Dryad','dryad',[[i['identifier'],'dataset',i['title'],'https://doi.org/'+i['identifier'].replace('doi:',''),'Metadata search, file checked via Zenodo mirror']for i in f['_embedded']['stash:datasets']],f['total'])
 for k in ['gbif','gbif2','idgbif']:
  z=doc(k)
  add('GBIF',k,[[a['key'],a['basisOfRecord'],' '.join(str(a.get(b,''))for b in ['institutionCode','catalogNumber','scientificName']),'https://www.gbif.org/occurrence/'+str(a['key']),str(len(a.get('media',[])))+' media. '+str(a.get('preparations',''))+' '+str(a.get('occurrenceRemarks',''))[:70]]for a in z['results']],z['count'])
 for k in ['sketch','sketch24','sketch48','Kumonos']:
  x=doc(k);items=x.get('results',[x])
  add('Sketchfab JP' if k=='Kumonos'else'Sketchfab',k,[[a['uid'],'model',a['name'],'https://sketchfab.com/3d-models/'+str(a['uid']),'download flag '+str(a.get('isDownloadable'))+' / '+str(a.get('user',{}).get('displayName',''))] for a in items])
 for k in sorted(src):
  if not (k in ['morpho','morpho_obj','alt']or k.startswith(('ms_','download','field_'))):continue
  if not (C/(k+'.json')).exists():continue
  w=doc(k)['response'];q=[]
  for r in w.get('media',[]):
   i=first(r['id'])
   q.append([i,first(r['media_type']),first(r['title'])+' / '+first(r.get('physical_object_title'))+' / '+first(r.get('physical_object_taxonomy_name')),'https://www.morphosource.org/concern/media/'+i,first(r.get('visibility'))])
  for r in w.get('physical_objects',[]):
   i=first(r['id'])
   q.append([i,first(r.get('type')),first(r['title'])+' / '+first(r.get('taxonomy_name')),'https://www.morphosource.org/concern/biological_specimens/'+i,first(r.get('organization'))])
  add('MorphoSource objects'if 'physical_objects'in w else'MorphoSource media',k,q,w['pages']['total_count'])
 data=put(result,'catalogue_records')
 frame=put(idx,'catalogue_search')
 tab=data.groupby('repository').agg(records=('uid','size'),distinct=('uid','nunique')).reset_index()
 print(tab.to_string(index=False));put(tab,'catalogue_counts')
 mask=data.title.str.contains(r'vertebr|scan|NCSM|sacrum|neural spine|spinal|sacral|Bates|LIDAR|Acrocanthosaurus atokensis skeleton|acetabulum|pelvi|column|skeleton|SMU|FWMSH|YPM|OMNH',case=False)
 u=data[mask].drop_duplicates(['repository','uid'])
 put(u,'catalogue_triage')
 show=pd.read_csv(E/'literature_candidates.csv')
 title=show.title.fillna('')
 hits=show[title.str.contains(r'acrocanthosaur|neural spine|spinous process|interspinous|supraspinous|intervertebral joint|axial stiffness|epaxial|ossified tendon|vertebral adaptation|vertebral column of|sail.back|dorsal sail|sacral fusion|dinosaur.{0,30}fusion',case=False)]
 put(hits,'title_filter')
 print(len(hits),'priority title hits')
 return frame
def sources():
 selected=['naish10.pdf','naish07.pdf','ols91.pdf','r1828_3.jpg','r1828_4.jpg','r1828_gbif.json','ncGBIF.json','harris1998.pdf','harris2.pdf','dryad_zenodo.pdf','ark.xml','ark18.jpg','YPM.jpg','USNM.jpg','ucmp.html','m3.html','m3instructions.html','Kumonos.html','mol2.xml','mol15.pdf','m3_orig.pdf','m3site.html','moro132.pdf','m3_181.pdf','m3_705.html','m3_706.html','m3_1082.html','carnivore.txt','hypo.xml','hypo2.xml','petersac.json','peter.json','wy_uw.json','ms_ua_media6.json','ms_ncsmpad.json','ark.txt','catalog_fos.json']
 r=[json.loads(z)for z in LOG.read_text(encoding='utf8').splitlines()]
 put([dict(file=a['key'],url=a['requested_url'],date=a['utc'],sha256=a['sha256'],bytes=a['size'])for a in r if a['key']in selected and a.get('sha256')],'source_checks')
def repeat():
 d=pd.read_csv(E/'catalogue_search.csv')
 tasks=[[r.cache+'.json',r.request,{'post':json.loads(r.post)if isinstance(r.post,str)else None}]for r in d.itertuples()]
 batch(tasks)
if __name__=='__main__':
 if '--query'in sys.argv:repeat()
 else:meta();sources()

