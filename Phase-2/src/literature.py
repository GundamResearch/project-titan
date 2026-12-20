"""Focused candidate search. Results are discovery records, not included observations."""
from collect import *
from urllib.parse import urlencode,quote
terms=[
'Acrocanthosaurus',
'"Acrocanthosaurus" AND ("neural spines" OR interspinous OR epaxial OR supraspinous OR vertebrae)',
'"Acrocanthosaurus" AND (biomechanics OR musculoskeletal OR ligaments OR model OR force)',
'("neural spines" OR "spinous processes") AND ("load sharing" OR "load-sharing" OR "load distribution" OR "interspinous force")',
'("neural spines" OR "spinous processes") AND (dinosaur OR archosaur OR theropod) AND (fusion OR sacrum OR coossification)',
'("neural spines" OR "ossified tendons") AND (biomechanics OR finite OR stiffness OR leverage) AND (theropod OR dinosaurs)',
'("interspinous ligament" OR "supraspinous ligament") AND (theropod OR dinosaur OR crocodilian OR ostrich OR archosaur)',
'"Acrocanthosaurus" AND (vertebra OR sacral OR sacrum OR spines OR CT OR scan)',
'("spinous process" OR "neural spine") AND "boundary conditions" AND "interspinous" AND "finite element"']
def query(i,base,t):
 if base=='oa':
  args={'search':t,'filter':'to_publication_date:2026-12-18','per_page':100,'select':'doi,id,title,publication_year,type'}
  url='https://api.openalex.org/works?'
 else:
  args={'query':t+' AND FIRST_PDATE:[1800-01-01 TO 2026-12-18]','format':'json','pageSize':200}
  url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'
 for page in range(1,21):
  if base=='oa':args['page']=page
  key=f'ref_{i}_{base}_{page}.json'
  b=get(key,url+urlencode(args),timeout=35)
  if not b:return
  x=json.loads(b)
  if base=='oa':
   count=x['meta']['count']
   if page*100>=count :return
  else:
   if 'nextCursorMark'not in x or page*200>=x['hitCount'] or page==2:return
   args['cursorMark']=x['nextCursorMark']
  time.sleep(1.1)
def gather():
 for i,t in enumerate(terms):
  with ThreadPoolExecutor(2)as ex:
   list(ex.map(lambda b:query(i,b,t),['oa','epmc']))
  time.sleep(.7)
def parse():
 unique={};summary=[]
 for f in sorted(C.glob('ref_*_*.json'),key=lambda z:(z.stem.split('_')[:3],int(z.stem.split('_')[-1]))):
  _,i,base,p=f.stem.split('_')
  q=json.loads(f.read_bytes())
  if base=='oa':rows=q['results'];count=q['meta']['count']
  else:rows=q['resultList']['result'];count=q['hitCount']
  summary.append([i,terms[int(i)],base,p,count,len(rows),sha(f.read_bytes())])
  for r in rows:
   doi=(r.get('doi')or '').replace('https://doi.org/','').lower()
   title=re.sub(r'\s+',' ',re.sub('<[^>]+>','',r.get('title')or '')).strip()
   if not title:continue
   key=doi or re.sub(r'\W','',title.lower())[:110]
   year=r.get('publication_year')or r.get('pubYear')
   typ=r.get('type',r.get('pubType',''))
   if key not in unique:unique[key]=[set(),year,doi,typ,title]
   unique[key][0].add(i+base)
 with (R/'evidence/literature_queries.csv').open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f);w.writerow(['id','query','database','page','available','received','sha256']);w.writerows(summary)
 with (R/'evidence/literature_candidates.csv').open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f);w.writerow(['searches','year','doi','type','title'])
  for idx,*row in unique.values():w.writerow([','.join(sorted(idx)),*row])
 print('responses, hits screened for metadata, identifiers:',len(summary),sum(r[-2]for r in summary),len(unique))
if __name__=='__main__':
 if '--fetch'in sys.argv:gather()
 parse()
