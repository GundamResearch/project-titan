"""Reproducible targeted search. Metadata, not a systematic review or absence proof."""
from fetch import raw,root,fetch_one
from urllib.parse import urlencode
import csv,re,json,time
qs=['Acrocanthosaurus','"neural spines" AND theropod AND (ligament OR epaxial OR biomechanics OR function)','"neural spines" AND dinosaur AND (support OR hump OR sail OR mechanics)','theropod AND neck AND (multibody OR dynamics OR moment arms)','crocodylian AND vertebral AND stiffness','"Acrocanthosaurus" AND (muscle OR ligament OR leverage OR neural OR hump OR spine)']
sdir=raw/'search';sdir.mkdir(exist_ok=True,parents=True)
def main():
 records=[];queries=[]
 for kind in ['epmc','openalex','crossref']:
  for i,q in enumerate(qs):
   nq=q.replace(' AND ',' ').replace(' OR ',' ').replace('(','').replace(')','').replace('"','')
   if kind=='epmc':u="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urlencode({'query':q+' AND FIRST_PDATE:[1900-01-01 TO 2026-12-18]','format':'json','pageSize':100})
   if kind=='openalex':u="https://api.openalex.org/works?"+urlencode({'search':q,'filter':'to_publication_date:2026-12-18','select':'doi,title,id,publication_year,type','per_page':100})
   if kind=='crossref':u="https://api.crossref.org/works?"+urlencode({'query.bibliographic':nq,'filter':'until-pub-date:2026-12-18','rows':60,'select':'DOI,title,issued,type'})
   name=f'search/{kind}_{i}.json'
   _,status=fetch_one((name,u));hits=-1;rows=[]
   if status:
    try:
     d=json.loads((raw/name).read_bytes())
     if kind=='epmc':
      hits=d['hitCount'];rows=[(v.get('doi',''),v.get('title',''),v.get('pubYear','')) for v in d['resultList']['result']]
     if kind=='openalex':
      hits=d['meta']['count'];rows=[((v['doi'] or '').replace('https://doi.org/',''),v['title'],v['publication_year'])for v in d['results']]
     if kind=='crossref':
      d=d['message'];hits=d['total-results'];rows=[(v.get('DOI',''),(v.get('title') or [''])[0],v['issued']['date-parts'][0][0])for v in d['items']]
    except Exception as e: print(repr(e))
   queries.append(dict(database=kind,query=q if kind!='crossref'else nq,url=u,hits=hits,kept_first=len(rows),sha256=(status or {}).get('sha256','')))
   for doi,title,yr in rows:
    if not title:continue
    records.append(dict(source=kind+str(i),doi=doi.lower().strip(),title=re.sub('<[^>]*>','',title).strip(),year=yr))
   time.sleep(.6)
 def write(n,rec):
  if not rec:return
  with open(root/'docs'/n,'w',encoding='utf-8-sig',newline='')as f:
   w=csv.DictWriter(f,fieldnames=list(rec[0]));w.writeheader();w.writerows(rec)
 write('search_queries.csv',queries)
 d={}
 for r in records:
  k=r['doi'] or re.sub('[^a-z]','',r['title'].lower())
  if k in d:d[k]['source']+=','+r['source']
  else:d[k]=r
 ls=list(d.values())
 for r in ls:
  r['title_filter']=int(bool(re.search('acrocantho|neural spine|allosauro|theropod|dinosaur|crocodyl|vertebral column|interspinous|epaxial',r['title'],re.I)))
 write('search_screen.csv',sorted(ls,key=lambda x:(x['title_filter'],str(x['year'])),reverse=True));print('Records',len(records),'Unique',len(ls),'Title filter',sum(r['title_filter']for r in ls))
if __name__=='__main__':main()