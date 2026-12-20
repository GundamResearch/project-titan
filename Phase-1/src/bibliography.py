"""Local Crossref/DataCite records with checked print years and pages.
Build the actual subset cited by the paper. Preserve source sentence spelling.
"""
from catalogue import *
import re,html,unicodedata
from functools import lru_cache
from collections import OrderedDict
SUFFIX={'OrganA':'b','OrganB':'a'}
ARTICLE={'Snively':'11A','Stovall':'696–728','Currie':'207–246'}
JOURNALS={'Currie':'Geodiversitas','Snively':'Palaeontologia Electronica','Stovall':'The American Midland Naturalist'}
def normalize(x):
 return ' '.join(html.unescape(re.sub('</?i>',' ',str(x))).replace('‐','-').split())
def initials(g):
 if g=='R. McN.':return g
 return ' '.join('-'.join(i[:1]+'.'for i in h.split('-')if i) for h in re.findall(r"[A-Za-zÀ-ÿ]+(?:-[A-Za-zÀ-ÿ]+)*",g))
def surname(k,f):
 return {'ALEXANDER':'Alexander'}.get(f,normalize(f))
def scientific(s):
 return re.sub(r'\b(Acrocanthosaurus(?: atokensis)?|Allosaurus|Crocodylus niloticus|Rhea americana|Tyrannosaurus(?: rex)?|Alligator mississippiensis|Deinocheirus mirificus|Ctenosauriscus)\b',r'*\1*',s)
def authorlist(k,names):
 out=[]
 for i,(f,g)in enumerate(names):
  x=f+', '+initials(g) if i==0 else initials(g)+' '+f
  if k=='Stovall' and i==1:x+=', Jr.'
  out.append(x)
 if not out:return ''
 if len(out)==1:return out[0]
 return ', '.join(out[:-1])+', and '+out[-1]
@lru_cache(None)
def reference(k):
 if k in ('BatesGait08','BatesGait09'):return read_json(ROOT/'docs/prior_meetings.json')[k]
 f=RAW/target(k)
 if not f.is_file():
  # The review archive keeps only checked citation metadata and does not redistribute abstracts.
  data=read_json(ROOT/'paper/References.json')
  return next(r for r in data if r['key']==k)
 m=read_json(f);doi=(DOIS|DATACITE)[k]
 if k in DOIS:
  r=m['message'];assert r['DOI'].lower()==doi.lower()
  title=normalize(r['title'][0]).rstrip('.')
  journal=JOURNALS.get(k,normalize(r['container-title'][0])).replace('PLoS ONE','PLOS ONE')
  year=str(r.get('published-print',r['published'])['date-parts'][0][0])
  names=[(surname(k,i['family']),i['given'])for i in r.get('author',[])]
  vol=r.get('volume','');pp=ARTICLE.get(k,r.get('page',r.get('article-number',''))).replace('-','–')
 else:
  r=m['data']['attributes'];assert r['doi'].lower()==doi.lower()
  names=[(i['familyName'],i['givenName'])for i in r['creators']]
  year=str(r['publicationYear'])
  title=normalize(r['titles'][0]['title']).rstrip('.')
  journal=JOURNALS.get(k,r['publisher']);vol='22'if k=='Currie'else'';pp=ARTICLE.get(k,'')
 if k=='Figshare':title+=' (version 2) [data set]'
 if k=='Dryad':title+=' [data set]'
 # Retain printed spellings of binomials and the official package name.
 title=title.replace('neck of Rhea americana and','neck of Rhea americana and')
 date=year+SUFFIX.get(k,'')
 namestr=authorlist(k,names)
 sig=names[0][0] if names else '“Correction”'
 if len(names)>2:sig+=' et al.'
 if len(names)==2:sig+=' and '+names[1][0]
 if k=='Stovall':sig='Stovall and Langston'
 return dict(key=k,author=namestr,authors=names,date=date,year=year,cite=sig+' '+date,sig=sig,title=title,journal=journal,
   volume=vol,pages=pp,doi=doi,url='https://doi.org/'+doi,metadata=str(f.relative_to(ROOT)).replace('\\','/'))
def paper_order(r):
 ns=r['authors']
 return ((ns[0][0] if ns else 'Correction').lower().replace("'",''),min(len(ns),3),ns[1][0]if len(ns)==2 else '',r['date'],r['title'])
def refs(allkeys):
 return sorted([reference(k)for k in sorted(set(allkeys))],key=paper_order)
def formatted(v):
 base=('**'+v['author'].rstrip('.')+'.** 'if v['author']else '')+v['date']+'. '+scientific(v['title'])+'. *'+v['journal']+'*'
 if not v['author']:base=scientific(v['title'])+'. '+v['date']+'. *'+v['journal']+'*'
 if v['volume']:base+=' **'+v['volume']+'**:'+v['pages']
 return base+'. '+v['url']
def render_cites(text):
 def sub(m):
  k=m.group(2)
  t=reference(k)
  return {'@':t['cite'],'!':t['sig']+' ('+t['date']+')','~':t['date']}[m.group(1)]
 return re.sub(r'([@!~])\{([A-Za-z0-9]+)\}',sub,text)
def cited(text):
 return re.findall(r'[@!~]\{([A-Za-z0-9]+)\}',text)
def save_refs(keys):
 dest=OUT/'paper';dest.mkdir(exist_ok=True)
 z=refs(keys)
 save_json(dest/'References.json',z)
 bib=[]
 for v in z:
  tp='article'if v['volume']else 'misc'
  au=' and '.join(f+', '+g for f,g in v['authors'])
  if v['key']=='Stovall':au='Stovall, J. Willis and Langston, Jr., Wann'
  fields=OrderedDict(author=au,title='{'+v['title']+'}',year=v['year'],journal=v['journal']if tp=='article'else'',publisher=v['journal']if tp=='misc'else'',
   volume=v['volume'],pages=v['pages'].replace('–','--'),doi=v['doi'],url=v['url'])
  bib.append('@'+tp+'{'+v['key']+',\n'+',\n'.join('  '+k+' = {'+q.replace('&','\\&')+'}'for k,q in fields.items()if q)+'\n}')
 (dest/'References.bib').write_text('\n\n'.join(bib)+'\n',encoding='utf8')
if __name__=='__main__':
 for r in refs(list(DOIS)+list(DATACITE)):print(r['key'],r['cite'],r['volume'],r['pages'])
