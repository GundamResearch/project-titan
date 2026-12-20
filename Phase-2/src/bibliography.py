"""Offline references compiled from source publications and DOI metadata."""
from pathlib import Path
import re,json,os,sys
from collections import OrderedDict
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT
HIST=OUT/'history'
db=json.loads((ROOT/'data/references.json').read_bytes())
def save_json(p,data):p.write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding='utf8')
def reference(k):return db[k]
def scientific(title):
 return re.sub(r'\b(Acrocanthosaurus(?: atokensis)?|Poposaurus gracilis|Concavenator corcovatus|Crocodylus niloticus)\b',r'*\1*',title)
def paper_order(r):
 names=r['authors'];return (names[0][0],len(names)if len(names)<3 else 3,names[1][0]if len(names)==2 else '',r['date'],r['title'])
def refs(keys):return sorted([db[k]for k in sorted(set(keys))],key=paper_order)
def formatted(v):
 base='**'+v['author'].rstrip('.')+'.** '+v['date']+'. '+scientific(v['title'])+'. '
 if v['key']=='Shapley':
  return base+'Pp. 307–318 *in* H. W. Kuhn and A. W. Tucker, eds. *Contributions to the Theory of Games*, Vol. II. Princeton University Press, Princeton, NJ. '+v['url']
 if v['key']=='Missell':return base+v['journal']+'. '+v['url']
 base+='*'+v['journal']+'*'
 if v['volume']:base+=' **'+v['volume']+'**:'+v['pages']
 return base+'. '+v['url']
def render_cites(text):
 def sub(m):
  k=m.group(2);t=reference(k)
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
  tp=v['kind']
  au=' and '.join(f+', '+g for f,g in v['authors'])
  if v['key']=='Stovall':au='Stovall, J. Willis and Langston, Jr., Wann'
  fields=OrderedDict(author=au,title='{'+v['title']+'}',year=v['year'],journal=v['journal']if tp=='article'else'',publisher=v['journal']if tp=='misc'else'',
   volume=v['volume'],pages=v['pages'].replace('–','--'),doi=v['doi'],url=v['url'])
  if tp=='incollection':fields.update(booktitle=v['journal'],publisher='Princeton University Press',editor='Kuhn, H. W. and Tucker, A. W.')
  if tp=='mastersthesis':fields['school']='North Carolina State University'
  bib.append('@'+tp+'{'+v['key']+',\n'+',\n'.join('  '+k+' = {'+q.replace('&','\\&')+'}'for k,q in fields.items()if q)+'\n}')
 (dest/'References.bib').write_text('\n\n'.join(bib)+'\n',encoding='utf8')

