"""Create a deterministic off-line review bundle. Keep the archive separate from the workspace."""
from pathlib import Path
import sys,zipfile,hashlib,os,argparse
R=Path(__file__).resolve().parents[1]
raw_inputs="""Theropods.zip BRV-100-1829-s006.xlsx BRV-100-1829-s004.xlsx BRV-100-1829-s002.docx
41467_2023_37317_MOESM4_ESM.zip PMC4680616.1.pdf PMC4680616.1.xml PMC2639725.1.xml
PMC3743800.1.pdf PMC3743800.1.xml""".split()
materials=[
'Reproduce.cmd','reproduce.py','requirements-core.txt','requirements-lock.txt','src/*.*','tests/*.*',
'data/fossil_measurements.csv','data/mount_landmarks.csv','data/derived/*.*','history/freeze_v*/**/*.*',
'history/[0-9][0-9]_*.md','results/*.*','lab/assets/*.*','lab/index.html','lab/TITAN-Lite.html',
'paper/References.json','paper/References.bib','paper/Manuscript.source.md','paper/Captions.source.md','paper/Manuscript.md','docs/*.csv','docs/*.md','docs/*.json',
'figures/*_2col.pdf','history/replay*.json','history/lab_*.json','history/acceptance*.json',
'data/raw/dryad_files.json','data/raw/figshare_datacite.json','docs/licenses/*.*',
'data/dictionary/*.*','history/postscript*.json','history/faces_resource_test.json','report/Hardware-and-Limits.md','history/paper_structure.json','history/supplement_structure.json','history/pilot*.json','history/*_reader.json','docs/ResearchBrief.md']
def add(z,key,b):
 f=zipfile.ZipInfo('TITAN/'+key,(2026,12,18,0,0,0))
 f.compress_type=zipfile.ZIP_DEFLATED
 f.external_attr=0o100644<<16
 z.writestr(f,b,compresslevel=6)
def package(test=False):
 p=R/('work/tmp/pilot_bundle.zip' if test else 'submission/SupplementaryMaterial2.zip')
 paths={q.relative_to(R).as_posix():q for pattern in materials for q in R.glob(pattern) if q.is_file() and '__pycache__' not in q.parts and q.name not in ('lab_design.md','ModelReadme.md')}
 for name in raw_inputs:paths['data/raw/'+name]=R/'data/raw'/name
 if not test:
  paths['README.md']=R/'docs/ReviewerGuide.md'
  for name in ['docs/Attribution.md','docs/MethodsIndex.md','data/dictionary/fields.csv','data/dictionary/tables.csv']:
   assert name in paths,name
 checks=[]
 with zipfile.ZipFile(p.with_suffix('.part'),'w')as z:
  for name,q in sorted(paths.items()):
   b=q.read_bytes()
   add(z,name,b)
   checks.append(hashlib.sha256(b).hexdigest()+'  '+name+'\n')
  add(z,'CHECKSUMS.sha256',''.join(checks).encode())
 with zipfile.ZipFile(p.with_suffix('.part')) as z:
  assert z.testzip() is None
  print(len(z.namelist()),'entries. Files checked by CRC and SHA-256',flush=True)
  for line in checks:
   code,name=line.strip().split('  ',1)
   assert hashlib.sha256(z.read('TITAN/'+name)).hexdigest()==code
 p.with_suffix('.part').replace(p)
 print(p,p.stat().st_size)
 return p
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--pilot',action='store_true')
 package(ap.parse_args().pilot)