"""Write local integrity manifests and a portable model archive in the model library."""
from pathlib import Path
import csv,json,os,shutil,hashlib,zipfile,sys
from paths import ROOT,OUT,RES
R=ROOT
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def manifest(base,models=False):
 check=base/'CHECKSUMS.sha256'; files=[]
 for group in sorted(base.iterdir()):
  if group.name in ['CHECKSUMS.sha256','work','__pycache__','.git']or group.is_symlink() or (models and group.suffix in ['.zip','.part']):continue
  listing=sorted(group.rglob('*')) if group.is_dir() else [group]
  for f in listing:
   if not f.is_file()or f.suffix.lower()in ('.blend1','.part','.pyc','.tmp')or f.name.startswith(('~$','.~')) or '__pycache__' in f.parts:continue
   files.append(f)
 checks=[(sha(p),p.relative_to(base).as_posix())for p in files]
 check.write_bytes(''.join(k+'  '+v+'\n'for k,v in checks).encode())
 print(base,len(checks),'files',sum(f.stat().st_size for f in files)//2**20,'MiB',flush=True)
 return [*checks,(sha(check),check.name)]
def library():
 M=Path(os.environ['TITAN_3D'])
 assert (M/'Source/Restoration.npz').is_file() and len(list((M/'Exports').glob('*.glb')))==8
 for nm in 'blend_titan.py check_titan.py roundtrip.py film_shots.py model_spec.py atlas_fields.py flex_blend.py flex_check.py validate.cjs package.json pnpm-lock.yaml lab_view.js'.split():
  shutil.copyfile(R/'src'/nm,M/'Source'/nm)
 for src,dst in [('docs/ModelReadme.md','README.md'),('docs/Attribution.md','Attribution.md'),('docs/licenses/SourceNotices.json','Licenses/SourceNotices.json'),('docs/licenses/Adobe-Source-Sans-OFL.md','Licenses/Adobe-Source-Sans-OFL.md'),('lab/assets/Source-Sans-OFL.txt','Licenses/Source-Sans-OFL.txt'),('lab/assets/Three-MIT.txt','Licenses/Three-MIT.txt'),('data/raw/figshare_datacite.json','Licenses/figshare_datacite.json'),('paper/References.json','Licenses/References.json')]:
  target=M/dst;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(R/src,target)
 for f in ['field_displacements','field_links','field_energy','mass_scenarios','pose']:
  shutil.copyfile(RES/(f+'.csv'),M/('Source/'+f+'.csv'))
 for f in ['mount_sections','parts','guide_nodes']:
  shutil.copyfile(R/('data/derived/'+f+'.csv'),M/('Source/'+f+'.csv'))
 for qa in ['Khronos','imported']:
  d=json.loads((M/('QA/'+qa+'.json')).read_bytes());assert len(d)==8
  if qa=='Khronos':assert not sum(v['issues']['numErrors']+v['issues']['numWarnings'] for v in d.values())
  else:assert all(not r['vertex_color_missing'] for r in d.values())
 checks=manifest(M,True);dest=M/'TITAN-Models-20261218-v1.zip'
 with zipfile.ZipFile(dest.with_suffix('.part'),'w',allowZip64=True) as z:
  for code,key in checks:
   zi=zipfile.ZipInfo('TITAN-Models/'+key,(2026,12,18,0,0,0));zi.external_attr=0o100644<<16
   zi.compress_type=zipfile.ZIP_STORED if key.endswith(('.png','.blend','.npz')) else zipfile.ZIP_DEFLATED
   z.writestr(zi,(M/key).read_bytes(),compresslevel=3)
 with zipfile.ZipFile(dest.with_suffix('.part'))as z:
  assert len(z.namelist())==len(checks)
  for code,key in checks:
   with z.open('TITAN-Models/'+key)as f:assert hashlib.file_digest(f,'sha256').hexdigest()==code
 dest.with_suffix('.part').replace(dest)
 if '--local' in sys.argv:
  (R/'history/models_release.json').write_text(json.dumps(dict(name=dest.name,size=dest.stat().st_size,sha256=sha(dest),members=len(checks),manifest_sha256=sha(M/'CHECKSUMS.sha256')),indent=2),encoding='utf8')
 print(dest,sha(dest),flush=True)
if __name__=='__main__':
 if '--models' in sys.argv:library()
 if '--root' in sys.argv:manifest(ROOT)
