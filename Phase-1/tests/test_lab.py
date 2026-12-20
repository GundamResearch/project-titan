"""Exercise the offline entry point, GLB controls and numerical transfer inside Chromium."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os,csv,math,time,sys,json
R=Path(__file__).resolve().parents[1];D=R/'work/lab_tests';D.mkdir(parents=True,exist_ok=True)
url=(Path(sys.argv[1]) if len(sys.argv)>1 and not sys.argv[1].startswith('--')else R/'lab/index.html').resolve().as_uri()
with sync_playwright() as pw:
 cand=sorted(Path(os.environ['PLAYWRIGHT_BROWSERS_PATH']).glob('chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
 b=pw.chromium.launch(executable_path=str(cand[-1])if cand else None,headless=True,args=[]if '--poster'in sys.argv else ['--enable-gpu','--use-angle=d3d11'],downloads_path=str(D))
 errors=[];external=[];sizes=[]
 page=b.new_page(viewport={'width':1440,'height':1000},accept_downloads=True)
 page.on('pageerror',lambda e:(print('js',str(e)),errors.append(str(e))))
 page.on('console',lambda e:print('console',e.type,e.text[:220])if e.type in ['warning','error']else None)
 page.on('request',lambda r:external.append(r.url) if r.url.startswith('http')else None)
 page.goto(url,wait_until='load')
 def shot(label):
  page.wait_for_timeout(450)
  sizes.append([label,*page.evaluate("()=>[document.documentElement.scrollWidth,window.innerWidth, document.documentElement.scrollHeight]")])
  page.screenshot(path=D/(label+'.png'),full_page=True)
 def val(s,prop='textContent'):return page.locator(s).evaluate('(x,p)=>x[p]',prop)
 def click(s):page.locator(s).click(timeout=4000)
 def select(k,v):page.locator('#f_'+k).select_option(str(v),timeout=4000)
 def tab(v):click('[data-param=page][data-set='+v+']')
 def ready(key):
  if '--poster'in sys.argv:return
  page.wait_for_function("k=>document.querySelector('#space').dataset.layer===k",arg=key,timeout=15000)
 def download(n):
  with page.expect_download(timeout=4500)as info:click('button.download')
  p=D/(str(n)+'.csv');info.value.save_as(p)
  with p.open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
 page.wait_for_timeout(1800)
 shot('home')
 print('initial',val('#space','className'),val('#readout'),val('#record')[:160])
 if '--preview'in sys.argv:b.close();sys.exit()
 ready('life')
 assert '99.4' in val('#readout') and '51.6'in val('#settings')
 rows=download(1)
 with (R/'results/cuts.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 assert len(rows)==21
 for row in rows:
  a=actual[int(row['source_row'])-2]
  assert a['profile']==row['profile'] and a['load']==row['load']
  assert math.isclose(float(row['active_N']),float(a['active_N']),rel_tol=1e-11)
 click('#sweep summary');click('[data-param=cell][data-set="820"]');shot('sweep')
 click('#sweep summary')
 select('load','pull');select('mass','fixed');select('profile','mixed');select('sensor','r_m')
 click('[data-set="axial"]');ready('axial');click('[data-param="cut"][data-set="17"]')
 assert '18  ·'in val('#record')
 shot('route')
 click('[data-set="tissue"]');ready('muscle')
 p=page.locator('#space').bounding_box();x=p['x']+p['width']*.55;y=p['y']+p['height']*.55
 page.mouse.move(x,y);page.mouse.down();page.mouse.move(x+51,y+32,steps=6);page.mouse.up();shot('muscle')
 click('#locale');tab('bend')
 assert '3.740'in val('#settings');click('[data-param=mode][data-set="13"].hit')
 assert '0.322'in val('#settings')
 shot('bend')
 select('algorithm','rod');assert '0.321'in val('#settings')
 assert page.locator('#f_equal').is_disabled()
 select('algorithm','prism');select('topology','independent')
 shot('independent')
 select('topology','sliding');click('#f_equal')
 assert len(download(2))==13
 tab('face');shot('face');assert '2.963'in val('#settings')
 click('[data-param=align][data-set="120"].action')
 assert '0.772' in val('#settings')
 shot('offset')
 rows=download(5);assert len(rows)==161
 with (R/'results/alignment.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 for row in rows:
  a=actual[int(row['source_row'])-2]
  assert a['scheme']==row['scheme'] and math.isclose(float(row['first']),float(a['first']),rel_tol=1e-10)
 select('kind','volume');select('units','mm');assert '2.743'in val('#settings')
 click('[data-param=align][data-set="100"].action');shot('fixedmm')
 select('kind','isolated');select('units','fraction')
 tab('pelvis');shot('pelvis');assert '0.974'in val('#settings') and '2.122'in val('#record')
 rows=download(6);assert len(rows)==10
 with (R/'results/incremental_profiles.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 for row in rows:
  a=actual[int(row['source_row'])-2]
  assert a['mass']==row['mass'] and math.isclose(float(row['high_deg']),float(a['high_deg']),rel_tol=1e-8,abs_tol=1e-12)
 select('ties','volume');assert '1.015'in val('#settings')
 select('pin','outline');select('depth','mixed');select('bg','1200000')
 click('[data-param=gap][data-set="7"].hit');shot('pelvis_cut');assert 'Gap 8'in val('#record')
 select('pin','fixed');select('bg',0)
 tab('pre');shot('pre')
 assert '9.96'in val('#settings') and '1.063'in val('#readout')
 rows=download(7);assert len(rows)==20
 with (R/'results/restlength_gaps.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 for row in rows:
  x=actual[int(row['source_row'])-2]
  assert x['route']==row['route'] and math.isclose(float(row['fraction']),float(x['fraction']),rel_tol=1e-9)
 select('gr','common_foot');assert '3.29'in val('#settings') and '1.614'in val('#readout')
 select('gb','outline');select('gr','area');click('[data-param=gi][data-set="8"].hit')
 assert 'Gap 9'in val('#record') and '0.810'in val('#readout')
 tab('tors');shot('tors')
 assert '0.99026'in val('#record') and '74.24'in val('#readout')
 rows=download(8);assert len(rows)==4
 with (R/'results/bilateral_tangent.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 for row in rows:
  x=actual[int(row['source_row'])-2]
  assert x['scheme']==row['scheme'] and math.isclose(float(row['twist_ratio']),float(x['twist_ratio']),rel_tol=1e-10)
 select('tg',1);assert '1.03395'in val('#record')
 select('tm','central');assert '1.00000'in val('#record')
 select('tm','parallel');select('ty','inner');select('ts','footprint')
 tab('impact');click('[data-set="peak"]');shot('impact');assert len(download(4))==2001;select('dir','y_mm');select('ip','mixed')
 tab('walk');ready('life');shot('walk')
 assert '47' in val('#readout') and '0.703' in val('#extra')
 with page.expect_download(timeout=5000)as td:click('#downloadMix')
 td.value.save_as(D/'mixtures.csv')
 with (D/'mixtures.csv').open(encoding='utf-8-sig')as f:rows=list(csv.DictReader(f))
 assert len(rows)==47
 with (R/'results/force_mixtures.csv').open(encoding='utf8')as f:actual=list(csv.DictReader(f))
 for row in rows:
  x=actual[int(row['source_row'])-2]
  assert x['pattern']==row['pattern'] and math.isclose(float(row['common_min_J']),float(x['common_min_J']),rel_tol=1e-9)
 if '--poster'not in sys.argv:
  click('#play');t=page.evaluate('TitanView.time');page.wait_for_timeout(430);u=page.evaluate('TitanView.time');assert t!=u;click('#play')
 select('match','tail');assert 'Excluded'in val('#settings')
 shot('invalid')
 select('match','trunk');select('pattern','neck');select('phase','270');select('amp',2)
 select('split','front')
 assert len(download(3))==64
 tab('mass');shot('mass')
 assert '173.9' in val('#readout') and '291.8' in val('#readout') and '173.5' in val('#record')
 rows=download(10)
 with (R/'results/work_parity_curves.csv').open(encoding='utf8') as fd:src=list(csv.DictReader(fd))
 assert len(rows)==21
 for row in rows:
  src0=src[int(row['source_row'])-2]
  for k in ['low_J','high_J','nearest_J','added_kg']:assert math.isclose(float(src0[k]),float(row[k]),rel_tol=1.e-9,abs_tol=1.e-8)
 click('#scheme [data-set="0"]')
 assert '640.4'in val('#settings')
 select('ruleM','ramp')
 click('#graph [data-set="0"]')
 select('caseID',46);click('#scheme [data-set="20"]')
 assert '405.7' in val('#settings')
 tab('choice');shot('choice')
 assert '450.7' in val('#settings') and '4.9696' in val('#record')
 rows=download(11)
 with (R/'results/movement_margin.csv').open(encoding='utf8') as fd:src=list(csv.DictReader(fd))
 assert len(rows)==13
 for row in rows:
  src0=src[int(row['source_row'])-2]
  assert math.isclose(float(src0['new_difference_J']),float(row['new_difference_J']),rel_tol=1.e-10)
 click('#graph [data-set="12"]');assert '913.3'in val('#record')
 select('kSeed',0);assert '1,172.2'in val('#settings')
 select('kSplit','nearest');select('kSpeed',1.8);select('kGuard',0)
 assert '1,129'in val('#readout') or '1129'in val('#readout')
 tab('check');shot('audit')
 assert '10.3%'in val('#evidence')
 page.set_viewport_size(dict(width=385,height=850));shot('audit_mobile')
 tab('support');click('[data-param=act][data-set=reset]');ready('life');shot('support_mobile')
 tab('bend');shot('bend_mobile');tab('face');shot('face_mobile');tab('pelvis');shot('pelvis_mobile');tab('pre');shot('pre_mobile');tab('tors');shot('tors_mobile');tab('walk');shot('walk_mobile');tab('mass');shot('mass_mobile');tab('choice');click('[data-param=act][data-set=reset]');shot('choice_mobile')
 click('#locale');tab('support');shot('zh_mobile')
 print('screens',sizes,'errors',errors,'external',external)
 assert not errors and not external and all(a[1]<=a[2]for a in sizes)
 b.close()
 out={'browser':'Chromium','sizes':sizes,'errors':errors,'external_requests':external,'row_check':'cuts 21/21, alignment 161/161, incremental rotations 10/10, rest gravity 20/20, twist 4/4, contact mixtures 47/47, parity curve 21/21 across four columns, movement margins 13/13','GLB_required':'--poster'not in sys.argv}
 (R/'history'/('lab_portable.json'if 'TITAN-Lab'in url else 'lab_lite.json' if '--poster'in sys.argv else 'lab_checks.json')).write_text(json.dumps(out,indent=2),encoding='utf8')