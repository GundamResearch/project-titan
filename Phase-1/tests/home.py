"""Check the complete workspace entry, file targets and narrow-screen scrolling."""
from playwright.sync_api import sync_playwright
from pathlib import Path
from urllib.parse import urlparse,unquote
from lxml import html
import os,json
R=Path(__file__).resolve().parents[1]
stats={'offline':True,'links':{},'widths':[],'problems':[]}
for nm in ['index.html','report/TITAN-ZH.html','report/TITAN-EN.html','lab/index.html']:
 fn=R/nm
 d=html.fromstring(fn.read_bytes().decode('utf8'))
 n=0
 for link in d.xpath('//@src | //@href | //@poster'):
  if link.startswith(('https:','http:','data:','#','mailto:')):continue
  p=fn.parent/unquote(urlparse(link).path)
  if not p.is_file() and not p.is_dir():stats['problems'].append([nm,link])
  n+=1
 stats['links'][nm]=n
with sync_playwright()as pw:
 cand=sorted(Path(os.environ['PLAYWRIGHT_BROWSERS_PATH']).glob('chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
 b=pw.chromium.launch(executable_path=str(cand[-1]) if cand else None,headless=True)
 page=b.new_page()
 page.on('pageerror',lambda e:stats['problems'].append(str(e)))
 page.on('request',lambda r:stats.update(offline=False)if r.url.startswith('http')else None)
 page.goto((R/'index.html').as_uri(),wait_until='load')
 page.evaluate('document.fonts.ready')
 for w,h in [(1440,1000),(844,915),(390,850),(320,710)]:
  page.set_viewport_size(dict(width=w,height=h));page.wait_for_timeout(120)
  q=page.evaluate('''()=>[innerWidth,document.documentElement.scrollWidth,document.querySelectorAll("a").length,[...document.images].every(i=>i.naturalWidth>0),document.querySelector('video').duration||0]''')
  stats['widths'].append(q)
  if w in [1440,390]:page.screenshot(path=str(R/f'work/tmp/index{w}.png'),full_page=True)
 b.close()
print(stats)
(R/'history/home_check.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
assert not stats['problems'] and stats['offline'] and all(v[0]==v[1] and v[3]for v in stats['widths'])
