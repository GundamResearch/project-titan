"""Bundle a no-install standalone exhibit. Only the 3D library receives the GLB-inclusive build."""
from pathlib import Path
import re,json,base64,os,html
from paths import *
def main():
 m=Path(os.environ['TITAN_3D']) if os.getenv('TITAN_3D') else None
 a=ROOT/'lab/assets'
 def inline(p,mime):return 'data:'+mime+';base64,'+base64.b64encode((a/p).read_bytes()).decode()
 imgs={v:inline(v+'.webp','image/webp') for v in ['animal','axial','muscle']}
 css=(a/'bench.css').read_text(encoding='utf8').replace('source-sans.woff2',inline('source-sans.woff2','font/woff2'))
 s=(ROOT/'lab/index.html').read_text(encoding='utf8')
 s=s.replace('<link rel="stylesheet" href="assets/bench.css">','<style>'+css+'</style>')
 credit='Three.js r180 and Source Sans 3 under separate terms. Embedded reconstruction geometry adapts Matthew Dempsey, Dinosaur Convex Hull Volumes, doi:10.6084/m9.figshare.27283401.v2, CC BY 4.0. Orientation, expansion and proxy modelling by Project TITAN. Surface pattern is hypothetical.'
 licenses=credit+'\n\n'+'\n'.join((a/f).read_text(encoding='utf-8')for f in ['Source-Sans-OFL.txt','Three-MIT.txt'])
 s=s.replace('</body>','<template id="credits"><pre>'+html.escape(licenses)+'</pre></template></body>')
 def block(js):return '<script>'+js.replace('</script','<\\/script')+'</script>'
 for tag in ['readings','view','bench']:
  f=OUT/'lab/assets/readings.js'if tag=='readings'else a/(tag+'.js')
  s=s.replace('<script src="assets/'+tag+'.js"></script>',block(f.read_text(encoding='utf8')))
 tag=re.search('<script src="[^"]+TITAN_web.js"></script>',s).group(0)
 art=block('window.TITAN_POSTERS='+json.dumps(imgs,separators=(',',':'))+';')
 simple=OUT/'lab/TITAN-Lite.html'
 simple.write_text(s.replace(tag,art),encoding='utf-8')
 if OUT==ROOT and m and (m/'Exports/TITAN_web.js').is_file():
  f=m/'TITAN-Lab.html'
  f.write_text(s.replace(tag,art+block((m/'Exports/TITAN_web.js').read_text(encoding='ascii'))),encoding='utf8')
  print(f,f.stat().st_size)
 print(simple,simple.stat().st_size)
if __name__=='__main__':main()