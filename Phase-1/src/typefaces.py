"""Instantiate the vendored OFL variable font for PDF and video renderers."""
from paths import *
from functools import lru_cache
@lru_cache(None)
def sans(w=450):
 p=OUT/'work/type'/f'SourceSans3-{w}.ttf'
 if not p.exists():
  from fontTools.ttLib import TTFont
  from fontTools.varLib.instancer import instantiateVariableFont
  p.parent.mkdir(exist_ok=True,parents=True)
  f=TTFont(ROOT/'lab/assets/source-sans.woff2')
  f.flavor=None
  f=instantiateVariableFont(f,{'wght':w})
  for key,value in [(1,f'Source Sans {w}'),(2,'Regular'),(4,f'Source Sans {w} Regular'),(6,f'SourceSans3-{w}'),(16,f'Source Sans {w}'),(17,'Regular')]:
   f['name'].setName(value,key,3,1,0x409)
  f.save(p)
 return str(p)
def fontpath(w):
 if isinstance(w,int):return sans(w)
 p=Path(os.getenv('WINDIR',r'C:\Windows'))/'Fonts'/dict(book='georgia.ttf',latin='georgiai.ttf',mono='consola.ttf',title='georgiab.ttf')[w]
 if p.is_file():return str(p)
 from matplotlib import font_manager
 return font_manager.findfont({'book':'DejaVu Serif','latin':'DejaVu Serif:italic','mono':'DejaVu Sans Mono','title':'DejaVu Serif:bold'}[w])