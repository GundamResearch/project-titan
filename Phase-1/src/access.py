from fetch import *
from html.parser import HTMLParser
import re
def try_external():
 for s in ('https://datadryad.org/downloads/file_stream/22537','https://datadryad.org/stash/downloads/file_stream/22537','https://datadryad.org/downloads/file_stream/22537?download=1'):
  p=raw/'SupportingInformation.pdf'
  collect({p.name:s})
  if p.exists():
   assert hashlib.md5(p.read_bytes()).hexdigest()=='8510c8c27751e13c93aa65515da20a8a'
   break
 urls={'molnar2014.pdf':'https://www.rvc.ac.uk/Media/Default/Structure%20and%20Motion/Documents/Molnar%202014-%20croc%20vert%20stiffness.pdf',
 'jeb_links.html':'https://doi.org/10.1242/jeb.089904','dryad_links.html':'https://datadryad.org/dataset/doi:10.5061/dryad.09kf4g02','stovall1950.pdf':'https://brantworks.com/resources/Acrocanthosaurus/Stoval%26Langston_1970_Acrocanthosaurus.pdf',
 'molnar.json':'https://api.crossref.org/works/10.1242/jeb.089904'}
 collect(urls)
 for n in ['jeb_links.html','dryad_links.html']:
  if (raw/n).exists():
   t=(raw/n).read_text('utf-8',errors='ignore')
   print([a[:200] for a in re.findall('href="([^"]+)"',t) if any(z in a for z in ['suppl','download','file_stream','stash:'])][:20])
if __name__=='__main__':try_external()