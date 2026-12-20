"""Acquire compact primary bibliographic records. Scoped supplementary search.
This operation is separate from numerical reproduction and requires internet.
"""
from paths import *
from fetch import collect
sources="""Dempsey 10.1111/brv.70026
Corr 10.1002/brv.70118
Bates12 10.1666/10004.1
Bates09 10.1371/journal.pone.0004532
Stovall 10.2307/2421859
Eddy 10.1371/journal.pone.0017932
Bailey 10.1017/S0022336000036076
Macaulay 10.1038/s41467-023-37317-y
Molnar14 10.1242/jeb.089904
Molnar15 10.1098/rsos.150439
Rugose 10.1371/journal.pone.0158962
Snively 10.26879/338
OrganA 10.1002/ar.a.20341
OrganB 10.1666/05039.1
Bishop 10.1017/pab.2020.46
Alligator 10.1111/j.1469-7580.2009.01202.x
Dental 10.1111/pala.70096
Cranial 10.1002/ar.70126
Lockwood 10.1002/spp2.70034
Lockcorr 10.1002/spp2.70037
Range 10.1016/j.cretres.2023.105814
Deinocheirus 10.62051/5p1vfv02
Dorsal 10.1002/jmor.20283
Cteno 10.1371/journal.pone.0025693
Rhea 10.1671/A1129-12
Paleo 10.1016/j.palaeo.2012.03.003
Alexander 10.1111/j.1096-3642.1985.tb00871.x
Cobley 10.1371/journal.pone.0072187
Saltelli 10.1016/j.cpc.2009.09.018
Jansen 10.1016/S0010-4655(98)00154-4
Run 10.7717/peerj.3420
Solver 10.21105/joss.02369
HiGHS 10.1007/s12532-017-0130-5
"""
DATACITE={'Currie':'10.5281/zenodo.4664674','Figshare':'10.6084/m9.figshare.27283401.v2','Dryad':'10.5061/dryad.09kf4g02'}
DOIS={k:v for k,v in [x.split() for x in sources.splitlines() if x.strip()]}
pre={'Dempsey':'dempsey','Corr':'corr','Bates12':'bates12','Bates09':'bates09','Stovall':'stovall','Molnar14':'molnar','Dryad':'datacite_dryad','Figshare':'figshare_datacite'}
def target(k):
 return (pre.get(k,'literature/'+k)+'.json')
def fetch():
 src={target(k):'https://api.crossref.org/works/'+v for k,v in DOIS.items()}
 src.update({target(k):'https://api.datacite.org/dois/'+v for k,v in DATACITE.items()})
 for name,url in src.items():
  if not (RAW/name).exists():collect({name:url})
if __name__=='__main__':fetch()