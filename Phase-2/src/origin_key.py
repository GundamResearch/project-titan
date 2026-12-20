"""Optional audit of tone at selected interior pixels of a printed preparation diagram.
The site numbering is graphical and supplies no anatomical coordinates.
No catalogue illustration is reproduced. Supply a local, legally accessed PDF.
"""
from pathlib import Path
import hashlib,json,csv,sys
import numpy as np
import pypdfium2 as pp
R=Path(__file__).resolve().parents[1]
D=R/'evidence'
URL='https://www.bhigr.com/wp-content/themes/black-hills-institute/assets/pdfs/BHIGR_Acrocanthosaurus.pdf#page=2'
DIGEST='0c26c7928581245b420d2d66e3a1e847fa4f8e91933debe83285d404e2902722'
# Top and lower interior anchors of ten consecutive silhouettes. Native 1500 by 504 image.
# Origin upper left. Cranial direction right. Deliberately avoid outlines and the ilium.
rows=[(806,91,816,128),(827,79,840,119),(844,70,854,114),(863,61,869,111),(883,57,886,110),
      (903,52,906,110),(922,53,925,118),(941,55,942,119),(957,59,959,119),(977,62,977,120)]
def main(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==DIGEST
    f=pp.PdfDocument(str(p));page=f[1]
    z=next(g for g in page.get_objects()if g.type==3 and g.get_px_size()==(1500,504))
    u=np.array(z.get_bitmap().to_pil().convert('RGB').convert('L'))
    out=[]
    for no,(x,y,a,b)in enumerate(rows,1):
        for j in range(9):
            t=j/8
            i,k=round(x*(1-t)+t*a),round(y*(1-t)+t*b)
            vals=[]
            for dx in [-1,0,1]:
                for dy in [-1,0,1]:
                    for h in [1,2]:
                        v=u[k+dy-h:k+dy+h+1,i+dx-h:i+dx+h+1]
                        vals.append(int(np.median(v)))
            value=int(np.median(u[k-1:k+2,i-1:i+2]))
            tone='dark' if min(vals)>55 and max(vals)<115 else 'light' if min(vals)>145 and max(vals)<220 else 'edge'
            out.append(dict(site=no,point=j,source_x=i,source_y=k,median=value,low=min(vals),high=max(vals),category=tone))
    with (D/'BHI_key.csv').open('w',encoding='utf8',newline='')as stream:
        tab=csv.DictWriter(stream,fieldnames=list(out[0]),lineterminator='\n');tab.writeheader();tab.writerows(out)
    for i in range(10):print(i+1,[r['median'] for r in out if r['site']==i+1],
                              ''.join(r['category'][0]for r in out if r['site']==i+1))
if __name__=='__main__':
    main(Path(sys.argv[1])if len(sys.argv)>1 else R/'work/search/BHI_fran.pdf')

