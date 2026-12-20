"""Optional source verification, Dempsey et al. 2025 Suppl. Fig S1C, CC BY 4.0.
Extract a narrow strip of threshold classifications, not the rendered source.
Use --save only to initialize new study inputs. Default verifies archived data.
"""
from pathlib import Path
import zipfile,io,hashlib,json,sys,os
from PIL import Image
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
D=R/'probe/input'
def sha(x):return hashlib.sha256(x).hexdigest()
def extract(path):
    raw=Path(path).read_bytes()
    with zipfile.ZipFile(io.BytesIO(raw))as z:png=z.read('word/media/image1.png')
    image=np.array(Image.open(io.BytesIO(png)).convert('RGB'),dtype='int16')
    assert image.shape==(1249,1584,3)
    blue=[208,215,225,235,245];colour=[15,12,10,8,5]
    x0=974;y0=26
    a=image[662+y0:662+111,x0:1233];B=a[:,:,2];V=a[:,:,0]-B
    num=sum(((B<t)&(V>v)).astype('int8')for t,v in zip(blue,colour))
    rows=pd.read_csv(D/'mount_pixels.csv')
    routes=pd.read_csv(R/'data/source/mount_route.csv')
    ref=0
    for r in rows.itertuples():
        mark=routes.iloc[r.guide]
        t=np.flatnonzero(num[r.y-y0,mark.window_left-x0:mark.window_right-x0]>=3)+mark.window_left
        assert len(t)==r.foreground and t.min()==r.left and t.max()==r.right
        ref+=1
    s=('\n'.join(''.join(map(str,row))for row in num)+'\n').encode('ascii')
    m=dict(source='Dempsey et al. (2025), Biological Reviews, supplement S1C, word/media/image1.png',
       doi='10.1111/brv.70026',terms='CC BY 4.0 https://creativecommons.org/licenses/by/4.0/',
       transformation='Each digit is the number of true conditions (blue below threshold and red minus blue above cutoff). Nested, ordered from most to least restrictive. Center threshold is code >= 3.',
       docx_sha256=sha(raw),image_sha256=sha(png),mask_sha256=sha(s),blue=blue,cutoff=colour,verified_rows=ref,
       crop_start_y=662,x0=x0,y0=y0,x1=1233,y1=111,stop='exclusive')
    p=D/'aperture.txt';q=D/'aperture.json'
    if '--save'in sys.argv:
        if p.exists()or q.exists():raise FileExistsError('initial inputs already present')
        p.write_bytes(s);q.write_text(json.dumps(m,indent=2),encoding='utf8')
    else:
        assert p.read_bytes()==s and json.loads(q.read_bytes())==m
    print(json.dumps(m))
if __name__=='__main__':
    extract(next((a for a in sys.argv[1:]if not a.startswith('-')),Path(os.environ.get('TITAN_V1','.'))/'data/raw/BRV-100-1829-s002.docx'))

