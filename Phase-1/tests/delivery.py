"""Workstation release audit. The portable computational archive needs only verify.py."""
from pathlib import Path
import hashlib,json,os,sys,zipfile,re
R=Path(__file__).resolve().parents[1]
M=Path(os.environ['TITAN_3D'])
def data(f):
    return json.loads((R/f).read_bytes())
def sha(f):
    with f.open('rb')as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def audit():
    h=data('history/home_check.json')
    assert not h['problems'] and h['offline'] and len(h['widths'])==4
    assert all(w==x and links>25 and ok and abs(d-146.28)<.01 for w,x,links,ok,d in h['widths'])
    labs={}
    for which in ('checks','lite','portable'):
        q=data('history/lab_'+which+'.json')
        assert not q['errors'] and not q['external_requests']
        assert all(w==sw for _,w,sw,_ in q['sizes'])
        numbers=re.findall(r'(\d+)/(\d+)',q['row_check'])
        assert numbers and all(a==b for a,b in numbers)
        labs[which]={'views':len(q['sizes']),'row_checks':sum(int(a)for a,b in numbers)}
    f=data('history/film_probe.log')
    assert not f['subtitles']['overlapping_cues'] and f['subtitles']['cues']==40
    assert f['streams'][0]['width']==1920 and f['streams'][1]['sample_rate']=='48000'
    z=data('history/models_release.json')
    assert z['sha256']==sha(M/z['name']) and sha(M/'CHECKSUMS.sha256')==z['manifest_sha256']
    for line in (M/'CHECKSUMS.sha256').read_text(encoding='utf8').splitlines():
        code,file=line.split('  ',1)
        assert sha(M/file)==code,file
    assert len(list((R/'figures').glob('*_2col.pdf')))==14
    import pypdfium2 as pdf
    pages={}
    for sub,count in [('report/TITAN-EN',22),('report/TITAN-ZH',22),('paper/Manuscript',34),('submission/SupplementaryMaterial1',26),('submission/CoverLetter',1),('submission/AuthorDeclarations',1),('submission/FigureDescriptions',2)]:
        with pdf.PdfDocument(R/(sub+'.pdf')) as p:
            assert len(p)==count,(sub,len(p))
            assert all(len(page.get_textpage().get_text_bounded().strip())>10 for page in p),sub
            pages[sub]=len(p)
        if not sub.startswith('report/'):
            with zipfile.ZipFile(R/(sub+'.docx'))as d:
                assert 'word/document.xml' in d.namelist() and d.testzip() is None
    return dict(home=h,labs=labs,film=f,pages=pages,model_archive=z,film_sha256=sha(R/'outreach/TITAN.mp4'),plates=14)
if __name__=='__main__':
    report=audit()
    if '--write' in sys.argv:(R/'history/acceptance_delivery.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('PASS',report['labs'],report['pages'])
