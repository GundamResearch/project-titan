"""Typeset the paper sources and regenerate editable author files offline."""
from bibliography import *
from docx import Document
from docx.shared import Pt, Inches,RGBColor
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH as AL, WD_TAB_ALIGNMENT as TAB
from docx.enum.table import WD_TABLE_ALIGNMENT as TA, WD_CELL_VERTICAL_ALIGNMENT as VA
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import csv,os,sys,json
import pandas as pd
PAPER=OUT/'paper';SUB=OUT/'submission'
for d in (PAPER,SUB):d.mkdir(exist_ok=True,parents=True)
BODY=(ROOT/'paper/Manuscript.source.md').read_text(encoding='utf8')
CAP=(ROOT/'paper/Captions.source.md').read_text(encoding='utf8')
TITLE=BODY.splitlines()[0][2:]
font='Times New Roman'
def node(tag,**kwargs):
 o=OxmlElement('w:'+tag)
 for k,v in kwargs.items():o.set(qn('w:'+k),str(v))
 return o
def prop(obj,name,**v):
 for old in obj.findall(qn('w:'+name)):obj.remove(old)
 el=node(name,**v);obj.append(el);return el
def setfont(t,name=font,sz=12):
 t.font.name=name
 t.font.size=Pt(sz)
 t.font.color.rgb=RGBColor(0,0,0)
 r=t._element.get_or_add_rPr()
 f=r.find(qn('w:rFonts'))
 for q in list(f.attrib):
  if 'theme' in q.lower():f.attrib.pop(q)
 for key in ['ascii','hAnsi','cs','eastAsia']:f.set(qn('w:'+key),name)
def field(p,name):
 f=node('fldSimple',instr=' '+name+' ');p._p.append(f)
def format_doc(title,lines=False,spacing=2,footer=None):
 d=Document();pr=d.core_properties;pr.title=title.replace('*','');pr.subject='Research draft for human review';pr.author='Project TITAN';pr.last_modified_by='Project TITAN';pr.keywords='Acrocanthosaurus, axial mechanics, neural spines'
 pr.comments='Generated with OpenAI Codex. Human authorship and approval pending.'
 sec=d.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11)
 sec.left_margin=sec.right_margin=sec.top_margin=sec.bottom_margin=Inches(1.)
 sec.header_distance=sec.footer_distance=Inches(.5)
 if lines:
  el=node('lnNumType',countBy=1,start=0,distance=350,restart='continuous')
  sec._sectPr.insert_element_before(el,'w:cols','w:docGrid')
 n=d.styles['Normal'];setfont(n)
 g=n.paragraph_format;g.space_before=g.space_after=Pt(0);g.line_spacing=spacing;g.widow_control=True
 g.first_line_indent=Inches(0);g.alignment=AL.LEFT
 n.font.italic=False;n.font.bold=False
 for s in ['Title','Heading 1','Heading 2','Heading 3','Footer','Header','TITAN body','TITAN ref','TITAN abstract','TITAN caption','TITAN equation']:
  if s in d.styles:sty=d.styles[s]
  else:sty=d.styles.add_style(s,WD_STYLE_TYPE.PARAGRAPH)
  sty.base_style=n
  for old in list(sty.element):
   if old.tag.split('}')[-1]in ('rPr','pPr'):sty.element.remove(old)
  setfont(sty)
  f=sty.paragraph_format
  if s in ['Heading 1','Heading 2','Heading 3','Title']:
   sty.font.bold=True;f.keep_with_next=True;f.keep_together=True
   if s in ['Heading 1','Title']:f.alignment=AL.CENTER
   if s in ['Heading 2','Heading 3']:sty.font.italic=True
   if s.startswith('Heading'):prop(sty.element.get_or_add_pPr(),'outlineLvl',val=int(s[-1])-1)
  if s=='TITAN body':f.first_line_indent=Inches(.25)
  if s=='TITAN ref':f.first_line_indent=Inches(-.25);f.left_indent=Inches(.25)
  if s=='TITAN equation':
   f.tab_stops.add_tab_stop(Inches(3.25),TAB.CENTER)
   f.tab_stops.add_tab_stop(Inches(6.45),TAB.RIGHT);f.keep_together=True
  if s in ['Footer','Header']:f.line_spacing=1.;f.widow_control=False
 p=sec.footer.paragraphs[0];p.style='Footer'
 if footer:
  p.paragraph_format.tab_stops.add_tab_stop(Inches(6.48),TAB.RIGHT)
  r=p.add_run(footer);r.font.size=Pt(10);p.add_run('\t')
 else:p.alignment=AL.RIGHT
 field(p,'PAGE')
 cfg=d.settings.element;prop(cfg,'updateFields',val='true')
 prop(cfg,'autoHyphenation',val='0')
 return d
UP={'ᵀ':'T','⁻':'−','¹':'1','²':'2','³':'3','⁴':'4','⁵':'5','⁶':'6','⁷':'7','⁸':'8','⁹':'9','⁰':'0'}
DN={'₀':'0','₁':'1','₂':'2','₃':'3','ₖ':'k'}
def rich(p,text,b=False,i=False,size=None):
 def emit(s,bold=False,it=False):
  for a in re.split('(['+''.join(UP)+']+|['+''.join(DN)+']+|_low\\b|_high\\b)',s):
   if not a:continue
   up=a[0] in UP;dn=a[0] in DN or a in ['_high','_low']
   if up:a=''.join(UP[c]for c in a)
   if dn:a=a[1:]if a.startswith('_')else ''.join(DN[c]for c in a)
   r=p.add_run(a)
   if bold or b:r.bold=True
   if it or i:r.italic=True
   if up:r.font.superscript=True
   if dn:r.font.subscript=True
   if size:r.font.size=Pt(size)
 for a in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*)',text):
  if not a:continue
  if a.startswith('**') and a.endswith('**'):emit(a[2:-2],True)
  elif a.startswith('*')and a.endswith('*') and len(a)>1:emit(a[1:-1],it=True)
  else:emit(a)
def para(d,s,style='Normal',**kw):
 p=d.add_paragraph(style=style);rich(p,s,**kw);return p
def manual_page(d,s,*args,**kwargs):
 a=para(d,s,*args,**kwargs);a.paragraph_format.page_break_before=True;return a
def eq(d,s):
 st,n=s.rsplit('|',1)
 p=d.add_paragraph(style='TITAN equation')
 p.add_run('\t');rich(p,re.sub(r'([A-Za-zΑ-Ωα-ω]+)',r'*\1*',st.strip()));p.add_run('\t('+n+')')
def sources():
 keys=cited(BODY+'\n'+CAP);save_refs(keys)
 assert len(set(keys))==len(refs(keys))
 z=render_cites(BODY)+'\n\n## Literature Cited\n\n'+'\n\n'.join(formatted(r) for r in refs(keys))+'\n\n'+render_cites(CAP)+'\n'
 assert not re.search('[!@~]{',z)
 assert len(set(cited(BODY)))==len(set(keys))
 (PAPER/'Manuscript.md').write_text(z,encoding='utf8')
 return z
def manuscript():
 z=sources()
 d=format_doc(TITLE,True)
 para(d,TITLE,style='Title')
 p=para(d,'[Human author name pending]¹*')
 p.alignment=AL.CENTER
 para(d,'¹[Affiliation, city, postal code and country pending]')
 para(d,'*Correspondence [email address pending]')
 para(d,'RRH  *MECHANICS OF TALL NEURAL SPINES*')
 para(d,'LRH  [AUTHOR NAME PENDING]')
 p=para(d,'Research Article',i=True)
 p.paragraph_format.space_before=Pt(24)
 para(d,'Eight figures and two tables supplied as separate files.')
 p=para(d,'Review draft. Human authorship, independent review, declarations and repository links are pending.',i=True);p.paragraph_format.space_before=Pt(24)
 section=None
 for ln in z.splitlines()[1:]:
  line=ln.strip()
  if not line:continue
  if line.startswith('## '):
   section=line[3:]
   if section in ['Non-technical Summary','Abstract']:
    p=manual_page(d,section,'TITAN abstract',b=True);p.paragraph_format.keep_with_next=True
    prop(p._p.get_or_add_pPr(),'outlineLvl',val=0)
   elif section in ['Introduction','Literature Cited','Figure Captions','Table Captions']:manual_page(d,section,'Heading 1')
   else:para(d,section,'Heading 1')
  elif line.startswith('### '):para(d,line[4:],'Heading 2')
  elif line.startswith('= '):eq(d,line[2:])
  elif section in ['Non-technical Summary','Abstract']:para(d,line,'TITAN abstract')
  elif section=='Literature Cited':
   p=para(d,line,'TITAN ref')
   p.paragraph_format.keep_together=True
  elif section in ['Figure Captions','Table Captions']:
   p=para(d,line,'TITAN caption');p.paragraph_format.keep_together=True
  else:para(d,line,'TITAN body')
 d.save(PAPER/'Manuscript.docx')
 cnt=dict(words_space_delimited_including_captions_references=sum(len(p.text.split())for p in d.paragraphs),
      abstract=len(BODY.split('## Abstract')[1].split('## Introduction')[0].split()),
      nontechnical=len(BODY.split('## Non-technical Summary')[1].split('## Abstract')[0].split()),figures=8,tables=2,
      unique_citations=len(set(cited(BODY))),all_citations=len(cited(BODY+CAP)))
 print(cnt);save_json(HIST/'paper_structure.json',cnt)
def table(d,head,rows,widths,size=11,align=None):
 a=d.add_table(rows=1+len(rows),cols=len(widths))
 a.alignment=TA.CENTER;a.autofit=False
 pr=a._tbl.tblPr
 borders=prop(pr,'tblBorders')
 for q in ['top','left','right','bottom','insideH','insideV']:
  borders.append(node(q,val='single' if q in ['top','bottom']else'nil',sz=8 if q in ['top','bottom']else 0,color='000000'))
 mar=prop(pr,'tblCellMar')
 for k,v in [('left',50),('right',50),('top',68),('bottom',68)]:mar.append(node(k,w=v,type='dxa'))
 for col,w in zip(a.columns,widths):col.width=Inches(w)
 for i,items in enumerate([head]+rows):
  row=a.rows[i];tr=row._tr.get_or_add_trPr();tr.append(node('cantSplit'))
  if i==0:tr.append(node('tblHeader'))
  for j,(s,wd)in enumerate(zip(items,widths)):
   cell=row.cells[j];cell.width=Inches(wd)
   cell.vertical_alignment=VA.CENTER
   para0=cell.paragraphs[0];para0.paragraph_format.line_spacing=1.
   para0.alignment=(align[j]if align else AL.LEFT if j==0 else AL.RIGHT)
   rich(para0,str(s),b=i==0,size=size)
   if i==0:
    bo=prop(cell._tc.get_or_add_tcPr(),'tcBorders');bo.append(node('bottom',val='single',sz=5,color='000000'))
 return a
def tabcap(d,q):
 p=para(d,q,'TITAN caption');p.paragraph_format.keep_with_next=True
 p.paragraph_format.space_after=Pt(9)
def save_tables():
 cap=render_cites(CAP).split('## Table Captions')[1].strip().split('\n\n')
 d=format_doc('Table 1. Mass and active demand',False,1.18)
 tabcap(d,cap[0])
 z=pd.read_csv(RES/'mass_scenarios.csv').query('matching=="native"').set_index('profile')
 v=pd.read_csv(RES/'statics.csv').query('matching=="native" and load=="stand"').set_index('profile')
 pv=[('short','Low','—',0.,0.,0),('sail','Thin','0',0.,0.,0),('fat','Fat','1',0.,0.,0),('muscle','Muscle','1',.60,0.,0),('ligament','Ligament','0.10',0.,.90,4500),('mixed','Mixed','0.55',.35,.80,2500)]
 fields1=['Body','Mass\n(kg)','x\n(m)','z\n(m)','Roll inertia\n(kg m²)','Pitch inertia\n(kg m²)']
 rows1=[]
 for k,name,*a in pv+[('allo','*Allosaurus*'),('rex','*Tyrannosaurus*')]:
  p=z.loc[k];rows1.append([name,f'{p.kg:.0f}',f'{p.x:.3f}',f'{p.z:.3f}'.replace('-','−'),f'{p.Iroll:.0f}',f'{p.Ipitch:.0f}'])
 table(d,fields1,rows1,[1.30,.91,.72,.75,1.32,1.49],11.5)
 p=para(d,'Attachment assumptions and standing demands',b=True)
 p.paragraph_format.space_before=Pt(13);p.paragraph_format.space_after=Pt(6)
 fields2=['Body','Fill','Active\nfraction','Passive\nfraction','Area\n(mm²)','Peak\n(kN)','Muscle\n(kg)']
 rows2=[[name,f,f'{aa:.2f}',f'{pp:.2f}',str(area),f'{v.loc[k].peak_extensor_N/1000:.1f}',f'{v.loc[k].required_muscle_kg:.1f}']for k,name,f,aa,pp,area in pv]
 table(d,fields2,rows2,[1.13,.57,.95,1.,.91,.90,1.03],11.5)
 p=para(d,'Fill interpolates thin to thick mass moments. Low excludes the separate dorsal layer. Fractions multiply excess height. Passive area is the untapered reference value. Peak denotes the maximum active extensor tension across cuts. Muscle is an equivalent requirement at 3° excursion, including any antagonist demand. A zero fraction still permits the basal active path.',size=11.5)
 p.paragraph_format.space_before=Pt(10)
 d.save(SUB/'Table1.docx')
 rows=[
 ['B1','Torso median error below 25% and below neck error.','18.64% versus 28.73%. Both met on refitted holdout rows.'],
 ['B2','Ventral decline positive, greater than dorsal decline and 10%–35% after epaxial removal.','10.30% versus −9.96%. Central values met. Resolution interval spans 10%.'],
 ['B3','Thin mass within 20%, horizontal center within 0.20 m, normalized pitch inertia within 30%.','16.62% and −0.097 m. Both met. Whole-body inertia unscorable.'],
 ['S1','Force drops in >90% and joint-level moment rises in >60% of 8192 designs.','Both in all rows. A wider design admits counterexamples.'],
 ['F1, F2','Opposing directional effects in nonuniform beams and solids.','Met for both solid sections and the beam.'],
 ['N1','First ratio >1.5, last <0.8, crossing by pattern 7 for preloaded rods.','3.735 and 0.321. Crossing by pattern 4. All met.'],
 ['A1–A3','Peak force ratio <0.65, greater interior root moment and stress screen exceeded in both bodies.','All met for gravity and muzzle cases. Ratios 0.487 and 0.475.'],
 ['P1–P3','Face loads retain opposite effects and diminish smooth gain.','2.963 and 0.272. All met.'],
 ['B4','Ventral excursion gains dominate after ligament removal, >⅔ of joints gain >0.5°. Two muscle controls.','Mean directions met. Only 7/12 exceeded 0.5°. Ventral-muscle control sensitive to perturbation.'],
 ['G1–G3','Projected geometry gives opposing effects with a crossing by pattern 5.','1.232 and 0.255. Crossing at 2. All met.'],
 ['J1–J4','Crossed resists twist more than parallel. Height improves crossed twist. Paired pitch reverses. Rank limited.','Height prediction failed (0.990). Others met. Rank is a construction check.'],
 ['W1–W5','Higher work under common mixtures or separate minimization. Unmatched signs can differ. Route alone saves work.','All met. Minimum extra work 0.260 kJ with common weights. W5 checks accounting.'],
 ['R1–R5','Pelvic extension changes stiffness ranking. Neither path carries half the load. Elevation improves proportional support.','Last prediction failed. The high route needs initial slack. Others met.'],
 ['M1–M4','Reference parity below thin mass. Some mixture above it. Twofold range in half the motions. Thin costs more.','Twofold prediction failed (9/47). Others met. Median 38.9 kg at parity.'],
 ['K1–K4','High admits more slow strides. Higher work within motions. Independent choice reverses the slow ranking.','Slow reversal failed on both menus. Others met. All 2348 paired changes positive.'] ]
 d=format_doc('Table 2. Local challenges',False,1.12);tabcap(d,cap[1])
 table(d,['Test','Prediction','Outcome'],rows,[.80,2.91,2.78],10.75,align=[AL.LEFT]*3)
 p=para(d,'B1–B4 address previously published data. B3 shares scan provenance. The other labels refer to model challenges. Full thresholds and remaining criteria are in Supplementary Material 1.',size=11)
 p.paragraph_format.space_before=Pt(8)
 d.save(SUB/'Table2.docx')
 save_json(PAPER/'TableContents.json',[dict(caption=cap[0],parts=[dict(headers=fields1,rows=rows1),dict(headers=fields2,rows=rows2)]),dict(caption=cap[1],parts=[dict(headers=['Test','Prediction','Outcome'],rows=rows)])])
if __name__=='__main__':
 manuscript();save_tables()