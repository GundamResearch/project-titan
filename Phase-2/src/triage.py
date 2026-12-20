"""Decisions on the saved screen of priority titles. Order tied to this snapshot only."""
from pathlib import Path
import csv
p=Path(__file__).resolve().parents[1]/'evidence'
reasons=[
'Skull, outside axial question','Size-related vertebral anatomy','Cranial endocast','Forelimb mobility',
'Original axial description and support hypothesis','Sacral sampling inventory and thermoregulatory hypothesis',
'Geographic and anatomical record','NCSM specimen description and preservation limits','Gravity estimate, outside test',
'Geographic record','Locomotor reconstruction, loading context','Skull, outside axial question',
'Comparative elongated-spine hypothesis','Other vertebral morphology and mechanics']
reasons+=['Interspinous mechanics or anatomy in a different setting, no focal fossil series in title']*39
reasons+=['Supraspinous histology in other dinosaurs','Plesiosaur neck','Other joint mechanics','Sauropod bifurcation',
'Synced cervical elements in ceratopsians','Comparative epaxial anatomy','Distant fusion comparison','Sauropod tail',
'Mammalian comparison','High-spined ornithopod','High-spined archosauriform','Dinosaur ossified tendon mechanics',
'Other ossified structures','Hadrosaur histology','Sauropod bifurcation','High-spined ornithopods','Non-archosaur comparison',
'Other high-spined theropod','Spacers','Editorial on interspinous devices','Ligament material testing']
with (p/'title_filter.csv').open(encoding='utf-8-sig')as f: rows=list(csv.DictReader(f))
assert len(reasons)==len(rows)==74 and 'Acrocanthosaurus' in rows[4]['title'] and '05039.1' in rows[64]['doi']
with (p/'priority_decisions.csv').open('w',encoding='utf8',newline='')as f:
 w=csv.writer(f)
 w.writerow(['snapshot_index','title','doi','relevance_at_title_screen','role','full_read_counted'])
 for i,(row,reason)in enumerate(zip(rows,reasons)):
  role='context' if i in [1,6,9,10,12,53,58,62,63,64,68,70]else 'primary lead' if i in [4,5,7]else 'outside direct test'
  w.writerow([i,row['title'],row['doi'],reason,role,'no'])

