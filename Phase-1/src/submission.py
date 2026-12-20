"""Editable cover correspondence, author checks and accessible figure descriptions."""
from paper_build import *
from supplement import CAPS
def p(d,t,b=False,i=False,sz=12,space=8):
 x=para(d,t,b=b,i=i,size=sz);x.paragraph_format.space_after=Pt(space);return x
def head(d,s):return para(d,s,'Heading 2')
def save():
 d=format_doc('Cover letter to Paleobiology',False,1.16,footer='PROJECT TITAN     /     Cover letter draft')
 p(d,'[Date of submission]');p(d,'Editors, *Paleobiology*');p(d,'Dear Editors,')
 p(d,'Please consider our Research Article, “'+TITLE+'.” The conspicuous dorsal profile of this theropod invites a mechanical explanation. Yet the same skeletal height can imply very different outcomes depending on where soft tissues attach and how neighboring loads interact.')
 p(d,'We derive a simple result for a row of flexible supports and test it against three-dimensional solids, a lateral reconstruction and an articulated walking model. Shared attachments can raise stiffness under smooth rotations and reduce it under alternating rotations. A change in the terminal restraint can also reverse the ranking under the same torque direction. These results identify anatomical observations that could discriminate among reconstructions.')
 p(d,'Earlier work has examined mass alternatives and simulated locomotion in this taxon. Our study connects a local support mechanism to the cost of carrying extra tissue. Under one specified mass distribution, savings in axial work fell short of the increase in limb work. Matched-mass controls and a search over alternative motions show why an inference of biological advantage would be premature.')
 p(d,'The supplements document external challenges, unsuccessful predictions, model code and numerical checks. OpenAI Codex assisted extensively with the analysis, code, figures and writing. The manuscript and supplement describe its use and the research brief.')
 p(d,'[Corresponding author to complete before sending]',b=True)
 for line in ['Exclusive consideration and prior dissemination [confirm or explain].','All authors have reviewed and approved this version [confirm].','Competing interests of each author [provide disclosure].','Current ethics sanctions affecting any author [provide disclosure].','Review access to data and code [insert verified link or identifier].']:
  p(d,line,sz=11.5,space=2)
 p(d,'Sincerely,',space=3);p(d,'[Name, affiliation and email of corresponding author]',space=2)
 d.save(SUB/'CoverLetter.docx')
 alt=[
 ('Inertial geometry','Thin and thick segment hulls share a hip reference. The thick body is heavier and has a more caudal center. Points on the axial profile show where the model applies tension and divides the mass.'),
 ('Bending patterns','Arrows show partial cancellation on shared supports during smooth bending. For flexible supports the stiffness ratio falls from 3.740 at pattern one to 0.322 at pattern thirteen. Rigid posts retain the advantage.'),
 ('Attachment height','The two facing patches move relative to one another. Lowering the caudal patch by 8.62% of free height removes the smooth advantage. Equal metric offsets retain it throughout the tested range.'),
 ('Pelvic constraint','Ten supports traced from a lateral reconstruction form nine gaps. Applying the same gravity-shaped torque gives a stiffness ratio of 0.815. A loaded pelvic extension raises it to 1.098. Local rotations can still increase.'),
 ('Force and occupancy','A higher active route reduces peak extensor force but increases interior root bending. A muscle-volume proxy crosses the low estimate around 5.28 degrees in standing. Several low-route bins cannot house the local actuators.'),
 ('Motion and work','Vertical head displacement after a pulse is smaller under the passive high scenario. Crossed paths alter twist resistance. In 47 paired strides the limbs add more positive work than the axial line saves.'),
 ('Input sensitivity','Points include lower force with greater active mass. Height use dominates the peak-force ratio, excursion dominates the mass ratio and section width strongly influences stress. Transferred profiles in two other theropods also show a reversal.'),
 ('Checks against published data','Held-out volume errors vary greatly by segment. Earlier mass estimates share a mount. The crocodile preparation shows a small ventral decline. Seven of twelve ostrich joints exceed the forecast ventral increment.')]
 md=['# Figure descriptions for accessibility','Use the matching entry as descriptive text when uploading each figure. These descriptions supplement the captions and their credit lines.']
 d=format_doc('Figure descriptions',False,1.15,footer='PROJECT TITAN     /     Figure descriptions')
 for g,items in enumerate((alt,[(n,s)for n,s,_ in CAPS])):
  for k,(title,txt) in enumerate(items,1):
   name=('Supplementary Figure 'if g else 'Figure ')+str(k)+'   '+title
   if (g,k) in [(1,1)]:manual_page(d,name,'Heading 2')
   else:head(d,name)
   p(d,txt,sz=11.5,space=10)
   md+=['## '+name,txt]
 (SUB/'FigureDescriptions.md').write_text('\n\n'.join(md)+'\n',encoding='utf8')
 d.save(SUB/'FigureDescriptions.docx')
 d=format_doc('Publication decisions and author declarations',False,1.15,footer='PROJECT TITAN     /     Internal author checklist')
 para(d,'Publication decisions and author declarations','Title')
 p(d,'Working form for the accountable authors. This draft has not been submitted. Complete the entries after each author has reviewed the final files.',i=True)
 items=[
 ('Authorship and contact','List each author in the agreed order, institutional affiliation, postal address, ORCID and contribution. Identify the corresponding author and enter a valid email. Confirm approval of this exact version.'),
 ('Originality and exclusivity','State whether this work is under consideration elsewhere. List any prior abstract, preprint or public release of this work and its relationship to this version.'),
 ('Competing interests and sanctions','Obtain an individual declaration of financial and nonfinancial interests and disclose any current ethics sanction for every author. Verify consistency between the letter, portal and paper.'),
 ('Funding and support','Identify funders, awards, supplied resources and any role in study design, analysis or approval. Name nonauthor contributors only with appropriate consent.'),
 ('Collections and ethics','This analysis uses published data and numerical experiments. No new live-animal intervention or direct sampling is reported. Confirm the institutional requirements for secondary data, specimen numbers, permissions and any exceptions.'),
 ('AI and integrity','Review the full mathematical methods, original sources, negative tests, graphics and tool-use disclosure. Name responsible humans for each contribution. Verify the manuscript and supplementary prompt against the journal’s current policy.'),
 ('Data release and permissions','Confirm credits and redistribution terms for versioned files and graphics. Select a license for original work. Deposit the review archive and provide a validated reviewer link. Update the permanent identifier on acceptance.')]
 for title,txt in items:
  head(d,title);p(d,txt,sz=11,space=2);p(d,'[Author response and evidence]',i=True,sz=10.5,space=6)
 d.save(SUB/'AuthorDeclarations.docx')
if __name__=='__main__':save()
