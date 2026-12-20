"""TITAN. Technical supplement as native Word text and tables with linked source keys."""
from paper_build import *
import numpy as np
from PIL import Image
from collections import OrderedDict
D=format_doc('Supplementary Material 1. '+TITLE,spacing=1.30,footer='PROJECT TITAN     /     Supplementary Material 1')
sec=D.sections[0];p=sec.header.paragraphs[0];p.style='Header'
p.paragraph_format.tab_stops.add_tab_stop(Inches(6.47),TAB.RIGHT)
rich(p,'PALEOBIOLOGY     /     RESEARCH DRAFT\tMECHANICS OF TALL NEURAL SPINES',size=9)
setfont(D.styles['Normal'],sz=11.5)
setfont(D.styles['Heading 1'],sz=15)
setfont(D.styles['Heading 2'],sz=12)
for nm in ['Heading 1','Heading 2']:
 D.styles[nm].paragraph_format.alignment=AL.LEFT
D.styles['Heading 2'].font.italic=False
info=[]
def t(txt,before=0,after=6,size=11.5,style='Normal',**kw):
 a=para(D,txt,style=style,size=size,**kw)
 if len(info) in [4,16,17,18,19] or len(info)>20:a.paragraph_format.line_spacing=1.14
 a.paragraph_format.space_before=Pt(before);a.paragraph_format.space_after=Pt(after)
 return a
def page(title):
 info.append(title)
 a=t(title,0,10,15,'Heading 1')
 if len(info)>1:a.paragraph_format.page_break_before=True
def sub(title):t(title,4,3,12,'Heading 2')
def note(txt):t(txt,5,5,10.5,i=True)
def eqn(txt):
 a=t(txt,1,6,11.5)
 a.alignment=AL.CENTER
def tb(head,rows,widths,left=(0,),size=10.5):
 assert .001>abs(sum(widths)-6.48),widths
 return table(D,head,rows,widths,size,[AL.LEFT if i in left else AL.RIGHT for i in range(len(widths))])
def c(name):return pd.read_csv(RES/(name+'.csv'))
def data(name):return pd.read_csv(OUT/'data/derived'/(name+'.csv'))
def j(name):return json.loads((RES/(name+'.json')).read_text(encoding='utf8'))
def fig(name,alt,maxh=5.75,width=6.45):
 fn=OUT/('figures/'+name+'.png')
 w,h=Image.open(fn).size
 a=D.add_paragraph();a.alignment=AL.CENTER;a.paragraph_format.line_spacing=1.
 picture=a.add_run().add_picture(str(fn),width=Inches(min(width,w/h*maxh)))
 picture._inline.docPr.set('descr',alt);picture._inline.docPr.set('title',alt[:70])
page('Supplementary Material 1')
t(TITLE,size=14,b=True)
t('Methods, supplementary tests and predictions for an idealized musculoskeletal reconstruction. Numerical values are rounded here. The data tables retain additional digits for reproducibility.')
sub('How to read the comparisons')
t('The mechanical question changes with the boundary condition. Prescribing a rotation asks how much energy the links store. Prescribing a torque asks how far the joints yield. Comparing two moving bodies asks who must supply positive work, with what contact forces and at what mass. A benefit in one calculation need not carry over to the next.')
tb(['Section','Question','Main result used'],[
 ['1–3','What is directly known?','Source, mass and projection audit'],
 ['4–6','How do adjacent supports interact?','Condensation and terminal constraints'],
 ['7–9','Can the line carry load?','Shortening, force, space and stress'],
 ['10–12','How is movement cost defined?','Pulse model, stride and contact forces'],
 ['13–14','How far can the result generalize?','Mass thresholds and movement search'],
 ['15–17','What was varied or held out?','Sensitivity, external tests and forecasts'],
 ['18–19','How can the work be checked?','Numerical audits and AI disclosure'],
 ['Figures 1–6','Which assumptions change the sign?','Six supplementary plates']
],[1.,2.65,2.83],(0,1,2),10.5)
sub('Conventions')
t('Low and high refer to a comparison of route heights. Thin and thick refer to published volumetric endpoints. The reference walking comparison combines a high elastic route with a particular intermediate mass distribution. A myological interpretation requires a separate argument. For clarity, AP means anteroposterior, EA denotes axial rigidity and EI denotes flexural rigidity.')
t('All figure numbers on the final six pages are supplementary. Bibliographic details follow the main paper. Supplementary Material 2 contains the source tables, model code, prediction records and result tables. Short file names below identify exact calculations in that archive.')
page('1   Evidence and scope')
sub('Independent anatomical observations')
t('Stovall and Langston (1950, pp. 709–715) describe a tall, incomplete dorsal spine of uncertain serial position. The preserved extent is approximately 300 mm. AP diameters near base and tip are 76 and 98 mm. The tip-to-base ratio of 1.289 motivates a widened-tip sensitivity run. Their description of a rough median feature and paired narrow grooves motivates testing bilateral contacts. Neither measurement identifies the cross-sectional area of a ligament.')
t('The cervical spine measurements for the historically numbered positions 4, 5, 6 and 9 are 214, 200, 242 and 291 mm. We transcribe gaps and incomplete dimensions explicitly in fossil_measurements.csv. Scaling 76 mm by the femoral length ratio 1277/1153 from Currie and Carpenter (2000, table 1) gives 84.17 mm. This transfers a single section by isometry across individuals. It does not measure the dorsal series of NCSM 14345.')
sub('Evidence boundaries')
tb(['Evidence','Permitted use','Missing observation'],[
 ['Published bone dimensions','Scale, plausible outline variants','Serial section, cortical distribution'],
 ['Digital hulls and tables','External envelope, mass and moment alternatives','Soft tissue boundaries in life'],
 ['Lateral reconstruction','Projected positions, slopes and AP spans','True orientation, thickness, entheses'],
 ['Extant ex vivo removal','Directional plausibility and failure cases','Scaled force or strain in the fossil'],
 ['This study’s post and link meshes','Conditional mechanics and numerical checks','Direct reconstruction of tissue identity']
],[1.85,2.40,2.23],(0,1,2),10.5)
sub('Priority and access')
t('Bates (2008, 2009) described three-dimensional musculoskeletal simulation and gait optimization in meeting abstracts. Bates et al. (2009) estimated mass properties. Dempsey et al. (2025) compared alternative envelopes. The contribution tested here is the interaction of height, shared compliance, terminal restraint and the cost of added mass. It is unsafe to claim priority for simulating the animal.')
note('Dryad 10.5061/dryad.09kf4g02 lists one PDF for the 2012 allosauroid study. Only the metadata were obtained. No dimensions, solver or model were taken from that attachment.')
page('2   From segment hulls to inertial bodies')
sub('Input bookkeeping')
t('The archive Theropods.zip supplies four OBJ files. Use (X, −Z, Y) in metres for deposited coordinates (X, Y, Z). Correct winding on each disconnected closed component, integrate separately and reflect paired limbs about the sagittal plane. In the thick file, Torso is the neck and Torso.001 the torso, as checked by position. The hand combines Wrist and MD. Label suffixes do not by themselves define serial joints.')
t('For the preferred isometric reconstruction use the source workbook s006, rows 2–12 of the hull table, expansion factors in columns L or M of the expansion sheet, a metatarsal factor of 1 and the mass check in row 79. The thin version substitutes neck, torso and tail and adds the separate dorsal segment from s004. Use the cached numerical values in the source. Densities are 800 kg m⁻³ for neck, 850 for torso and 1000 elsewhere.')
sub('Raw moment rule')
t('For an oriented triangle with vertices a, b and c relative to a chosen origin, let V = a · (b × c)/6 and s = a + b + c. For density ρ, its signed tetrahedron contributes the following mass, first moment and uncentered second moment.')
eqn('m = ρV,     p = m s/4,     Q = m (s sᵀ + a aᵀ + b bᵀ + c cᵀ)/20.')
t('Store [m, pᵀ] above [p, Q]. An affine change with homogeneous matrix H acts by congruence H (·) Hᵀ. Sum before centering. With Qc = Q − ppᵀ/m, central inertia is tr(Qc) I − Qc. Integrate an anterior cut by clipping triangle edges and taking the integration origin on the cut plane, where the cap contributes zero.')
z=data('endpoint_inertia').query('inflate==True').pivot(index='endpoint',columns='normalization',values='kg')
tb(['Body','Tabular (kg)','Mesh (kg)','Mesh less tabular (kg)'],[[nm,f'{z.loc[k,"published"]:.2f}',f'{z.loc[k,"mesh"]:.2f}',f'{z.loc[k,"mesh"]-z.loc[k,"published"]:+.2f}']for k,nm in [('sail','Thin'),('hump','Thick'),('allo','*Allosaurus*'),('rex','*Tyrannosaurus*')]],[1.55,1.45,1.40,2.08])
note('Inflate by √f transverse to x for axial segments and to z for limbs, where f is the volume expansion. Adjust offsets and masses to the table or keep the direct mesh solution. Overlap is additive.')
page('3   Two versions of the column')
t('The envelope model uses 451 longitudinal stations. Interpolate missing heights and apply a Gaussian standard deviation of 0.035 of the 3.07 m route. Specify joint-axis support points at 0.15 m intervals on the trunk and 0.14 m intervals on the neck. The seven vertical control ordinates are 213, 218, 191, 96, 6, −24 and −18 mm at trunk quarter points followed by the middle and end of the neck.')
t('The projected version uses the lateral image embedded in s002, supplementary figure S1C. In the 1584 × 1249 image crop rows 662–983. Select pixels with blue below 225 and red minus blue above 10. Calibrate horizontal scale from the 1546-pixel span and mesh length, giving 134.34 pixels per metre. Use two center symbols for the vertical datum. Their horizontal residuals are 7.2 and −1.9 mm. Top error against the hulls is 16.4 mm RMS.')
fig('source_overlay','Lateral reconstruction with 22 operational guides, tips, joint axes and approximate arch landmarks. Dempsey et al. (2025), modified.',2.02)
note('Lateral detail after Dempsey et al. (2025), supplementary figure S1C, CC BY 4.0. Added landmarks denote modeling choices. Selected interior trunk fits follow below.')
m=data('mount_sections')
tb(['Guide','Root x (m)','Root z (m)','Free (mm)','AP (mm)','Tilt (°)'],[[r.guide,f'{r.root_x_m:.3f}',f'{r.root_z_m:.3f}',f'{1000*r.free_m:.0f}',f'{1000*r.width_m:.0f}',f'{r.tilt_cranial_deg:+.2f}']for r in m.itertuples()],[.76,1.12,1.12,1.19,1.17,1.12],size=10)
note('The root is a projection proxy. Free is 90% of the apparent vertical span to the tip. AP is the median row width. Tilt measures cranial lean from vertical.')

page('4   Force sharing and a solvable reference')
sub('A compatibility argument')
t('Let q be the vector of gap rotations, D the signed projection of endpoint displacements u onto the link axes, and R the map from q to changes of length with supports rigid. Use force-conjugate coordinates for the contacts. If A has diagonal L/(EA), the material complementary energy of tensions t contains the term tᵀ A t/2. The same tensions do work on a compliant support with contact forces −Dᵀt. The combined compliance is S = A + D C Dᵀ.')
t('For any nonzero vector v, vᵀ S v > 0 when A is positive definite and C is positive semidefinite. Thus S is invertible even if the contact map loses rank. Solving S t = R q and taking virtual work gives K = Rᵀ S⁻¹ R. Its rank equals that of R. A low-rank path cannot constrain every rotation without other tissues.')
sub('Uniform chain')
t('With horizontal links, R = h I up to sign. Write B for the first-difference matrix on the N + 1 tips. Each column of B transmits both adjacent reactions to any shared support. Multiplication by B Bᵀ maps a vector v to twice its central value minus the two neighboring values with zero boundary values. A discrete sine vector gives the eigenvalue in equation 2. If each link had its own pair of supports the off-diagonal terms would vanish.')
t('Let a = L/(EA), c = λ/(3EI) and d = h − b. The derivative of h²/(a + c d³) has the sign of 2a − c(d³ + 3b d²). For b ≥ 0 the latter decreases strictly for d > 0, from 2a to negative values without bound. The unique critical point maximizes stiffness on this domain. It moves toward the base for a larger spatial index.')
sub('Why the cancellation matters')
t('For small index, neighboring tensions have similar magnitudes and directions. The difference loading an interior support can be small. Large index tends to increase that difference. A long lever then acts against a rapidly increasing compliance. Prestress, slack, finite rotations and a basal rotational spring alter the uniform construction. The calculation supplies a benchmark for a disordered model.')
note('See theory.py, network.py and uniform_theory.csv. Sine patterns in the disordered model are prescribed rotations. Frequencies require a separate inertia model.')
page('5   Three-dimensional support calculations')
sub('Central attachments')
t('For each post solve linear isotropic elasticity with all root translations fixed. The nominal AP dimension is 84.17 mm and width 40 mm. Use E = 9.8 GPa and Poisson’s ratio 0.30. Load by a unit resultant spread over the end surface. Recover its work-conjugate average motion. Interpolate the computed directional compliance in height. The quadratic hexahedral elements use 3 × 3 × 3 Gauss points. The tapered alternative increases AP width toward the tip.')
z=c('modal_network').query('region=="trunk" and equal_volume==False').set_index(['model','topology','mode'])
rows=[]
for key,tp,name in [('rigid','shared','Rigid support'),('horizontal','shared','Horizontal bending'),('shear','shared','Bending and shear'),('prism','shared','Solid prism'),('taper','shared','Widened tip'),('prism','independent','Separate solid supports')]:
 rows.append([name]+[f'{z.loc[(key,tp,i),"gain"]:.3f}' for i in (1,4,7,10,13)])
tb(['Path and support','k = 1','4','7','10','13'],rows,[2.38,.9,.8,.8,.8,.8])
note('High divided by low stored energy for the same imposed vector. The equality for patterns 1 and 13 with separate supports follows because their squared components coincide.')
sub('Opposing faces')
t('Integrate traction on the top fifth of each confronting AP face. Keep the full compliance matrix, including the displacement of the other patch on the same support. In the projected model fit a constant width from rows 10–70% down toward the assumed arch and a slope from the median of pairwise center slopes. Vary the mask, height and strip resolution. The opposite patches must clear one another along the link direction.')
t('For these arrays, matching total tensile volume scales the high area by the ratio of summed low to summed high lengths. A footprint cap instead limits the area that can be transmitted locally. Gross post volume is an external prism volume. Holding it fixed by changing transverse width has a different effect on EI from scaling both widths. Neither control matches cortical mass or internal structure.')
note('See solid.py, faces.py, silhouette.py and budget.py. The 405-design beam grid varies width (20, 40, 70 mm), nominal E (8, 14, 20 GPa), EA (50, 150, 540, 1200, 2400 kN), base fraction (0.15, 0.34, 0.50) and AP scale (0.75, 1, 1.25).')
page('6   Load control and the terminal reaction')
sub('Three ways to evaluate stiffness')
t('A pattern q tests qᵀKq relative to the low model. For an imposed torque p, let J = K + k₀ I and solve Jq = p. Elastic work under the ramped load is pᵀq/2. Its inverse, scaled by pᵀp/2, gives effective stiffness. If p differs between bodies, compare energies directly. The ratio under a common torque cannot in general be recovered by inverting a ratio under a prescribed pattern.')
t('For a square nonsingular R without background, t = R⁻ᵀ p is fixed by moment equilibrium. Substituting into pᵀ K⁻¹ p gives tᵀ A t plus the sum of per-post complementary contributions wᵀ Cpost w, where w is the local part of Dᵀt. Scaling one support compliance therefore changes this measure linearly. It is the lack of a balancing neighbor at the end that makes boundary restraint consequential here.')
sub('Adding a hypothetical pelvic connection')
t('Partition the first gap from the remaining nine. Fixing its angle retains the trailing principal block. Releasing it at zero torque gives the Schur complement of the first diagonal element. Loading it requires solving the enlarged system with its own increment. Only this final case changes the specified torque vector by adding a component.')
z=c('bridge').query('shift_m==0 and rule=="area" and k_Nm_rad==0 and sacral_multiplier==1 and load=="gravity"').set_index('condition')
tb(['New gap','Effective ratio','Peak rotation ratio'],[[nm,f'{z.loc[k,"force_gain"]:.3f}',f'{z.loc[k,"peak_rotation_ratio"]:.3f}']for k,nm in [('open','Free, zero moment'),('fixed','Angle prescribed at zero'),('extended','Mobile and loaded')]],[2.63,1.76,2.09])
note('Reference projection. Common low-body gravity direction, equal EA, unmodified terminal compliance. Peak rotation is the largest absolute component in each separate solution. Its ratio can exceed one even when stiffness rises.')
t('Repeat the mobile calculation with and without changes in mass. Along the interpolation from the thin to thick body the external moments are affine in the mixing weight. For fixed J the stored energy is a convex quadratic. The quoted parity is a crossing on the stated interpolation segment and is specific to the geometry, loading and material rule.')
page('7   Preload, slack and proportional support')
sub('Direct equilibrium')
t('A prescribed shortening ε sets free length L₀ = (1 − ε) Lref. In particular 3% shortening at fixed endpoints would give a strain of 3/97. The supports are allowed to move. Factor the contact compliance as C = B Bᵀ and use contact coordinates u = Bv. For current link length L(v, q), write [s]+ = max(s, 0). Minimize the following potential at fixed q.')
eqn('Π = vᵀv/2 + Σ EA [L(v, q) − L₀]+² / (2L₀).')
t('Use a Newton step with line search. The transverse part of link stiffness includes tension divided by current length. Condense the Hessian by eliminating v. Check the resulting moment gradient against differences at 10⁻⁵, 10⁻⁶ and 10⁻⁷ rad. This is a tangent about a held pose. An unbalanced animal would accelerate. A separate finite-rotation rod solution replaces the central post with bending cells and axial and shear compliance.')
sub('Inverse construction')
t('To carry fraction α of each positive gravity moment M, first solve contact equilibrium with T = αM/r using current arms r. Recover L₀ = L/(1 + T/EA). Increase α until shortening, clearance or a moment arm becomes limiting. Requiring L₀ ≤ Lref excludes slack in the undeformed reference geometry. Allowing a longer free length can still give tension in the displaced solution.')
z=c('restlength_inverse').query('name=="extended" and rule=="area" and multiplier==1 and body=="native" and cap==0.03')
rows=[['Low' if r.route=='low' else 'High','Allowed' if r.allow_slack else 'Excluded',f'{r.balanced_fraction*100:.2f}',str(r.negative_slopes),f'{r.rest_longer_mm:.3f}']for r in z.itertuples()]
tb(['Route','Initial slack','Share (%)','Negative slopes','Excess (mm)'],rows,[.74,1.37,1.23,1.69,1.45],(0,1))
note('Mobile extension with a 3% maximum shortening. Negative slopes count gaps requiring an initial increase in free length as load is introduced. Excess gives the largest length above the reference span at the limiting solution.')
t('The high route can have a greater stiffness under a perturbation and a lower capacity for a particular moment distribution. A uniform support fraction is only one load-sharing rule. The remaining gravity moment must be supplied by other tissues or by the external holding device.')
page('8   Inverse statics at the head and trunk')
sub('Load cases')
t('With x cranial, y left and z dorsal, gravity creates a positive pitch demand at cuts with an anterior center of mass. Include the head distally at every cut and forelimbs as complete units caudal to the shoulder attachment. Clip the remaining axial parts at each cut. Keep the tail in the pelvic remainder. Apply the following hypothetical forces at (4.60, 0, −0.52) m relative to the hip.')
tb(['Load','Forward (N)','Left (N)','Dorsal (N)','Other condition'],[
 ['Stand','0','0','0','Gravity alone'],['Pull','3000','0','−4000','Combined reaction'],['Reverse','−3000','0','−4000','Change in AP sign'],['Lateral','0','3000','−1000','Roll and yaw'],['Release','1000','0','3000','Reverse pitch test'],['Step','0','0','0','Inertial increment']
],[.91,1.21,1.,1.24,2.12],(0,4))
note('The step adds a linear acceleration of (0.70, 0.25, 1.80) m s⁻² and an angular acceleration of (0, 0.55, 0.15) rad s⁻². Forces are reactions acting on the body. The test is independent of the stride analysis.')
sub('Path rules')
t('The pitch moment is the y component of the summed moments of weight, imposed force and inertia. For each straight line with unit direction e and endpoint offset a from the joint use r = the y component of a × e. With passive pitch assistance Tp rp, let M′ = M − Tp rp. The active constraint is T r − Ta ra = M′. Set T or Ta to zero according to the sign of M′. The antagonist uses 55% of local mean basal height and acts ventrally.')
t('In this first screen, Tp = 0.03 EA by assumption. Taper the reference area by the square of mean basal height divided by 0.30 m, clipped between 0.14 and 1. The intermediate body uses 2500 mm² and the passive case 4500 mm² at full area. These assumed forces differ from relaxing the free lengths on flexible contacts in Section 7.')
t('Only the sagittal requirement is allocated to these actuators. Lateral, roll and yaw demands are retained separately. A compression proxy projects the tensile forces along the cranial axis and subtracts external axial force. It omits detailed articular surface normals.')
page('9   Active bending and spatial feasibility')
sub('Bending calculation')
t('For each support, sum the vector forces of both adjacent paths. For each attachment take the moment separately about the guide axis and the clamped root. The normal stress screen is |B|/Z + |Fz|/A, with Z = 0.70 w a²/6 and A = 0.70 w a for AP width a and transverse width w. This rectangular net section ignores torsional stress, buckling, defects, regional heterogeneity, fatigue and local concentrations.')
t('The flexible active test updates forces as attachments move. Continuation from zero load and a bending-cell refinement check track the local equilibrium branch. A multiplier of five at each terminal support represents ideal parallel sharing. The terminal stresses remain large. The packing calculation below uses its own idealization of the pelvic anchor.')
sub('Minimizing the largest compartment demand')
t('Let xᵢ ≥ 0 be litres of actuator assigned to an admissible path and compartment. For an effective fiber length ℓ in metres a litre supplies 0.300/ℓ kN. A path can span up to five consecutive gaps. Its length must meet both the 55% span and 25% strain requirements under simultaneous 3° rotation of crossed joints. The linear program minimizes f with torque balance Ux = M′ and compartment use Bx ≤ fV. A second solve minimizes volume at essentially fixed f.')
t('Four linear inequalities per tested support bound the sum of absolute bending and axial stress, with tenfold sharing at the pelvic endpoint. The skull reaction is excluded from this limit. The optional pelvic bin extends 0.60 m caudally from the first guide. A cost-free tendon can move force across the spanned compartments. No routing clearance, activation or antagonistic co-contraction cost is imposed.')
z=c('allocation').query('span==5 and pelvic==1 and allowable_MPa==100').pivot(index='profile',columns='load',values='minimax')
fmt=lambda x:'Infeasible' if not np.isfinite(x) else f'{100*x:.1f}%'
tb(['Body','Standing','Pull','Body','Standing','Pull'],[[nm,fmt(z.loc[k,'stand']),fmt(z.loc[k,'pull']),nm2,fmt(z.loc[k2,'stand']),fmt(z.loc[k2,'pull'])]for k,nm,k2,nm2 in [('short','Low','muscle','Muscle'),('sail','Thin','ligament','Passive'),('fat','Fat','mixed','Mixed')]],[.9,1.1,1.21,.96,1.10,1.21],(0,3))
note('Minimum peak occupancy, allowing five gaps and the pelvic bin, 100 MPa screen. Failure is specific to the given routes and bounds. Success is necessary for this allocation, insufficient for anatomical plausibility.')

page('10   Perturbation and axial twist')
sub('Balanced linear response')
t('Use three local rotations at each of 21 cuts. A unit rotation about a joint moves every distal mass point by the cross product of its axis with the lever to that point. Integrating the dot products of these velocity fields over their shared distal mass gives the coupled mass matrix. Add the local gravity Hessian to the material and background tangent. The static torque needed to hold the reference pose is kept constant.')
t('Scale 1.20 MN m rad⁻¹ by the square of mean adjacent basal height divided by 0.30 m, bounded between 0.15 and 2 times the nominal value. Roll and yaw receive 45% and 55% respectively. Solve the symmetric generalized eigenproblem and integrate each mode with damping ratio 0.08. Apply a half sine over 0.10 s at the muzzle and evaluate response at 1 ms intervals. The independently integrated DOP853 check covers the first 0.45 s.')
z=c('dynamic_response').query('match=="native" and baseline_scale==1').set_index('profile')
tb(['Body','First (Hz)','Vertical (mm)','Lateral (mm)','Max joint (°)'],[[nm]+[f'{z.loc[k,v]:.3f}'for v in ['first_hz','peak_vertical_mm','peak_lateral_mm','peak_joint_deg']] for k,nm in [('short','Low'),('sail','Thin'),('fat','Fat'),('muscle','Muscle'),('ligament','Passive'),('mixed','Mixed')]],[1.13,1.04,1.49,1.45,1.37])
note('Peak absolute displacement in two directions under a common force. Fat and muscle coincide because this calculation adds no active feedback for increased muscle volume. Positive local frequencies do not establish dynamic gait stability.')
sub('Spatial torque paths')
t('In a midline route both the lever and link direction lie in the sagittal plane. Their cross product has no roll component. For two bilateral paths per gap the material rank is at most two in three rotations. End twist stiffness is computed with a common coupling moment and the sum of the local rotations. Holding lateral rotations fixed imposes a further constraint. The supplementary bilateral test varies the background and checks independent meshes.')
page('11   Articulated walking and admissible force')
sub('Kinematics')
t('Each hindlimb contains thigh, shank, metatarsus and distal foot. Segment lengths to the metatarsophalangeal joint are 1.277, 1.030 and 0.439 m. Intersect hip and ankle spheres to place the knee in the cranial direction. Keep left and right stance schedules one half-cycle apart. Foot center spacing is 0.244 m and mean hip height 2.28 m. A quintic swing law 10s³ − 15s⁴ + 6s⁵ moves the foot forward, with lift proportional to sin⁴(πs).')
t('Fit common pelvic harmonics on 200 samples with regularized least squares on contact targets in the low and thick bodies. Coefficients are in gait_preset.json. Add the axial pattern twice per stride. Smooth and alternating patterns use sine indices 1 and 21. The neck-only pattern uses its first sine vector. The opposed version uses separate first sine vectors on the trunk and neck with neck multiplier −14/9. Normalize absolute weights to sum to one.')
sub('Force reconstruction')
t('Use periodic fourth-order differences and rigid-body linear and angular momentum balance. Determine the required center of pressure from the total ground wrench. At double support solve for the interval of left load fractions t placing the residual center in one common rectangle, after subtracting t times the left pad center and (1 − t) times the right. Each pad extends 0.105 m behind and 0.415 m ahead of its foot reference and 0.128 m either side.')
t('The reference fraction minimizes squared residual distance normalized by pad half-spans, clipped to the interval. Also use the midpoint, a cubic transfer across double support clipped to the interval, and two alternatives displaced 75% toward its front or rear extreme. Allocate force to pad corners by bilinear weights. Superpose a tangential yaw contribution perpendicular to the offset from the center of pressure and proportional to that offset. Check the friction cone at each loaded corner.')
t('The strict transition convention excludes both endpoints of each stance interval, so the foot changing state supplies zero reaction at the transition sample. A discontinuity between samples is allowed. Positive total normal force, reach, pad containment and cone tests are necessary conditions. They cannot establish that an animal could execute the trajectory.')
page('12   Work estimates and contact-force bounds')
sub('Passive torque and positive power')
t('The walking approximation updates geometric lengths and arms with joint rotations but holds the post compliance and link stiffness at reference values. Use the tapered high area from Section 8 and scale each low area to preserve volume of the corresponding link. With S from equation 1, solve the nonnegative quadratic problem for T with gradient S T − (L − 0.97 Lref). This reference-length law differs slightly from the free-length strain law of Section 7.')
t('Subtract passive action from the inverse-dynamics requirement. Sum positive parts of the resulting joint powers before integrating. Report high minus low in joules per 2.706 m stride. The net work of conservative passive paths is close to zero. They can still alter positive work by redistributing joint power over time.')
z=c('work_resolved_summary').query('n==4800 and split=="nearest"').set_index('match')
tb(['Mass rule','Pairs','Min (J)','Median (J)','Max (J)'],[[nm,str(int(z.loc[k,'count']))]+[f'{z.loc[k,v]:+.1f}'if np.isfinite(z.loc[k,v])else '—'for v in ['min','median','max']]for k,nm in [('native','Own distribution'),('fixed','Low total by scaling'),('trunk','Remove from torso'),('ballast','Ballast at hip'),('tail','Remove from tail')]],[2.21,.72,1.10,1.33,1.12])
note('Eligibility is paired within a rule. Removal from the tail leaves no admissible pair in this family. The different controls can have different inertias at the same total mass.')
sub('Extrema for matched weights')
t('At each instant mix the five complete force fields with weights on the simplex. The same weights may correspond to different forces in the two bodies. All corner positions are fixed by the motion. Convexity preserves admissibility. For the vectors of affine joint powers P and Q write f(P) for the sum of positive parts. On each fixed-sign region for P, f(P) − f(Q) is concave. Its minimum occurs at a vertex. Exchange P and Q to obtain the maximum.')
t('Enumerate the simplex corners and all feasible intersections. A support of m + 1 nonzero weights requires m independent zero-power rows. Check with linear programs using the signs of Q and epigraphs for f(P). Allowing weights to change independently at each sample makes the extrema additive through time. This bound pertains only to the five-field convex hull.')

page('13   How much added mass pays for itself?')
sub('A continuous counterfactual')
t('Keep the high elastic path while allowing the mass increment to range from zero to 405.74 kg. Let s vary from 0 to 1. Interpolate low to passive raw mass moments and pad-corner reaction forces with the same s. Use a common set of contact-rule weights in both bodies at each instant. This construction satisfies the force and moment constraints because the motion, application points and linear momentum maps are fixed. Corner-force cones remain convex.')
t('At fixed weights and motion, the difference in work D(s) is a sum of positive parts of affine functions, minus a constant. It is continuous and convex. A strictly negative D(0) and strictly positive D(1) imply exactly one crossing in (0, 1). The chord slope from zero to a root is positive, so any subsequent secant slope is positive. The extrema over weight sequences need not both be convex. Each sequence still has a single crossing and one-sided signs.')
t('Bracket the earliest and latest attainable crossings by maximizing and minimizing D at fixed mass. Supporting inequalities give independent outer bounds. Directly rebuilding mass properties and solving again for the reference foot split changed the threshold by at most 0.103 kg. The comparison is tied to interpolation of the specified distribution.')
z=c('work_parity').query('n==4800')
tb(['Admissible sequence','Smallest (kg)','Median (kg)','Largest (kg)'],[[nm,f'{z[k].min():.2f}',f'{z[k].median():.2f}',f'{z[k].max():.2f}']for k,nm in [('first_kg','Earliest crossing'),('reference_kg','Reference split'),('last_kg','Latest crossing')]],[2.14,1.49,1.38,1.47])
note('47 specified motions. Values are added mass above the low body. Worst outer gaps are 1.53 kg below the earliest and 1.91 kg above the latest across the sample.')
sub('A counterexample and a control')
t('With alternating motion at 4° and phase 0°, the optimized common sequence saved approximately 4.9 J at the mass increment of the thin layer distributed along the passive interpolation. Constraining the reference rule to contribute at least 2% removed that reversal. Interpolating toward the actual thin mass moments instead gave a largest attainable crossing of 228.30 kg. That is below the 289.69 kg of the modeled thin layer.')
page('14   Selection from nearby walking motions')
sub('Candidate generation')
t('Use two 13-dimensional scrambled Sobol sequences with seeds 61841597 (A) and 19381417 (B), each with 2048 rows. Reuse each candidate at all three speeds with stride length fixed. The first three coordinates select the four axial patterns uniformly, phase from 0° to 360° and amplitude from 0.4° to 4°. The fourth selects stance fraction 0.60, 0.62 or 0.64 with equal intervals.')
t('Vary lift from 120 to 240 mm, nominal hip height by ±80 mm, pad placement by ±80 mm and vertical oscillation from 18 to 56 mm. Pitch, roll and yaw vary by ±0.40°, ±0.25° and ±0.12°. Fore-aft and lateral oscillation vary by ±2 and ±5 mm. Apply these ranges about the fitted trajectory, leaving other harmonics unchanged.')
t('Screen at 400 samples, refine 4158 candidates at 2400 and audit all 8130 omissions for eligibility at 2400. Require ≥5 mm support margin, ≥20 mm reach reserve and friction ratio ≤0.60. Select finalists for evaluation at 4800 and 9600 samples. A subsequent audit of two rules used 183 selected pairs at up to 19,200 samples. The entire menu was not reoptimized at this resolution.')
z=c('movement_choice').query('n==2400 and guard and split=="nearest" and seed>0').sort_values(['speed','seed'],ascending=[True,False])
tb(['Speed','Set','Low','High','Both','Min pair (J)','Best each (J)'],[[f'{r.speed:.2f}','A' if r.seed==61841597 else 'B',r.low,r.high,r.common,f'{r.paired_min_J:.1f}',f'{r.own_delta_J:.1f}']for r in z.itertuples()],[.79,.55,.70,.71,.72,1.44,1.57],(0,1))
note('Speeds in m s⁻¹. Counts and differences at 2400 samples. Min pair holds motion fixed. Best each subtracts the low body’s minimum from the high body’s minimum, allowing different motions.')
t('The B result at 2.30 m s⁻¹ refines to +16.65 J. With gradual force transfer it becomes −450.71 J. Sample 1580 missed low-body admission by 0.0304 mm. Advancing the pad 0.1 mm changes the sign. Pooling both sets also changes this contrast to +1172.24 J. The separated minimum is sensitive to a threshold and to the available motions.')
page('15   Global sensitivity of the active screen')
t('For replicate r = 0,…,7 use seed 177502 + 127r. Split 131,072 points of a scrambled 32-dimensional Sobol design into matrices A and B. Replace column i of A by column i of B to obtain C. With pooled output variance V, estimate the total effect by mean[(f(A) − f(C))²]/(2V) and the first-order index by 1 − mean[(f(B) − f(C))²]/(2V). Average over the eight scrambles. All factors have independent uniform designs.')
d0=j('global_design')['independent_uniform_design']
factors=[
 ('capture','Fraction of extra height used',1),('gradient','Longitudinal gradient',1),('fill','Fraction toward thick endpoint',1),
 ('basal','Basal path fraction',1),('axis_shift_m','Axis displacement (mm)',1000),('head_scale','Head mass multiplier',1),
 ('ridge_factor','Thin layer mass multiplier',1),('down_N','Downward force (kN)',.001),('forward_N','Forward force (kN)',.001),
 ('up_accel','Vertical acceleration (m s⁻²)',1),('excursion_deg','Excursion (°)',1),('fiber_length_ratio','Fiber length / gap',1),
 ('strain','Allowable working strain',1),('root_offset','Root fraction of basal height',1),('base_AP_m','AP dimension (mm)',1000),('width_m','Transverse width (mm)',1000)]
assert len(factors)==len(d0)
z=c('sobol').pivot(index='factor',columns='metric',values='ST')
rows=[]
for k,nm,fac in factors:
 rows.append([nm]+[f'{v*fac:.4g}'.replace('-','−')for v in d0[k]]+[f'{z.loc[k,v]:.3f}'for v in ('force_ratio','muscle_ratio','joint_B_ratio','root_stress_MPa')])
tb(['Factor','Low','High','Force','Mass','Bend','Stress'],rows,[2.72,.63,.64,.61,.59,.61,.68],size=9.9)
note('Last four columns are total effects on peak force ratio, mass proxy ratio, joint-level bending ratio and high-body root stress. Small values may round to zero. See sobol.csv for between-scramble standard deviations.')
t('For normalized longitudinal station u from 0 to 1, multiply capture by 1 + gradient × (1 − 2u), capped at one. Vary the thin mass increment separately from the difference between thick and thin. The pilot and the expanded design differ in both ranges and active assumptions. Event fractions refer to the base points. The 18,874,368 evaluations include column swaps and are not independent animals.')

page('16   External comparisons and failures')
sub('B1   Refitting a volume rule')
t('Use the paired positive hull and skin volumes in Supplementary Code 3 of Macaulay et al. (2023). In each training group and segment take the arithmetic mean of skin volume divided by hull volume. Use the first 20 avian rows and ten named nonavian, noncrocodylian rows for training. Hold out the final 13 birds and seven crocodylians. The split by taxon tests extrapolation in known public data. It cannot validate the original expansion study independently.')
z=c('B1_summary').query('group=="pooled"')
tb(['Segment','Paired rows','Median APE','Bare hull APE','Worst APE'],[[r.segment,r.N,f'{r.median_APE:.1f}%',f'{r.bare_median_APE:.1f}%',f'{r.max_APE:.1f}%']for r in z.itertuples()],[1.15,1.20,1.37,1.48,1.28])
note('Absolute percentage error (APE) uses measured skin volume as denominator. The bare hull column is also a median. The torso meets both central targets. An ostrich neck and the head comparator show poor transfer.')
sub('B2   Epaxial removal')
t('Extract the 12 displayed line vectors of Molnar et al. (2015, fig. 6) by panel and color. Within each panel the axis scales cancel in the ratio of absolute slopes. Average 1 − subsequent/prior over animals. Ventral decline was 11.69% and 8.91%. Dorsal decline was −12.18% and −7.75%. Varying the plotted vector components by 0.20 point gives 8.95–11.64% for the mean ventral decline. The 10–35% target is fragile. The parallel aggregate table gives 11.70%.')
sub('B3 and B4   Reconstruction and excursion')
t('Bates et al. (2009, tables 4, 8) report 6177.04 kg and 0.322 m anterior to the hip. The thin estimate meets the 20% and 0.20 m tolerances. The thick estimate misses both. The whole-body pitch inertia is absent. The exploratory head–arms–trunk comparison cannot substitute for it.')
t('From Cobley et al. (2013), compare paired joint excursions before and after removing the elastic ligament. Seven of 12 ventral changes exceed 0.5°, below the predicted more than two thirds. Independent ±0.5° perturbations give six to eight. The number of contributing animals also changes. Range of motion alone cannot identify a stiffness.')
page('17   Forecast register')
t('Each local freeze holds a dated digest and the inputs or code then available. Outcomes were subsequently compared with its recorded conditions. The original decisions and later sensitivity tests are retained separately. Some conditions follow mathematically from the system definition and serve as controls.')
rows=[
 ['B1a,b','Torso median APE below 25% and below neck','Both met'],
 ['B2a–c','Positive ventral drop, greater than dorsal, 10–35%','Central values met. B2c fragile'],
 ['B3a–c','Thin mass, AP center and mass-specific pitch inertia','First two met. Third unavailable'],
 ['B4a–e','Ventral gain and dominance, prevalence, then two muscle removal directions','B4c failed. B4e sensitive to reading'],
 ['S1a,b','Force falls in >90% and joint-level peak rises in >60% of 8192 pilot draws','Both met. Broader designs differ'],
 ['F1,F2','Early reversal for bending, retained for solid and widened supports','All five met'],
 ['N1a–c','After settling, first >1.5, last <0.8, crossing by 7','All three met'],
 ['A1–3','Active peak ratio <0.65, larger internal moment, at least one stress excess per case','Met at both loads'],
 ['P1–3','Facing patches retain reversal but weaken smooth benefit','All three met'],
 ['G1–3','Projected fit retains reversal and crosses by 5','All three met'],
 ['J1–4','Crossing paths helps, elevation adds further twist stiffness, pitch reversal, rank limit','J2 failed. Ratio 0.99026'],
 ['W1–5','Matched mixtures cost more. Unmatched allow reversal. Both minima, path and mass checks','All five met'],
 ['R1–5','Tangent signs, partial balance, proportional upper bound and improvement with height','R5 failed. High needed initial slack'],
 ['M1–4','Reference thresholds, thin amount, twofold spread in ≥ half, thin distribution','M3 failed. Only 9/47'],
 ['K1–4','More slow candidates, higher paired work, typical-speed minima, cheaper slow optimum','K4 failed in both sets']
]
tb(['Record','Prediction or control','Outcome'],rows,[.85,3.66,1.97],(0,1,2),10.4)
note('Record numbers are prediction labels, independent of figure numbers. See history/01_predictions.md through 15_choice_sensitivity.md and freeze_v1 through freeze_v12. Later forecasts were informed by earlier experiments. The register is neither prospective public registration nor a multiple-testing correction.')
page('18   Numerical cross-checks')
t('All reported contrasts use double precision. Agreement is tested against algebra, alternative discretizations or independent computational paths. The checks below retain the units of the quantity compared. A small residual need not imply small modeling error.')
tb(['Test','Independent calculation','Largest discrepancy'],[
 ['Volume integration','Closed-shell library integration and signed tetrahedra','Checks below 10⁻⁶ per part'],
 ['Linear contact elimination','Direct assembly before condensation','3.83 × 10⁻¹³ relative norm'],
 ['Unit-load solid','Four quadratic tetrahedral comparison meshes vs. fine hexahedra','0.84% in directional compliance'],
 ['Projected reversal','Finest independent tetrahedra, nine patterns','0.0112% relative in ratios'],
 ['Finite-rotation rod','Energy and moment differences on six checks','2.57 × 10⁻⁷ and 5.68 × 10⁻¹⁰ relative'],
 ['Active deflections','Alternative solved equilibrium for selected cells','3.81 × 10⁻¹⁴ m at tips'],
 ['Crossed twist','Finest two element families on projected row','0.99026 vs. 0.99014'],
 ['Relaxed support','Tetrahedral and hexahedral force gains, finest comparison','7.56 × 10⁻⁵ relative'],
 ['Pulse','Adaptive time integration and modal response','2.63 × 10⁻¹⁰ m'],
 ['Force mixture','84 sign-cell and epigraph LP comparisons','2.05 × 10⁻¹¹ W'],
 ['Mass interpolation','Rebuild intermediate dynamics at selected fractions','6.36 × 10⁻⁸ J in work'],
 ['Motion selection','Reference finalists, 4800 vs. 9600 time samples','0.746 J paired difference']
],[1.54,2.83,2.11],(0,1,2),10.5)
note('Discrepancies are given to the displayed precision. The motion selection check concerns paired work, distinct from the change of a separately optimized minimum.')
t('For the static screen, compare 524,288 double-precision device outputs per metric to an eight-lane CPU implementation. Also compare 256 cases with a separate Python calculation and evaluate a single-precision kernel. Use the paired error tables in Supplementary Material 2. The mesh checks use convergence and independent elements. A biological parameter uncertainty is not substituted for a numerical error tolerance.')
page('19   Computational assistance and scope of review')
sub('Research input')
t('The following English translation preserves the scientific instructions in the original Chinese brief. Workstation paths, administrative permissions and format-only instructions are omitted. The original research instructions are transcribed in the computational archive.')
t('“Take *Acrocanthosaurus atokensis* as the subject. Explore the biomechanical function of its exceptionally elongated neural spines and dorsal soft tissues. Did the high back constitute a special mechanical support system? Could its potential benefits offset extra mass, inertia and locomotion costs? Do not assume the conclusion. Accept negative findings.”',i=True)
t('“Prioritize the literature and public data at 10.1111/brv.70026, 10.6084/m9.figshare.27283401, 10.1666/10004.1, 10.5061/dryad.09kf4g02 and 10.1371/journal.pone.0004532. Survey recent research and avoid repeating existing conclusions.”',i=True)
t('“Develop a parametric three-dimensional whole-body musculoskeletal model. Investigate a thin sail, adipose hump, developed dorsal muscle, ligament support and mixed configurations. Evaluate spinal bending and torsion, muscle leverage, head and neck support, pulling loads, dynamic stability, energy cost and structural safety. Compare reconstruction masses and equal-mass counterfactuals. Include *Allosaurus* and *Tyrannosaurus* as controls.”',i=True)
t('“Distinguish fossil measurements, published reconstructions and assumptions. After exploration freeze predictions and validate with held-out data. Where possible compare living animals, analytical solutions and independent solvers. Actively seek model flaws and counterexamples. Recompute after errors. Do not fabricate data, references or novelty.”',i=True)
sub('Use of the tool')
t('OpenAI Codex (GPT-6, 18 December 2026, China Standard Time) conducted searches, extracted data, developed methods, wrote and ran code, interpreted outputs, prepared illustrations and drafted text. Fossil measurements are transcribed from the literature. Model choices and inferred geometric parameters are documented separately. The replay does not require an AI service. An AI-generated voice is used only in a separate outreach video.')
t('This draft awaits accountable human examination of sources, equations, biological assumptions, permissions and declarations. There has been no independent experimental validation of the extinct animal’s mechanics. No authorship, endorsement or external deposit is attributed to the software provider.')
CAPS=[
 ('Free lengths and sustained support','A, Effective stiffness after relaxation in the projected nine-gap and extended ten-gap rows. B, Share of each gravity moment carried with uniform free shortening. C, Largest support fraction identical across all ten gaps, excluding or allowing initial slack. D, Sensitivity of the smallest local share to area, volume or attachment limits. A path can be stiff under a small perturbation while carrying little of the sustained demand.','restlength_tangents, restlength_uniform, restlength_gaps and restlength_inverse'),
 ('Bilateral attachments and twist','A, Opposing projected faces and two idealized pairings in dorsal view. B, End stiffness about the cranial axis with other rotations relaxed. C, Effect of common background stiffness and tensile budget on the crossed high-to-low ratio. D, Influence of lateral offset. At the reference setting, crossing the paths increases resistance over the same-side layout but elevation slightly reduces it.','bilateral_locations, bilateral_tangent and bilateral_independent'),
 ('Support deflection and loading','A, Longitudinal stress fields for two clamped solids under one unit of force. B, Mean displacement per unit force across free heights. C, Normal stress demand along the standing active configurations with flexible supports. The dashed level is an imposed screen. Changing post shape, section factor or end sharing changes this result.','solid_h27, solid_tet10, active_guides and active_equilibrium'),
 ('Route exchange and contact allocation','A, Change of axial route and inertia in separate substitutions on matched motions. B, Reference, five-rule and time-varying common-weight comparisons. C, Freedom to choose weights separately. Independent extreme differences span both signs, while comparing minima gives greater high-body work. D, A single cycle illustrates how differently allocated contact forces change limb power. Rankings in separate panels need not coincide.','force_mixtures, force_mixture_lp and force_mixture_trace'),
 ('Work-neutral mass increments','A, Work as mass moments change along the prescribed interpolation. B, Earliest, reference and latest attainable crossings in each of 47 motions. C, The same mass increment with different distributions. D, A small required contribution from the reference rule removes a narrow saving in the alternating example. A kilogram threshold cannot be transferred to a different mass distribution without recalculation.','work_parity, work_parity_curves, work_parity_audit and work_parity_thin'),
 ('Choices among candidate motions','A, Counts for each body and their intersection at three speeds. B, Comparisons on identical motions. C, Separately minimized work for two candidate sets and the pooled set at 2.30 m s⁻¹. D, Moving the pad forward changes eligibility near the imposed 5 mm margin. The apparent reversal is sensitive to submillimetric changes in a constructed test.','movement_menu, movement_choice, movement_choice_refine and movement_margin')
]
for i,(nm,s,files) in enumerate(CAPS,1):
 page(f'Supplementary Figure {i}   {nm}')
 fig(f'FigureS{i}_2col',s,5.95)
 t(s,5,4,11.5)
 note('Result tables in CSV format include '+files+'.')
assert len(info)==26
if __name__=='__main__':
 D.save(SUB/'SupplementaryMaterial1.docx')
 save_json(HIST/'supplement_structure.json',dict(headings=info,native_tables=len(D.tables),figures=len(D.inline_shapes)))
 print('Saved',len(info),'sections',len(D.tables),'tables and',len(D.inline_shapes),'figures')
