"""Create an archive-side inventory and dictionary. No file in results is changed."""
from paths import *
import csv,re,math
import numpy as np
import pandas as pd
from collections import Counter
D=OUT/'data/dictionary'
D.mkdir(exist_ok=True,parents=True)
maptext="""data/fossil_measurements.csv|literature transcription|Fossil dimensions transcribed by source page and published serial position
data/mount_landmarks.csv|marked observations|Manually set image windows and guide landmarks in the cropped projection
data/derived/endpoint_inertia.csv|geometry|Mass properties by source endpoint, volume normalization and inflation
data/derived/envelope_acro.csv|axis|Sampled trunk and neck envelope of Acrocanthosaurus
data/derived/envelope_allo.csv|axis|Sampled trunk and neck envelope of Allosaurus
data/derived/envelope_rex.csv|axis|Sampled trunk and neck envelope of Tyrannosaurus
data/derived/guide_nodes.csv|axis|Reference centers and basal and upper envelope heights by support
data/derived/mount_pixels.csv|silhouette|Measured foreground run in each selected image row
data/derived/mount_route.csv|mount|Lateral image landmarks calibrated against the deposited mesh
data/derived/mount_sections.csv|silhouette|Oblique section fits for ten selected interior outlines
data/derived/oriented_shells.csv|geometry|Shell orientation and independent checks of integrated raw moments
data/derived/outline_jobs.csv|silhouette|Geometry jobs for the projected elastic supports
data/derived/parts.csv|geometry|Integrated segment mass properties including reflected appendages
data/derived/source_reconstruction.csv|geometry|Reconstruction against published totals and centers of mass
data/derived/volume_audit.csv|geometry|Tabular against mesh volumes, factors, densities and centroid adjustments
results/active_equilibrium.csv|active|Active flexible equilibrium by load and rod subdivision
results/active_guides.csv|active|Active path forces and deflections at individual guides
results/alignment.csv|alignment|Change in pitch stiffness when opposing attachments are misaligned
results/alignment_crossings.csv|alignment|Loss of smooth-pattern advantage with one descending contact
results/alignment_modes.csv|alignment|All imposed patterns across attachment offsets
results/alignment_point.csv|alignment|Perturbation of one attachment station at a time
results/allocation.csv|allocation|Minimax muscle allocation under occupancy and optional stress constraints
results/allocation_choices.csv|allocation|Selected paths and compartments in the five-gap allocation
results/angle_thresholds.csv|motion|Break-even angular excursion of the active mass proxy
results/axial_sweep.csv|coupled|Axial motion screen under the initial path assumptions
results/B1_individual.csv|holdout|Held-out skin volume predictions by animal and segment
results/B1_summary.csv|holdout|Volume prediction errors by segment and transfer group
results/B2_declines.csv|holdout|Crocodile bending decrease after epaxial removal
results/B2_vector_lines.csv|holdout|Plotted line geometry in the source PDF for the crocodile comparison
results/B3_comparison.csv|holdout|Whole-body mass and center check plus a separate HAT comparison
results/B4_axes.csv|ostrich|Scale calibration of the ostrich excursion panels
results/B4_centres.csv|ostrich|Digitized dorsal and ventral limits in the ostrich removal series
results/B4_contrasts.csv|ostrich|Mean angular changes, counts and sensitivity to reading error
results/B4_joints.csv|ostrich|Paired changes at individual ostrich joints
results/bilateral_independent.csv|bilateral_tet|Independent tetrahedral check of end twist stiffness
results/bilateral_locations.csv|bilateral|Bilateral contact positions and kinematic length derivatives
results/bilateral_pitch.csv|bilateral|Imposed sagittal patterns with paired links
results/bilateral_reference.csv|bilateral|Consistency with the central projected model
results/bilateral_solids.csv|bilateral|Elasticity solver checks for bilateral patches
results/bilateral_tangent.csv|bilateral|Full rotation tangent, rank and end stiffness with bilateral contacts
results/bilateral_tet_audit.csv|bilateral_tet|Element counts and force checks for independent bilateral tetrahedra
results/bridge.csv|bridge|Pelvic extension under different loads and first-gap conditions
results/bridge_audit.csv|bridge|Solver diagnostics at the added pelvic support
results/bridge_geometry.csv|bridge|Connection geometry and directional clearance in the extended model
results/bridge_thresholds.csv|bridge|Boundary multiplier at parity for the pelvic extension
results/budget_sections.csv|budget|Gross post and link volumes and dimensions under material constraints
results/budget_solids.csv|budget|Directional solid compliances for altered section budgets
results/comparison.csv|mechanics|Body length and weight normalized comparison of taxa
results/controlled.csv|force_landscape|Imposed rotation against applied torque on the projected model
results/controlled_crossings.csv|force_landscape|Critical joint background stiffness for a change of ranking
results/controlled_curves.csv|force_landscape|Effective stiffness ratios over the rotational background range
results/controlled_vectors.csv|force_landscape|Local rotations for normalized torque directions
results/coupled.csv|coupled|Initial coupled stride calculations with profile-specific passive action
results/coupled_trace.csv|coupled|Time history of an initial coupled stride
results/cuts.csv|mechanics|External moments, moment arms and active demand by sagittal cut
results/density_sensitivity.csv|boundaries|Sensitivity of static results to the effective mass of the ridge
results/design_events.csv|global_scan|Fractions of base designs satisfying combinations of conditions
results/design_quantiles.csv|global_scan|Distribution quantiles of the static screening outputs
results/dynamic_response.csv|response|Pulse response metrics with fixed pelvis and scaled background
results/edge_breakpoints.csv|edge_work|Compliance contributions and threshold after stiffening a terminal
results/edge_curves.csv|edge_work|Terminal stiffness sweep and EA at equal performance
results/edge_shares.csv|edge_work|Fraction of force-controlled compliance by physical component
results/exact_excursion.csv|motion|Exact versus linearized length excursion in the muscle mass proxy
results/face_independent.csv|tetra_chain|Tetrahedral pitch check for opposing faces
results/face_links.csv|faces|Contact fractions, forces per area and geometric properties by link
results/face_loads.csv|faces|Force control with separate attachment faces
results/face_patterns.csv|faces|Imposed pattern results by face geometry and material rule
results/face_sensitivity.csv|faces|Pattern extremes, first crossing and footprint limits of facing patches
results/face_solid_audit.csv|faces|Equilibrium checks for the opposing-face quadratic solid
results/face_solver_audit.csv|tetra_chain|Independent tetrahedral solver diagnostics for opposing faces
results/feasibility.csv|inverse|Minimum stress cap allowing a feasible path allocation
results/field_displacements.csv|atlas_fields|Reconstructed nodal field diagnostics by support and shortening
results/field_energy.csv|atlas_fields|Solid and tensile energy accounting for reconstructed displacement fields
results/field_links.csv|atlas_fields|Load sharing by gap in the reconstructed equilibrium
results/force_control.csv|budget|Applied torque comparisons under matched section budgets
results/force_excursion.csv|inverse|Interaction of fill, stress and excursion on predicted muscle mass
results/force_mixture_lp.csv|continuous_work|Sign-cell extrema compared with epigraph linear programs
results/force_mixture_range.csv|continuous_work|Distribution of attainable work differences over matched strides
results/force_mixture_trace.csv|continuous_work|Selected contact-weight history and instantaneous limb power changes
results/force_mixtures.csv|continuous_work|Work extrema over the five contact fields and mass and route exchanges
results/gain_spectrum.csv|force_landscape|Generalized high against low incremental stiffness spectrum
results/gait.csv|gait|Common gait before prescribed axial motion, body work and contact screen
results/gait_convergence.csv|gait|Time-step refinement of the common gait model
results/gait_trace.csv|gait|Mass center, net ground forces and support history
results/geometry_challenge.csv|inverse|Static force and bending contrasts under alternative axis geometry
results/guide_loads.csv|mechanics|Guide forces and bending moments relative to two reference levels
results/hardware_benchmark.csv|global_scan|Repeated device kernel benchmark, excluding data transfer
results/hardware_error.csv|global_scan|Device and algorithm agreement for the static screening kernel
results/head_trace.csv|response|Head translation and mechanical energy during the prescribed pulse
results/host_patterns.csv|boundaries|Transfer of an imposed spine extension to comparison taxa by pattern
results/host_transfer.csv|boundaries|Summary of force and stiffness changes in the transfer experiment
results/incremental_curves.csv|acceleration|Stored energy ratio by added body fill under the same acceleration
results/incremental_profiles.csv|acceleration|Local rotation profiles under incremental acceleration
results/incremental_roots.csv|acceleration|Energy parity as a function of interpolated body mass
results/incremental_work.csv|acceleration|Strain energy and local responses to a common acceleration
results/inverse_lp.csv|inverse|Path allocation minimizing mass subject to a stress cap
results/inverse_path_shares.csv|inverse|Low and high path loads selected by the inverse program
results/inverse_work.csv|jointwork|Positive and net work from hindlimb inverse dynamics
results/inverse_work_convergence.csv|jointwork|Temporal convergence of limb work and power balance
results/long_links.csv|budget|Effect of distributing tensile material among longer spans
results/lower_limb_joints.csv|jointwork|Work and peak moments by limb joint
results/mass_scenarios.csv|axis|Mass, center and moments of inertia under each mass control
results/modal_network.csv|network|Tangent energy response by imposed pattern and support model
results/morphology.csv|boundaries|Sensitivity to segmentation, inflation and choice of envelope
results/mount_alternative.csv|mount|Comparison with the guide curve derived from the lateral image
results/mount_perturbations.csv|mount|Guide perturbations and sensitivity of active leverage
results/movement_best.csv|movement_search|Best attainable work with common and body-specific candidate sets
results/movement_choice.csv|movement_choice|Admissible counts and minima for alternative movement and contact rules
results/movement_choice_refine.csv|movement_choice|Selected post hoc motion pairs reevaluated at finer time steps
results/movement_finalists.csv|movement_search|Identities of reference motions selected for time refinement
results/movement_margin.csv|movement_margin|Sensitivity of the critical candidate to fore-aft foot displacement
results/movement_menu.csv|movement_search|Retained motion candidates reevaluated at 2400 samples
results/movement_ramp.csv|movement_choice|Gradual transfer sensitivity for the retained motion candidates
results/movement_refinement.csv|movement_search|Time refinement of reference movement finalists
results/movement_screen.csv|movement_search|Full first-pass motion screen, including excluded motions
results/movement_screen_summary.csv|movement_search|Initial candidate eligibility by speed and scramble
results/multiarticular.csv|motion|Active muscle mass for paths spanning several joints
results/natural_frequencies.csv|response|Frequencies of the fixed-pelvis chain and vertical modal contributions
results/network_ranges.csv|network|Sensitivity of the beam model on a five-factor grid
results/outline_audit.csv|silhouette|Solid solution checks for the projected row
results/outline_components.csv|edge_work|Individual compliance terms under applied torque
results/outline_energy_check.csv|edge_work|Direct inverse against complementarity decomposition of compliance
results/outline_gaps.csv|silhouette|Measured projection gap and link clearance
results/outline_independent.csv|outline_tet|Independent projected stiffness check with quadratic tetrahedra
results/outline_patterns.csv|silhouette|Imposed patterns for projected supports and distributed strips
results/outline_sensitivity.csv|silhouette|Geometry, strip resolution and material sensitivity of projected supports
results/outline_solver_audit.csv|outline_tet|Energy, equilibrium and agreement of the projected tetrahedral solver
results/pose.csv|gait|Periodic hip, limb and foot coordinates and pelvic orientation matrix
results/preload_sweep.csv|coupled|Initial passive force sensitivity of the coupled stride
results/pretension_threshold.csv|competition|Stress and positive work contrasts by pretension and end sharing
results/response_surface.csv|inverse|Response surface of peak active force, bending and inertia
results/restlength_gaps.csv|restlength|Relaxed geometry, moment and gravity share by attachment gap
results/restlength_independent.csv|rest_tet|Independent tetrahedral check of settled support and inverse slack
results/restlength_inverse.csv|restlength|Inversion of free lengths under equal fractional moment support
results/restlength_tangents.csv|restlength|Effective and imposed tangents after static tension equilibration
results/restlength_uniform.csv|restlength|Tension-only equilibrium after prescribed free shortening
results/rod_checks.csv|elastica|Relaxed tangent against finite differences and independent minimization
results/rod_equilibria.csv|elastica|Equilibrated bending rods under shortening and subdivision
results/rod_neutral.csv|elastica|Rest and displaced rod tips plus holding moments
results/rod_patterns.csv|elastica|Imposed rotation ratios after nonlinear rod equilibrium
results/rod_secants.csv|elastica|Finite directional rotations across slack and taut states
results/S1_by_load.csv|holdout|Held-back design outcomes by downward mouth force bin
results/S1_outcomes.csv|holdout|Frozen pilot inputs and predicted events by trial
results/sharing.csv|budget|Shared compliance interpolation for section controls
results/sharing_threshold.csv|budget|Minimum shared compliance for a smooth advantage
results/sobol.csv|global_scan|First and total variance indices averaged across scrambles
results/sobol_all.csv|global_scan|Variance indices per scramble and input
results/solid_h27.csv|solid|Unit-load compliance of quadratic hexahedral solids
results/solid_tet10.csv|solid|Independent quadratic tetrahedral checks of unit-load compliance
results/space_budget.csv|packing|Local muscle space and torque integral per joint interval
results/space_summary.csv|packing|Summary of local spatial capacity and its upper limits
results/statics.csv|mechanics|Peak demands in the sagittal static model by load and body
results/thresholds.csv|inverse|Minimum active height capture needed for a force benefit
results/torsion.csv|response|Effective torsion and end stiffness under different path configurations
results/uncertainty_examples.csv|global_scan|Examples from the independent uniform static design
results/uniform_theory.csv|theory|Uniform-chain stationary point and algebraic solution check
results/unilateral.csv|network|Tension-only status under positive and negative pattern amplitudes
results/vertical_boundary.csv|force_landscape|Critical application position of an external vertical load
results/vertical_field.csv|force_landscape|Effect of the position of a vertical force on effective stiffness
results/width_needed.csv|boundaries|Equivalent widths or parallel roots required at a chosen stress cap
results/work_competition.csv|competition|Matched passive material comparison before final contact treatment
results/work_distribution.csv|parity_thin|Adversarial policy floor for two spatial distributions of added mass
results/work_parity.csv|parity|Mass at equal positive work along the passive mass distribution
results/work_parity_audit.csv|parity_check|Independent assembly and force checks near estimated parity
results/work_parity_curves.csv|parity|Work differences along the continuous mass interpolation
results/work_parity_thin.csv|parity_thin|Mass parity for the thin layer’s own spatial distribution
results/work_refinement.csv|competition|Temporal checks on the initial equal-volume work comparison
results/work_resolved.csv|contacts|Strict contact and resolved work for each paired stride
results/work_resolved_convergence.csv|contacts|Eligibility changes and work error on doubling resolution
results/work_resolved_summary.csv|contacts|Paired stride work statistics under the strict contact treatment
results/work_robust_summary.csv|robust_work|Earlier contact variant summarized over eligible strides
results/work_robustness.csv|robust_work|Earlier contact variant with alternative corner-force allocation
results/work_trace.csv|jointwork|Lower-limb joint power and moment histories of the reference gait"""
def producer(q):return 'src/'+q+'.py' if ' ' not in q else q
def role(i):
 if i==0:return 'published measurements'
 if i==1:return 'interpreted landmarks'
 if i in (7,8,9,25,26,27,28,29,30,31,32,33):return 'literature-based calibration or challenge'
 if i in (24,52,53,128,129,160,166,170,171):return 'earlier or alternative contact / preload model'
 if i in (141,142):return 'synthetic holdout'
 if i in (86,87):return 'device diagnostic'
 if i in (10,13,14,34,37,38,40,42,46,63,68,69,71,72,76,82,98,119,121,123,126,132,136,147,148,155,163,168):return 'numerical check'
 if i in (108,110,112,113,114):return 'movement search and follow-up audit'
 if i<15:return 'reconstructed geometry'
 return 'model calculation'
codes={k:v for k,v in [x.split('=',1) for x in """
profile=Body assignment. short is low, sail thin, fat and muscle thick, ligament passive and mixed intermediate
match=Mass intervention. native retains own moments, fixed rescales to low, ballast adds at hip, trunk or tail removes mass regionally
guide=Support index in the specified discrete chain
cut=Joint cut index, caudal to cranial
route=Low or elevated path in the stated geometry
rule=Constitutive, material or control convention varied in this table
pattern=Imposed rotation family or sine index. Check table and model region
amp=Sum of absolute joint amplitudes in a prescribed wave
amp_deg=Amplitude of a prescribed perturbation
mode=Sine index, frequency rank or model variant as identified by the table
arm_m=Signed effective joint lever perpendicular to the tensile path
phase=Axial phase offset from the common reference motion
u=Fraction of one stride measured from cycle origin
gain=High divided by low quadratic response under the stated condition
force_gain=High divided by low effective stiffness for the same applied torque direction
load=Prescribed loading direction or external force case
body=Inertial body assigned to this calculation
matching=Mass intervention. native retains own moments, fixed rescales to low, ballast adds at hip, trunk or tail removes mass regionally
split=Force allocation at double support. nearest is the reference, middle the midpoint, ramp gradual transfer, front and back favor an interval end
region=Anatomical or mechanical region specified by the analysis
seed=Random generator or scramble seed. In movement_choice zero denotes pooled candidate sets
seed_index=Independent replicate
scheme=Material matching rule
fill=Position along the thin to thick interpolation, with zero at thin
capture=Fraction of excess height used by the active path
engage=Fraction of additional height recruited by the high path
gradient=Linear variation of height recruitment along the axial series
pre=Fractional shortening of unloaded links relative to geometric spans
base2=Power of two giving the number of base rows within a scramble
S1=Jansen first-order variance index
ST=Jansen total effect index
S1_sd=Standard deviation of first-order estimates across scrambles
ST_sd=Standard deviation of total-effect estimates across scrambles
ntrain=Training count after excluding missing or nonpositive pairs
sample=Row identifier in a specified motion scramble or test set
replicate=Zero-based independent scramble
common=Commonly eligible motions, either flag or count by table
paired_J=Total positive joint work of high minus low for this same motion
own_delta_J=Minimum high work minus minimum low work with separate admissible sets
shared_delta_J=Minimum high work minus minimum low work over the common admissible set
common_delta_J=Difference between separately minimized work values restricted to common motions
terminal_stiffness=Multiplier of terminal support stiffness
sacral_multiplier=Factor applied at the hypothetical pelvic support. Check rigid for the infinite limit
inside_fraction=Proportion of stride samples with center of pressure in the support region
min_ZMP_slack_m=Smallest signed distance from the center of pressure to the support boundary
duty=Proportion of the gait cycle in stance for each foot
phase_deg=Axial phase offset from the common reference motion
mu=Required friction coefficient
hipheight=Mean height of the hip in the kinematic trajectory
side_a=Amplitude of the primary lateral hip wave
fore_a=Amplitude of the primary fore-aft hip wave
bob=Primary vertical oscillation amplitude
lift=Swing lift amplitude
pad_x=Fore-aft stance offset relative to the translating hip reference
speed=Forward velocity
period=Duration of one full stride
mechanical_COT=Positive whole-body mechanical work divided by weight times stride length
joint_COT=Summed positive joint work divided by weight times stride length
separate_COT=Separate positive segment work divided by weight times stride length
active_total_J=Leg work plus positive axial work after subtracting passive action
work_ratio=High to low incremental elastic strain energy under prescribed acceleration
ratio=High divided by low value under the specified matched calculation
kg=Total assigned mass of the listed body or component
kg_side=Estimated mass before any mirror copy
Iroll=Central moment of inertia about cranial axis
Ipitch=Central moment of inertia about transverse axis
Iyaw=Central moment of inertia about dorsal axis
Ixz=Central inertia tensor off-diagonal xz entry
GA_m=Shoulder to hip scale
root_Nm=Total pitch demand at the most caudal modeled cut
neck_Nm=Pitch demand at the neck base
n_higher=Generalized stiffness eigenvalues above one
k_Nm_rad=Background stiffness added to each rotation
first_hz=First natural frequency of the balanced fixed-pelvis model
interior_reserve=Stress decision level divided by peak interior stress
taper=Tip AP width relative to the root AP width
AP_m=Anteroposterior dimension of the rectangular support
base=Root station as a fraction of basal height
preload_N=Prescribed initial link tension
link_fraction=Fraction of complementary energy in tensile material
coefficient=Selected scale factor
mass_low_route_J=Work change due to mass substitution at fixed low route
mass_high_route_J=Work change due to mass substitution at fixed high route
route_low_body_J=Work change due to raising the route at fixed low inertia
route_high_body_J=Work change due to raising the route at fixed high inertia
both_best_J=High minus low work after separately minimizing over time-dependent contact mixtures
common_min_J=Minimum high minus low work for a time-varying sequence of common weights
common_max_J=Maximum high minus low work for a time-varying sequence of common weights
independent_min_J=Minimum high minus low work when contact weights may differ by body
independent_max_J=Maximum high minus low work when contact weights may differ by body
reference_kg=Additional mass at equal work under reference contact sharing
first_kg=Earliest attainable mass crossing over time-varying common mixtures
last_kg=Latest attainable mass crossing over time-varying common mixtures
thin_amount_J=Work difference at thin layer mass along the passive interpolation
thin_body_J=Work difference at actual thin-body mass moments with the elevated path
mandatory_share=Minimum coefficient on the reference contact force field
spread=Latest attainable added mass divided by earliest attainable added mass
allow_slack=Whether the free link may exceed its reference length
balanced_fraction=Maximum common share of gravity moment that can be offset
caudal_share=Gravity moment fraction supported by the caudal link
preload_factor=Scale on the prescribed assembly tension
minimax=Smallest maximum compartment occupancy in the volume program
compartment=Volume bin receiving muscle. Minus one denotes pelvic extension
origin=Caudal support of an active path
insertion=Cranial support of an active path
fibre_ratio=Minimum fiber length divided by projected covered span
stress_feasible=Whether the linear program satisfies the included mechanical constraints
required_muscle_kg=Minimum active mass proxy summed across modeled joints
factor=Predictor or variable under study
head_scale=Head weight multiplier, applied to both bodies
axis_shift_m=Joint-axis vertical displacement with envelope held fixed
ridge_factor=Thin dorsal component mass multiplier independent of fill
root_offset=Clamp height as a fraction of basal height
joint_B_ratio=High divided by low peak bending moment about the guide axis
muscle_ratio=High divided by low required active mass proxy
force_ratio=High divided by low peak extensor force
threshold_mismatches=Number of comparisons on opposite sides of a decision threshold
n_crossings=Number of roots of the stated parity condition on the tested range
level=Index of spatial refinement
node_N=Maximum reported nodal equilibrium discrepancy
high=Whether the elevated route is selected
rigid=Rigid support limit enabled
first=Stiffness gain on the first imposed pattern
last=Stiffness gain on the last imposed pattern
support=Mechanical support index in the ten-gap extension
neutral_holding_Nm=External balancing torque at the held reference pose
max_relative=Largest relative difference against the comparison solution
norm_vs_H27=Relative matrix error against hexahedral reference
px_per_deg=Pixels per degree on the plotted excursion scale
""".strip().splitlines()]}


units={}
def dims(u,words):
 for k in words.split():units[k]=u
dims('m','x y z source_x source_z mesh_x mesh_z error_x error_z recalc_x recalc_z hip_x hip_z hip_y h0 h_obs mesh_top z_tip z_arch_proxy mount_minus_mesh com_x com_y com_z zmp_x zmp_y com_x_mean com_z_mean L a h from_x from_y from_z to_x to_y to_z rx ry rz width min_low x_base z_base x_rest z_rest x_deformed z_deformed low_mean_x low_mean_z high_mean_x high_mean_z hipheight pad_x bob side_a fore_a lift margin ZMP_margin active_z passive_z bates_whole_hip_x bates_whole_hip_z pred_x pred_z')
dims('N','Fx Fy Fz L_Fz R_Fz')
dims('kg m²','Iroll Ipitch Iyaw Ixz Iroll_hip Ipitch_hip Iyaw_hip bates_hat_pitch pred_hat_pitch')
dims('kg','kg kg_side kg_low kg_high')
dims('kg m⁻³','density')
dims('degrees','pitch roll yaw amp phase angle low_mean_abs_angle low_max_abs_angle high_mean_abs_angle high_max_abs_angle dV_min dV_max')
dims('s','period')
dims('m s⁻¹','speed')
dims('m s⁻²','up_accel')
dims('px','left right tip_y tip_x_auto window_left window_right tip_x_visual centrum_y approx_arch_y foreground')
dims('px m⁻¹','scale_px_m')
dims('px degree⁻¹','px_per_deg')
dims('N m rad⁻¹','k_low k_high k_joint K_joint min_stiffness largest_eig smallest_eig material_roll_trace twist_low twist_high twist_block_yaw_low twist_block_yaw_high pitch_low pitch_high yaw_low yaw_high k_high_Nm_rad k_low_Nm_rad analytic torque_fd energy_fd secant tangent')
dims('rad (N m)⁻¹','compliance low_compliance high_compliance solid_component delta_soft_1_Nm delta_caudal delta_inner delta_cranial')
dims('m N⁻¹','cx cy cz cross cb ct cz_bar elastic_self_m_N largest_neighbor_m_N vertical_receptance')
dims('N','EA_low_total EA_high_total')
dims('Hz','hz')
dims('J','energy kinetic')
dims('%','median_APE median_PE max_APE bare_median_APE')
dims('L','litres dorsal_litres required_litres')
dims('N m','yaw_ground')
dims('N m rad⁻¹','max_k')
dims('m³','signed_m3_before')
dims('rad² s⁻²','min_eig_dynamic')
dims('N m (rad)⁻¹','min_eig_post')
dims('mm','rest_longer_mm')
dims('dimensionless','pitchI_ML2 material_rule_ratio active_peak_W peak_low_BW peak_high_BW dispersion')
suffix={
'mm_per_kN':'mm kN⁻¹','N_per_rad':'N rad⁻¹','rad_per_Nm':'rad (N m)⁻¹','N_per_Nm':'N (N m)⁻¹','Nm_rad':'N m rad⁻¹',
'kgm':'kg m','mps2':'m s⁻²','m_s':'m s⁻¹','deg':'degrees','kg':'kg','pt':'PDF pt','px':'px','MPa':'MPa','GPa':'GPa',
'kNm':'kN m','Nm':'N m','Ns':'N s','kN':'kN','mm2':'mm²','mm':'mm','m3':'m³','pct':'%','hz':'Hz','W':'W','J':'J',
'N':'N','L':'L','s':'s','m':'m'}
spunit={}
def special(ix,keys,u):
 for k in keys.split():
  for i in ix:spunit[i,k]=u
special([3,4,5],'low_raw low high_raw high','m')
special([7],'y width','px')
special([11],'a h','m')
special([17,18,19],'first_root signed_drop tested_until','fraction or mm per scale column')
special([20],'drop','fraction')
special([35],'L rx ry rz','m')
special([46,68],'ap height','m')
special([47],'mass','kg')
special([51],'unit_torque','normalized direction')
special([58],'min_eig','rad² s⁻²')
special([76],'cell lp error','W')
special([77,169,170],'min median max','J')
special([81,82],'free_yaw_Nm_max','N m')
special([83],'yaw','N m')
special([91,92,93,94],'k','N m rad⁻¹')
special([91,92,93,94],'dx','m')
special([92,94],'mass','label')
special([57],'p01 p05 median p95 p99','metric-dependent')
special([87],'max_abs median_abs rms','metric-dependent')
special([120],'equivalent_unit_tension','N (N m)⁻¹')
special([120],'soft_component_times_EA','m⁻¹')
special([121],'solver decomposition','rad (N m)⁻¹')
special([127],'phase','cycle fraction')
special([132],'min_eig','N m rad⁻¹')
special([139],'low high','N m rad⁻¹')
special([141],'Fz_N','N, load interval')
special([156],'tangent secant','N m rad⁻¹')
special([167,171],'low_minFz_N high_minFz_N','N')
special([168],'paired common','count')
special([47],'active_peak_W','body weights')
special([33,32,31],'n before_n after_n','animals')
special([61],'compliance','rad (N m)⁻¹')
special([59],'delta_soft_1_Nm','rad (N m)⁻¹')
special([83,172],'stance_L stance_R','boolean')
special([69],'factors_nnz','count')
special([89,90],'extension artificial_extension','label')
special([26,56,82,87,97,98],'N','count')
special([109,106,107,115],'low high common paired','count')
special([108,110,111,112,113,114],'common','boolean')
special([33,32],'joints','count')
special([86,99,104],'N','count')
special([91,92,93,94],'span','label')
special([147,148,46],'taper','ratio')
special([156],'mode','pattern index')
special([129,160,166],'high_tip_motion','relative to free post height')
specific={}
def define(ix,c,txt):
 for i in ix:specific[i,c]=txt
for k in ['first','last']:
 define([17,20,67,118,125],k,'High to low stiffness ratio on the '+k+' imposed pattern')
define([93],'first','First mixing weight with equal strain energy')
define([139],'high','High-route tangent along the prescribed pattern')
define([139],'low','Low-route tangent along the prescribed pattern')
define([3,4,5],'high','Smoothed upper elevation in the specified taxon')
define([3,4,5],'low','Smoothed basal elevation in the specified taxon')
define([1,7],'guide','Indexed guide in the calibrated lateral image')
define([7],'y','Row from upper edge of the cropped image')
define([11],'a','Projected AP depth of the prism')
define([11],'h','Vertical height of the free post')
define([12],'x','Segment centroid, positive toward the head')
define([25],'factor','Training group mean skin to hull volume ratio')
define([28],'mode','Direction of tested bending')
define([34,35,36,39,40],'mode','Central, parallel or crossed topology')
define([47],'active_peak_W','Peak active tension divided by total body weight')
define([47],'mass','Total reconstructed mass')
define([51],'unit_torque','Component of the normalized joint torque vector')
define([58],'min_eig','Minimum squared angular frequency. Positive indicates local linear stability')
define([64],'next_coupling','Normalized coupling with the next link')
define([68],'height','Free height of the analyzed post')
define([76],'cell','Optimized instantaneous power contrast from sign-cell enumeration')
define([76],'lp','Optimized instantaneous power contrast from a separate epigraph program')
define([83],'yaw','Free yaw moment of the ground wrench')
define([86],'mode','Computing backend and arithmetic precision')
define([87],'pair','Order of the two numerical implementations under comparison')
define([91,92,93,94],'k','Common joint background rotational stiffness')
define([91,92,93,94],'dx','Longitudinal offset of the hypothetical pelvic post')
define([91,92,93,94],'span','Joint and load boundary convention')
define([106,107,109,115],'high','Number of candidates available to the high body')
define([106,107,109,115],'low','Number of candidates available to the low body')
define([117],'mode','One-based frequency rank')
define([117],'key','Body assignment in the dynamics model')
define([118],'min_eig','Smallest generalized high to low stiffness eigenvalue')
define([120],'post','Position of compliance contribution in the projected chain')
define([127],'phase','Fraction of the gait cycle')
define([141],'Fz_N','Binned downward force magnitude')
define([142],'joint','Both frozen force and bending events occur')
define([145,146],'factor','Input to which the variance index refers')
define([153],'height','High or low tensile route')
define([155],'k','Sine pattern index in the uniform chain')
define([155],'n','Number of links in the uniform chain')
define([155],'err','Difference from direct matrix solution of the ideal chain')
define([157],'n_cranial','Number of crossings on the cranial test interval')
for i in (79,106,107,108,109,110,111,112,113,114,115,129,160,161,162,163,165,166,167,169,170,171):
 specific[i,'n']='Number of uniformly spaced samples in a full stride'
for k,msg in {'S1':'First-order variance effect','ST':'Total variance effect'}.items():
 for v in ('','_sd'):specific[145,k+v]=msg+(' across-scramble standard deviation' if v else ', mean across scrambles')
special([9],'tip_pixel_y base_pixel_y root_pixel_x','px')
special([9],'blue colour','channel level')
special([22],'compartment','index')
special([35,64,65,66,67],'high','flag')
special([36],'low high','N m rad⁻¹')
special([36,37],'mode','label')
special([41,48,50,134],'low_peak high_peak','gap index')
special([64,65,66,67],'caudal_patch cranial_patch crossing','index')
special([93],'kg_at_first','kg')
special([97,98],'mass','kg')
special([155],'k','index')
special([150],'pass_upper_screen total_cuts feasible_cuts','count')
special([137],'grad_norm','mixed gradient norm')
special([59],'delta_caudal delta_inner delta_cranial','rad (N m)⁻¹')
special([131],'shortening_slope','ratio')
special([69,77,79,106,107,109,115,132,136,140,150,156,168],'negative free_dofs extra_vertices high_only low_only candidates paired_more common_low_id common_high_id own_low_id own_high_id own_low_sample own_low_seed own_high_sample own_high_seed shared_low_sample shared_low_seed shared_high_sample shared_high_seed p2_dof lbfgs_iterations engaged flips','count or index')
special([17,20],'low_link_fraction high_link_fraction','fraction')
for pfix in ('low','high'):
 define([36],pfix,'Pitch stiffness on specified pattern for '+pfix+' route')
 define([41,48,50,134],pfix+'_peak','One-based index of largest absolute rotation for '+pfix+' route')
 define([108,110,111,112,113,114],pfix+'_admit','Meets guarded contact and reach conditions at this resolution for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_raw_ok','Meets unguarded contact and reach conditions at this resolution for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_balance','Relative power balance residual for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_margin_m','Smallest signed support margin for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_reach_m','Smallest excess reach to either limb length limit for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_mu','Peak required friction coefficient over loaded pad corners for '+pfix+' body')
 define([108,110,111,112,113,114],pfix+'_total_J','Sum of positive active axial and hindlimb joint work for '+pfix+' body')
for k,v in {'pT':'Fraction with a lower peak force', 'pB':'Fraction with a larger peak guide moment','pJoint':'Fraction with both specified events'}.items():define([141],k,v)
define([9],'blue','Upper blue-channel cutoff for recognizing a projected outline pixel')
define([9],'colour','Lower red minus blue threshold for recognizing outline pixels')
define([117],'vertical_receptance','Contribution to muzzle vertical displacement per unit force')
define([39],'twist_relative_to_background','End stiffness of the high route relative to the same distributed background alone')
define([69],'norm_vs_H27','Relative error with respect to the quadratic hexahedral support')
define([93],'kg_at_first','Body mass at the first energy-parity root within the interpolation')
define([139],'ratio','Energy ratio of high to low preloaded rod solutions for an imposed pattern')
define([142],'T_ratio','High divided by low peak extensor force')
define([142],'B_ratio','High divided by low interior bending moment at the joint axis')
define([150],'pass_upper_screen','Number of cuts that pass the local lever upper bound')
define([161],'attained_J','Smallest high minus low positive work over the permitted contact mixtures')
define([162],'thin_amount_min_J','Optimized work difference at the thin mass increment along the passive distribution')
define([162],'thin_amount_bound_J','Supporting lower bound on the preceding common-weight minimum')
def unit(i,k,dtype):
 if (i,k) in spunit:return spunit[i,k]
 if dtype=='boolean':return 'boolean'
 if dtype=='text':return 'label'
 if k in units:return units[k]
 if i==127 and k.endswith(('_x','_y','_z')):return 'm'
 if i==127 and k.startswith('R'):return 'direction cosine'
 if k in ['N','n','nx','ny','nz','nd','nc','ndof','dof','dofs','nnz','rows','count','iterations','cells','newton_iterations','eligible','strips','faces','components','ntrain','excluded','nodes','elements','copies','job','entries','repetition','guide','gap','post','cut','index','level','seed','replicate','joint','link','sample','terminal','spans','span','mode','pattern','unknowns','side','origin','insertion','frames','harmonic','anchors','constraints','row','printed_page','serial_as_published','stage','panel','op'] or k.startswith(('n_','count_','rank_')):return 'count or index'
 for su,un in suffix.items():
  if k.endswith('_'+su):return un
 return 'dimensionless'
def meaning(i,k,dtype):
 if (i,k) in specific:return specific[i,k]
 if k in codes:return codes[k]
 if i==127 and k.startswith('R'):return 'Pelvis orientation matrix row '+k[1]+' column '+k[2]+' in the world frame'
 if k.startswith(('fd_M_','fd_K_')):return 'Relative check of '+('moment' if k[3]=='M' else 'tangent')+' using a central difference step of '+k[5:]+' rad'
 if k in ['x','y','z']:return {'x':'Cranial','y':'Leftward','z':'Dorsal'}[k]+' coordinate relative to hip origin'
 if k in ['cx','cy','cz']:return 'Translational compliance in direction '+k[-1]
 if k in ('Iroll_hip','Ipitch_hip','Iyaw_hip'):return 'Moment of inertia for '+k[1:-4]+' about the hip'
 if k in ('p01','p05','p95','p99'):return 'Output percentile '+str(int(k[1:]))
 if k.startswith('S1_')or k.startswith('ST_'):return k.split('_')[0]+' between-scramble standard deviation'
 u=unit(i,k,dtype)
 label=k
 for su,un in suffix.items():
  if u==un and k.endswith('_'+su):
   label=k[:-(len(su)+1)]
   break
 words={'min':'minimum','max':'maximum','delta':'difference','eq':'equilibrium','zmp':'center of pressure','ZMP':'support','abs':'absolute','rel':'relative','RMS':'root mean square','nnz':'nonzero entries','peak':'peak','HAT':'head, arms and trunk','hat':'head, arms and trunk','AP':'anteroposterior','ap':'anteroposterior','r':'active moment arm','T':'tension','EE':'elastic energy','lf':'minimum fiber length ratio','EA':'axial rigidity','Fz':'vertical force','Fx':'cranial force','Fy':'leftward force','My':'pitch moment','Mroot':'moment about the clamp','Mj':'moment about the axis','M':'moment','mt':'metatarsus','mtp':'metatarsophalangeal joint','mu':'friction coefficient','leg':'limb','com':'center of mass','passive':'passive','L':'length','ctrl':'control','ang':'angle','ndof':'degrees of freedom','dof':'degrees of freedom','dofs':'degrees of freedom','sd':'standard deviation','hz':'frequency','n':'number','R':'right','id':'index','RMS':'root mean square'}
 if i==172:words['L']='left'
 s=' '.join(words.get(a,a) for a in label.split('_')).strip()
 return s[:1].upper()+s[1:]


def inventory():
 tables=[];fields=[];arrays=[];config=[]
 for i,line in enumerate(maptext.splitlines()):
  file,src,topic=line.split('|');fn=OUT/file if i>=2 else ROOT/file
  d=pd.read_csv(fn,low_memory=False)
  assert len(d.columns)==len(set(d.columns))
  src=producer(src)
  if src.startswith('src/'):assert (ROOT/src).exists(),src
  tables.append(dict(path=file,source=src,role=role(i),rows=len(d),columns=len(d.columns),unit_of_record=topic,sha256=digest(fn)))
  for k in d:
   s=d[k].dropna();n=len(s)
   if not n:typ='unreported'
   elif pd.api.types.is_bool_dtype(s) or all(isinstance(a,(bool,np.bool_))for a in s.iloc[:40]):typ='boolean'
   elif pd.api.types.is_integer_dtype(s):typ='integer'
   elif pd.api.types.is_float_dtype(s):typ='real'
   else:typ='text'
   numeric=typ in ['integer','real']
   lo=s.min() if numeric else '';hi=s.max()if numeric else ''
   ex=' | '.join(str(u) for u in s.unique()[:5]) if not numeric else ''
   fields.append(dict(table=file,field=k,storage=typ,unit=unit(i,k,typ),meaning=meaning(i,k,typ),present=n,missing=len(d)-n,minimum=lo,maximum=hi,first_categories=ex))
 assert set(r['path'] for r in tables if r['path'].startswith('results/'))=={f.relative_to(OUT).as_posix() for f in RES.glob('*.csv')}
 assert set(r['path'] for r in tables if 'derived/' in r['path'])=={f.relative_to(OUT).as_posix() for f in DATA.glob('*.csv')}
 for fn in sorted(DATA.glob('*.npz')):
  with np.load(fn,allow_pickle=False) as z:
   for k in z.files:
    a=z[k]
    if fn.stem in ('axis_basis','mount_basis'):
     key=re.sub('^(acro|allo|rex)_','',k)
     descr=dict(nodes='Support coordinates x y z (m)',joints='Midpoint cuts in x y z (m)',h0='Basal heights (m)',h1='Upper heights (m)',skull='Muzzle forcing point (m)',ga='Shoulder to hip scale (m)',nd='Trunk gaps',nc='Neck gaps',body='Whole-body homogeneous moments by basis component',dist='Distal homogeneous moments by component and cut',bygroup='Distal contributions by component, group and cut',species='Source taxon key')[key]
    elif fn.stem in ('alignment','outline_condensed'):descr='Condensed compliance in m/N. Job index in '+('alignment.py' if 'alignment'in fn.stem else 'outline_jobs.csv')
    elif fn.stem.startswith('solid_field'):descr='Integration point x y z (m) and stress per N (Pa/N)'if k=='data'else 'Field names, including units'
    else:descr=dict(C='Contact compliance, m/N, indexed by refinement, route, guide and paired coordinates',bands='Pairs of normalized transverse band limits',patches='Height and coverage of selected attachment patches',labels='Bilateral layout names',K='Condensed rotational material tangent (N m/rad)')[k]
    arrays.append(dict(path=fn.relative_to(OUT).as_posix(),key=k,shape=' × '.join(map(str,a.shape))or 'scalar',dtype=str(a.dtype),meaning=descr))
 for p in sorted(RES.glob('*.json')):
  d=read_json(p)
  config.append(dict(path=p.relative_to(OUT).as_posix(),kind=type(d).__name__,keys=' | '.join(d) if type(d)==dict else str(len(d))+' entries',sha256=digest(p)))
 for name,rows in [('tables',tables),('fields',fields),('arrays',arrays),('records',config)]:
  with (D/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 print(len(tables),'CSV',sum(t['rows'] for t in tables),'rows',len(fields),'columns',len(arrays),'arrays',len(config),'records')
if __name__=='__main__':inventory()
