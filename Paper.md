# When does a tall back store less elastic energy? Shared loading in a model of *Acrocanthosaurus*

Keywords: biomechanics; neural spines; finite elements; theropods; elastic energy; functional morphology

---

## ABSTRACT

The leverage of a tall vertebral spine depends on how adjacent tissues load it. Near the pelvis, two attachments at slightly different heights may change the direction of pull. We tested whether exchanging their heights reverses the ranking of elastic energy in tall and shortened models based on a reconstruction of *Acrocanthosaurus atokensis*. A chain of thirteen elastic posts carried tensile bands under prescribed moments. We exchanged attachment centers at 90% and 87% of spine height across the sacral–dorsal junction. With reconstruction-specific moments and separately allocated dorsal material, the tall model stored less energy with the higher attachment on the sacral side and more after exchange at all 49 sampled offsets, in two geometric fits on three meshes. With identical applied moments and matched material per gap, only 20 offsets retained this reversal across all fits and meshes. Removing cross-face coupling at the last dorsal post left one such offset under the reference conditions. Retaining coupling only there left none. Of ten positions selected for a further sensitivity test, seven retained the reversal under 32 combined perturbations. These comparisons identify conditions under which a local change propagates through a loaded series. The geometry and loading of the living animal remain uncertain. Elastic storage cannot establish whether the high back saved energy during locomotion.

---

## INTRODUCTION

Tall neural spines offer a longer lever arm for a tensile force acting above a joint. The same force also bends the spine. If a band attaches to the opposite face, the two pulls can partly cancel. A spine at the end of a series is therefore especially informative. Its behavior depends on the connection to the next anatomical region.

The unusually high back of *Acrocanthosaurus atokensis* prompted early discussion of axial support (Stovall and Langston, 1950). Anatomical descriptions document incomplete material, and the interpretation of the sacral region remains difficult (Harris, 1998, Currie and Carpenter, 2000). Extant archosaurs provide evidence about epaxial organization (Organ, 2006). Other dinosaurs with high spines show different anatomical combinations (Lockwood et al., 2025). None of these comparisons fixes the endpoints of a particular tensile path in *Acrocanthosaurus*.

We ask whether a small exchange of attachment heights can change which back stores less elastic energy under a prescribed load. We then separate three potential explanations for a reversal. These are the load field, the allocation of a finite amount of tensile material and mechanical interaction between the faces of a post. Our primary endpoint is the sign of an energy difference in two matched configurations. All calculations concern a hypothetical passive system.

---

## MATERIALS AND METHODS

### Geometry and provenance

We represented three sacral and ten dorsal neural spines as solid posts with locally fixed bases (Figure 1). D1 is the last dorsal, S1 the adjoining sacral. Dorsal indices increase cranially. The lateral geometry derives from the mounted reconstruction in Dempsey et al. (2025, supplementary figure S1C) scaled at 134.34 pixels per meter using the associated reconstruction (Dempsey, 2025). No continuous three-dimensional series of original vertebrae spanning this joint was available to us.

An initial measurement window truncated D1. In the parent analysis, the median anteroposterior span was 14 pixels. We followed the shaft beyond the window and excluded 20 of 50 rows where neighboring profiles merged. The revised median was 16 pixels (119.1 mm). One fit updates D1 alone. A second updates all dorsal profiles. After clipping was discovered, these revised surfaces were chosen with knowledge of earlier mechanical results. These fits share the same source. Both retain the original heights and assume 40 mm transverse breadth.

Tall dorsal free heights range from 295 to 563 mm. In the shortened control, all 13 free heights are 40% of their respective tall values. Base positions, slopes and cross sections remain fixed. Sacral geometry is particularly uncertain. The S1 proxy uses a scaled 76 mm dorsal dimension and a reconstructed height. S2 and S3 repeat its section at a pitch of approximately 187 mm (Stovall and Langston, 1950, Harris, 1998, Currie and Carpenter, 2000). The supplement gives every modeled coordinate.

---

### Mechanical problem

The ten joints from S1–D1 to D9–D10 rotate in the sagittal plane under prescribed moments. Internal sacral rotations are fixed. Twelve tensile links join neighboring posts, including both internal sacral gaps. There is no parallel rotational spring at S1–D1. Each end acts on a patch extending one tenth of the post height above and below its center, across the full breadth. Posterior centers lie at 90% of height. Centers across the nine interdorsal gaps descend together from 90% to 10% in ten percentage-point steps.

For each post we solved three-dimensional linear elasticity with quadratic 27-node bricks, three Gauss points per coordinate, Young’s modulus 9.8 GPa and Poisson’s ratio 0.30. The principal mesh has five elements anteroposteriorly, three transversely and at least ten vertically with spacing at most 15 mm. Coarser and finer meshes use 3 × 2 and 6 × 4 elements across the section and maximum vertical spacing of 25 and 12 mm.

Uniform patch loads in two directions and work-conjugate displacements define the local compliance matrix C. Stacking all ends gives 48 displacement coordinates u. We retain interaction between the two loaded faces of each post unless specified. A split sets the off-diagonal blocks between faces to zero while preserving their individual compliances. It is a diagnostic intervention. It does not model an anatomical fracture.

---

### Energy and moment fields

Let ℓ be current link length and L its unloaded value. Write V for axial rigidity times unloaded length, a proxy for material volume at common modulus. For prescribed moments M and relative angles θ, equilibrium is stationary in u and θ for potential U − Mᵀθ, with

**U = ½ uᵀ C⁻¹ u + ½ Σᵢ (Vᵢ / Lᵢ²) max(ℓᵢ − Lᵢ, 0)².**

Lengths follow the displaced endpoints after relative rotation. Link directions therefore change. Endpoints deform linearly in each post frame. U is stored energy in joules. Some reference tables record 2U, which we divide by two. The end product Mᵀθ need not equal 2U at finite rotation.

The nominal moment field is 2% of reconstructed gravitational moments cranial to each cut. This arbitrary fraction probes small rotations. The reference short and tall fields come from body scenarios of approximately 6,914 and 8,364 kg, respectively, derived from Dempsey (2025) and Dempsey et al. (2025). The heavier reconstruction differs in multiple regions. The assigned entry moments are 875.33 and 986.81 N m. They remain fixed under translation. A common-load control applies the short field to both forms. Under unequal fields, lower U alone cannot identify greater stiffness.

---

### Allocation and exchange

In the per-gap control, V equals 540 kN multiplied by the corresponding tall link length with both centers at 90%. In the reference allocation, we redistribute the sum for the nine interdorsal gaps separately for each form. With one path per gap the linear tension is Mᵢ / rᵢ for moment arm rᵢ. Minimizing the sum of squared tension times Lᵢ² / Vᵢ at fixed total V gives Vᵢ proportional to Lᵢ Mᵢ / rᵢ. We retain this starting allocation under changes in placement or load. The three posterior budgets stay fixed.

In order A, the S1 center is at 90% of local height and D1 at 89%, 88% or 87%. In B these fractions exchange. The dorsal block translates cranially and dorsally relative to the sacrum. Each component takes one of seven values in millimeters (0, ±1, ±3 and ±1000/134.34). The pivot translates halfway unless attached to one block in a control. Each translated configuration starts with unstrained links.

Define the margin in A as 100 × (1 − Uₜₐₗₗ / Uₛₕₒᵣₜ). In B we reverse this sign. Both must be positive. We also check for the opposite reversal. Each height pair has 49 positions × two fits × three meshes. We call an offset consistent only if all six comparisons pass. These counts describe a grid. They are neither probabilities nor independent specimens.

---

### Sequence of tests and verification

A local prediction made after related linear tests anticipated at least one failure at 90/87 under nominal loading. We retained its outcome. Additional tests were exploratory. We varied load field, allocation and both together, changed the pivot, scaled tall moments by ±2%, or multiplied post compliance by 0.5 or 2. Alongside the reference these give ten scenarios with all nine dorsal interactions intact. Five additional scenarios remove some or all dorsal interactions (Figure 2).

After inspecting the ten intact scenarios we selected 90/87 positions with margins exceeding 5% in every comparison. The cutoff is descriptive. We then combined two pivot choices, two compliance factors, two allocation rules, two moment fields and two tall moment multipliers. For the common field the multiplier acts after matching, so the final fields differ. This local plan predicted that some but not all selected positions would survive. It tests new combinations on the same reconstruction. Neither local plan was externally registered.

One implementation solves force and moment balance by Newton iteration on 48 physical endpoint displacements and ten rotations. Another solves for 12 tensions, 12 directions and ten rotations with a numerical root finder. They share geometry and elastic responses. We checked positive final tensions, positive definite final tangent in the displacement solve, and agreement in U. These checks establish local consistency. They cannot exclude additional equilibria.

---

### Computational assistance

The axial study records identify OpenAI Codex with GPT-6.3 Astra in Persistent mode. Earlier whole-body records identify Codex as GPT-6. These are project labels. The exact backend versions could not be independently verified. The research prompt asked whether support could compensate for the costs of a high back and explicitly permitted negative results. Codex assisted with literature retrieval, interpretation of published images, hypothesis development, programming, execution, checking, result selection, plotting code and manuscript drafting. An additional Codex session implemented the audit and drafted this version. Figures are deterministic plots of model coordinates and computed values. Automated checks reuse inputs and cannot substitute for human review of source interpretation, citations and scientific conclusions.

## RESULTS

### A reversal under the reference loading

The prediction of at least one failure at 90/87 was contradicted. All 294 exchanges showed the specified reversal. The smallest directional margin in actual energy was 0.01721 J. At 90/88, 252 exchanges passed. At 90/89, 171 passed. These counts correspond to 49, 42 and 28 consistent positions, respectively.

For the full refit on the principal mesh at zero offset, 90/89 gave 13.0% less energy in the tall model in A and 11.2% more in B. Translating the dorsal block 3 mm downward made the tall model store less in both orders. The height exchange alone therefore cannot predict the sign.

---

### How far the result extends

At 90/87, common moments reduced the count to 229 of 294. Matched budgets per gap gave 253. Combining both controls gave 139, corresponding to 20 of 49 consistent positions (Figure 2). At the unshifted position on the principal mesh, these combined controls gave 1.71% more energy in the tall model in order B under the full refit, but 2.73% less under the D1-only refit. Both fits used identical S1 and D1 geometry. The refits change the other dorsal posts and the material budgets based on their spacing. This comparison does not isolate either change.

Splitting only D1 under reference loads and allocation left six reversals, all at the same offset, approximately 7.44 mm caudal and 7.44 mm ventral. Retaining only D1 coupling or removing all nine dorsal interactions gave no reversals for any of the three height pairs. With common moments and matched per-gap material, splitting D1 left 84 reversals at 90/87, whereas splitting all nine again left none.

Moving the pivot with the sacrum preserved all 294 reversals at 90/87. Moving it with the dorsal block gave 292. Both exceptions were in one corner of the D1-only fit. The coarse mesh retained the reversal there. The negative margins on the other meshes were less than 0.08% in magnitude. The apparent exception is sensitive to discretization.

---

### Joint perturbations and numerical agreement

Across all ten intact scenarios and six fit–mesh combinations, 17 positions passed at 90/87, three at 90/88 and none at 90/89. At 90/87, requiring both margins to exceed 1% left 15 positions. Requiring 5% left ten (Figure 3).

Seven of these ten retained the reversal under every combined perturbation. Three failed in two of the 32 combinations each. All six exceptions occurred in order B when both forms used the short moment field before a 2% reduction in tall moments, with matched per-gap material and half compliance. Each occurred under both pivot choices. The position 7.44 mm caudal and 3 mm dorsal had a minimum margin of 19.91% across the second-stage tests. The other 39 positions were not tested at the combined corners. This is a selected subset, and no continuous region is certified.

The two formulations compared 26,460 pairs of tall and short solutions in the first stage and 3,840 pairs in the second. The maximum absolute difference in stored energy was below 1.5 × 10⁻⁹ J. The first stage reproduced the 1,764 nominal order-specific reference comparisons to within 7.3 × 10⁻¹⁰ J per form. No sign disagreements occurred between formulations. This agreement is conditional on the shared linear elastic inputs.

---

## DISCUSSION

### An endpoint is part of a series

In linear elasticity two loads acting on one support contribute a cross term to its strain energy. Its sign depends on their directions and their displacement fields. Opposing tractions can cancel bending even as they load different parts of a post. Exchanging fractional heights changes the chord direction differently in tall and shortened forms. Equilibrium then links that change to the deformation of adjacent supports.

The coupling tests narrow the interpretation. For the specified reference comparison, local coupling at D1 alone was insufficient. Its removal left a counterexample to the stronger claim that D1 coupling is always required. The unshifted common-load example further shows that even precise measurements at the junction would leave uncertainty about the adjacent series. The evidence favors studying several contiguous vertebrae together.

The most informative new observation would locate the last dorsals and first sacrals in a common three-dimensional frame, with separate records of authentic and restored surfaces. Measurements should include cross sections, plausible attachment areas on both faces and alternative rotation centers. Independent readers could first report intervals without seeing the predicted sign maps. A source pixel defines a scale for perturbation only. It is not a calibrated estimate of anatomical error.

---

### Limits on biological inference

The model represents the action of a distributed attachment by a force through a patch average. The unloaded spans are short near the junction. In the unshifted geometry the opposing S1 and D1 faces are separated horizontally by 23.05 mm. A displacement of 7.44 mm is therefore substantial. We do not know whether these placements, free rotations or tensile routes were available in life. The high points on the sensitivity map need not be anatomically likely.

We assumed uniform solid posts, idealized bands, a fixed sacral block and a single sagittal load path. Changes to posture, muscle recruitment, joint contact, rib constraints and tissue architecture could alter the result. Comparative measurements in crocodilians illustrate the importance of joint properties (Molnar et al., 2014, 2015). We have no validated transfer from living taxa to this joint. The 2% loading test does not represent sustained support at full gravity. Height changes were decoupled from the moment fields. No physiological stiffness, tissue identity or metabolic rate is estimated here.

The observed reversal establishes a conditional mechanical possibility. It cannot establish evolutionary specialization or a net energetic benefit. The contrast between the reference and common-load tests makes the distinction particularly clear. A change in stored energy under different imposed moments combines loading with structural response.

### Data availability

The accompanying numerical supplement includes coordinates, prescribed loads, code, input checksums, computed values and local protocols. It starts from interpreted geometry. It does not reproduce the original image interpretation or infer the animal’s posture.

---

## REFERENCES

**Currie, P. J., and K. Carpenter.** 2000. A new specimen of *Acrocanthosaurus atokensis* (Theropoda, Dinosauria) from the Lower Cretaceous Antlers Formation (Lower Cretaceous, Aptian) of Oklahoma, USA. *Geodiversitas* **22**:207–246. https://doi.org/10.5281/zenodo.4664674

**Dempsey, M.** 2025. Dinosaur Convex Hull Volumes (version 2) [data set]. *figshare*. https://doi.org/10.6084/m9.figshare.27283401.v2

**Dempsey, M., S. R. R. Cross, S. C. R. Maidment, J. R. Hutchinson, and K. T. Bates.** 2025. New perspectives on body size and shape evolution in dinosaurs. *Biological Reviews* **100**:1829–1860. https://doi.org/10.1111/brv.70026

**Harris, J. D.** 1998. A reanalysis of *Acrocanthosaurus atokensis*, its phylogenetic status, and paleobiogeographic implications, based on a new specimen from Texas. *New Mexico Museum of Natural History and Science Bulletin* **13**:1–75. https://nmdigital.unm.edu/digital/api/collection/bulletins/id/1052/download

**Lockwood, J. A. F., D. M. Martill, and S. C. R. Maidment.** 2025. The origins of neural spine elongation in iguanodontian dinosaurs and the osteology of a new sail-back styracosternan (Dinosauria, Ornithischia) from the Lower Cretaceous Wealden Group of England. *Papers in Palaeontology* **11**:e70034. https://doi.org/10.1002/spp2.70034

---

## REFERENCES (continued)

**Molnar, J. L., S. E. Pierce, and J. R. Hutchinson.** 2014. An experimental and morphometric test of the relationship between vertebral morphology and joint stiffness in Nile crocodiles (*Crocodylus niloticus*). *Journal of Experimental Biology* **217**:758–768. https://doi.org/10.1242/jeb.089904

**Molnar, J. L., S. E. Pierce, B.-A. S. Bhullar, A. H. Turner, and J. R. Hutchinson.** 2015. Morphological and functional changes in the vertebral column with increasing aquatic adaptation in crocodylomorphs. *Royal Society Open Science* **2**:150439. https://doi.org/10.1098/rsos.150439

**Organ, C. L.** 2006. Thoracic epaxial muscles in living archosaurs and ornithopod dinosaurs. *The Anatomical Record Part A: Discoveries in Molecular, Cellular, and Evolutionary Biology* **288A**:782–793. https://doi.org/10.1002/ar.a.20341

**Stovall, J. W., and W. Langston, Jr.** 1950. *Acrocanthosaurus atokensis*, a New Genus and Species of Lower Cretaceous Theropoda from Oklahoma. *The American Midland Naturalist* **43**:696–728. https://doi.org/10.2307/2421859

---

## FIGURE CAPTIONS

**Figure 1.** Sagittal model in the full refit. A, tall. B, shortened. Blue denotes sacral proxies and green dorsal posts. Crosses mark rotation centers. The red segment joins S1 at 90% to D1 at 87%. Lines represent center-to-center force paths. Both panels have their own scale bars.

**Figure 2.** Numbers of offsets with the specified energy reversal in both fits on all three meshes. The first ten rows retain all dorsal interactions. In the final five rows, coupling refers to the opposite faces of D1 through D9. Both controls means common moments and matched material per gap. Both internal sacral links remain elastic throughout.

**Figure 3.** Smallest signed margin in percent for 90/87 across both orders, both fits and three meshes. A, minimum over ten intact scenarios. B, minimum over 32 simultaneous perturbations at the ten positions selected in A. Blank cells were not tested in B. Positive values require the tall form to store less in order A and more in order B. Spacing of grid cells is categorical. Tick values are offsets in millimeters.

---

![Figure 1](ReviewKit/Fig1.png)

---

![Figure 2](ReviewKit/Fig2.png)

---

![Figure 3](ReviewKit/Fig3.png)
