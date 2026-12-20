# Computation and evidence map

The main text poses a sequence of conditional tests. Supplementary Material 1 supplies the equations and design intervals. The names here are file stems. Unless qualified, input arrays are in data/derived, programs in src and result tables in results. The table dictionary maps every file to its producer. Earlier model variants are retained so that a change of assumptions can be inspected directly.

| Main paper | Calculation | Programs | Check first |
|---|---|---|---|
| Fig. 1, Table 1 | Reconcile hull objects, coordinates, densities, mirrored parts and whole-body tensors | geometry, axis | source_reconstruction, volume_audit, endpoint_inertia, mass_scenarios |
| Fig. 2 | Differentiate the uniform solution and solve the nonuniform compliance | theory, solid, network, elastica | uniform_theory, solid_h27, solid_tet10, modal_network, rod_patterns |
| Fig. 2 controls | Alter the post budget, fractional sharing and span | budget | budget_sections, sharing_threshold, long_links |
| Fig. 3 | Replace shared tips by separate traction faces and move one face | faces, tetra_chain, alignment | face_patterns, face_independent, alignment_crossings |
| Fig. 4 | Calibrate the lateral reconstruction and fit ten profiles | mount, silhouette, outline_tet | mount_calibration, mount_sections, outline_patterns, outline_independent |
| Fig. 4 | Compare imposed motion, applied torque, end constraints and common acceleration | force_landscape, edge_work, bridge, acceleration | controlled, edge_shares, bridge, incremental_work, incremental_roots |
| Fig. 5 | Evaluate active lever arms, tensile demands, bending and excursion | mechanics, active, motion, inverse | statics, cuts, active_equilibrium, angle_thresholds |
| Fig. 5 | Allocate muscle volume and test an optimistic spatial bound | packing, allocation | space_budget, space_summary, allocation, allocation_choices |
| Fig. 6 | Integrate small perturbations and compare torsion layouts | response, bilateral, bilateral_tet | dynamic_response, head_trace, torsion, bilateral_tangent |
| Fig. 6 | Fit the gait, reconstruct joint powers and impose axial motion | gait, jointwork, coupled, competition, robust_work, contacts | gait_preset, inverse_work, work_resolved, work_resolved_convergence |
| Fig. 7 | Test geometric transfer and independent design ranges | boundaries, global_scan, portable_scan, scan_kernel.h | host_patterns, host_transfer, global_design, design_events, sobol |
| Fig. 8, Table 2 | Score external and local tests | predict, holdout, ostrich | B1 through B4, S1_outcomes, holdout_score, B4_score |
| Supplementary Fig. 1 | Forward equilibrium, inverted shortening, 3D field reconstruction | restlength, rest_tet, atlas_fields | restlength_uniform, restlength_inverse, field_energy, field_links |
| Supplementary Fig. 2 | Nine-gap bilateral patches and competing coupling | bilateral, bilateral_tet | bilateral_locations, bilateral_tangent, bilateral_independent |
| Supplementary Fig. 3 | Stress fields and loading summaries | solid, active | solid_field_1.000, solid_field_1.289, active_guides |
| Supplementary Fig. 4 | Continuous contact mixtures, complete mass and path swaps | continuous_work, contact_bound | force_mixtures, force_mixture_range, force_mixture_lp |
| Supplementary Fig. 5 | Work-neutral added mass under common contact choices | parity, parity_check, parity_thin | work_parity, work_parity_audit, work_distribution, work_parity_thin |
| Supplementary Fig. 6 | Motion choice and contact-rule sensitivity | movement, movement_search, movement_choice, movement_margin | movement_menu, movement_choice, movement_margin |

## Reference conventions

- Use SI unless the field label, dictionary or plot identifies a scale. x increases cranially, y left and z dorsally. Positive moments follow the right-hand rule. The hip is the reference origin. Time traces with a moving origin include forward translation in velocity and power. Geometric support indices are model stations. Numbers in a table should not be silently converted into vertebral numbers.
- The theoretical torso has 13 trunk gaps. The full sagittal line has 21 gaps. The image-derived row has nine and the hypothetical pelvic extension has ten. Pattern k is defined for the current number of gaps. The row of ten outlines is a new boundary and geometry experiment, not a one-factor substitution for the 13-gap case.
- Each 4 by 4 moment array stores mass in position (0,0), first moments along the first off-diagonal row and column, and uncentered second mass moments in the lower 3 by 3 block. The three Acrocanthosaurus components are the basal body, the separate thin layer and the complete thick body. Combine with weights 1 − f, a(1 − f) and f. The order of distal groups is head, neck, torso, arms and dorsal layer. Comparison taxa have one body component. Alignment and outline matrices are boundary-compliance blocks, indexed by the jobs in their source programs.
- The baseline called short removes the entire dorsal layer including the tail component. The standing active model and the matched-material walking model deliberately use different path controls. A low body in the matched-material test carries a low elastic path. It is not the bare static short model. A reference area in the energy calculation is a design choice. No soft-tissue mass is fitted to a physiological target.
- native preserves reconstructed mass. fixed scales all mass moments to the low total. ballast adds a point mass at the hip to reach the thick total. trunk and tail subtract the required fraction of a reference regional tensor. Each preserves a different quantity. A negative work difference favors high on the specified positive mechanical work criterion.
- Terminal sharing varies by experiment. The flexible active test assumes five parallel supports at each end. The spatial allocation permits a ten-way pelvic reaction and omits the cranial attachment stress constraint. The nominal elastic contact model uses no such multipliers. A rigid switch is explicitly recorded where used.
- The broad static design uses peak *interior* bending. The event fractions use the base draws. Sobol total effects are variance measures under chosen independent distributions. Values near zero may include small estimation errors. Rows within one motion family or Sobol design are not independent biological replicates.
- The five force policies are nearest, ramp, middle, front and back. Common weights refer to the same mixture coordinates in both bodies. With different inertia even common weights can correspond to different force vectors. The admissible convex hull is a subset of all possible ground reactions. The proof is pointwise in time with no temporal force smoothing.
- Use work_resolved for the strict transition convention, followed by force_mixtures, work_parity and movement_choice. gait and jointwork first establish the common background kinematics. A quantity called positive_J can be a whole-body energy increment or a single-joint contribution depending on the table. Use the producer and the unit of record. Never count the preliminary contact rule as an extra biological observation.
- Empty cells generally mark a quantity outside the selected branch, an ineligible trial, a solver check performed at another mesh, no crossing in the search range or an unavailable observation. An empty result is never converted to zero by the dictionary. Inspect feasibility and selection flags before filtering a column. Field min/max are observed values in the saved table, not design limits or confidence intervals.
- CSV is UTF-8, dictionaries carry a UTF-8 byte-order mark, arrays use standard NPZ with no pickle required. JSON keys retain the case of the generating program. File digests refer to the reference copy, so wall-clock columns can change in a rerun. For numeric comparisons use the replay comparator.

## Searching and evidence

The structured discovery pass issued 18 targeted queries across Europe PMC, OpenAlex and Crossref, retained 1,310 returned records within the query caps and produced 949 deduplicated entries. A broad title filter flagged 495. See search_queries.csv and search_screen.csv. Neither count is a count of papers read in full. Primary records, corrections, data packages, historical descriptions and meeting abstracts were examined separately. Coverage depends on search indices, languages and access. This is a targeted review, with no systematic-review or priority claim.

The 2011 Dryad record is linked to the 2012 allosauroid study. Numerical input for Allosaurus comes from the versioned Figshare hulls and associated expansion workbooks. Published crocodile and ostrich comparisons examine consequences of removal in extant preparations. They cannot calibrate a high-ridge stiffness for the extinct taxon.

## Re-use without overwriting

For an exploratory branch, clone the extracted review folder to a fresh writable directory. Keep the frozen archive intact. Start from an identified replay. Document changed assumptions, tests and the new identifier. A new result is not entitled to an earlier prediction date. To regenerate the dictionary in a copy, use the same environment and run `python src/dictionary.py` with the original reference files present.