# Adaptive33 commissioning record

These are mesh qualification and isolated startup tests on the public Flusim benchmark branch. No result on this page is a full-vehicle drag, power or manoeuvring prediction. No changes were made to the public simulator or its default coefficients.

**Decision — hold full-AUV commissioning.** Both assembled meshes pass native geometry checks. The focused grid loses 99.73% of the background cells to the native hole classification. The outer boundary no longer supplies the flow domain. No vehicle force, wake or energy result can be accepted from that state.

| Evidence | Outcome | Scope |
|---|---|---|
| Wall treatment | Spalding at target y+ 30 is the leading channel candidate | Two channel DNS references |
| Moving controls | All 176 steps passed across three startup tests | Isolated laminar cases |
| Five-region geometry | Standard and dense pass | Geometry at rest |
| Native overset transfer | Failed | Physical inflow and hull-wall cells masked |
| Independent Gmsh route | Volume checks pass, reconstructed surface unresolved | Manufactured foil only |
| Full AUV and convergence | Withheld | No spatial or temporal convergence claim |

## Why the design changed

The earlier isotropic wall-resolution rule coupled the tangential edge limit to a roughly 16 μm first layer. The area bound across the hull and four control surfaces implied at least 849,885,500 prism cells against a 4,080,000 prism allowance. Increasing resolution under that rule could not produce a usable mesh within the 4.8 million cell budget.

The new option uses a graded, six-block O-grid projected onto the benchmark hull. A near-wall correction compensates for oblique extrusion directions. Four overlapping control grids use ten radial cells per surface column. The rudder transition is optimised after tapering with both boundaries fixed. Elevator sampling follows the two tip ridges before projection onto the original triangles. All five regions retain the benchmark body frame.

This option currently supports the neutral, star-shaped survey case at 1.5 m/s with zero RPM. It rejects unsupported geometry. It does not enable arbitrary GLB or FBX uploads for production CFD.

## Channel evidence

[Matched OpenFOAM channel runs](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53280141865) used 9,000 steady SIMPLE iterations per trial. The workflow reads the [Lee and Moser 550](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_0550_mean_prof.dat) and [1000](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_1000_mean_prof.dat) reference profiles and verifies their SHA-256 identifiers during review. The reference data are channel DNS. They do not provide experimental AUV loads.

| SST treatment | Target y+ | Shear error at 550 | Shear error at 1000 | Velocity NRMSE at 550 / 1000 | Paired decision |
|---|---:|---:|---:|---:|---|
| Low-Re reference | 0.5 | 4.31% | 4.49% | 1.61% / 1.54% | Reference passed |
| Spalding | 10 | 7.71% | 6.71% | 1.62% / 1.49% | Reject |
| Spalding | 30 | 0.43% | 0.69% | 1.96% / 1.66% | Candidate |
| Spalding | 50 | 2.46% | 2.45% | 2.37% / 1.95% | Candidate |
| Log law | 30 | 10.39% | 9.46% | 2.12% / 1.87% | Reject |
| Log law | 50 | 8.25% | 6.98% | 2.43% / 2.03% | Reject |

Absolute shear error uses the solved pressure gradient and the reference friction velocity. Profile error is the RMS difference at cell centres divided by DNS bulk speed. Both must be within 5%, with pressure-gradient drift within 0.5% over the last 100 final correctors. The candidate must also match the low-Re reference within 5% in each comparison and pass both y+ estimates. Spalding 30 achieved a native channel mean y+ of 29.96 in both runs.

Use these results to choose initial spacing. Verify y+ on each vehicle patch under flow before trusting wall stress. The hull design yields estimated y+ near 30. The elevator covers a wider estimated range of roughly 9.5 to 68.4. Stall, separation, tip vortices and powered wakes are outside the channel experiment.

## Isolated moving controls

[Motion jobs](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53279753923) used the vehicle hinges, signed axes, seawater density and viscosity. The two channel jobs in that run failed on a stale output path and were superseded by the independent channel run above. Only the three control jobs are used from the mixed run.

| Surface | Steps over 3.2 ms | Peak reported Courant | Maximum absolute global continuity error |
|---|---:|---:|---:|
| Port aileron | 66 | 0.54901 | 5.32 × 10⁻¹⁰ |
| Starboard aileron | 66 | 0.54901 | 3.36 × 10⁻¹⁰ |
| Elevator | 44 | 0.53824 | 2.92 × 10⁻⁹ |

The controller target is 0.54 with a hard acceptance ceiling of 0.65. Review checks physical end time, residuals for both pressure correctors and velocity, cell masks, wall and fringe coverage, and force and moment traces. These short laminar tests use isolated six-layer shells. Their motion spans about 0.092° at 0.5 rad/s. They do not validate the ten-layer assembled control grids in motion. The [Adaptive32 rudder tests](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53276973769) remain separate evidence.

## Neutral five-region benchmark

The [assembled geometry and replay workflow](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53282148322) tests two grid densities with OpenFOAM v2606. Both pass the native topology and geometry checks, the project limits and the additional zero-warning requirement for warped and concave faces.

| Quantity | Standard | Dense | Limit |
|---|---:|---:|---|
| Cells | 1,754,592 | 4,082,400 | ≤ 4,800,000 |
| Maximum non-orthogonality | 63.8702° | 64.5013° | ≤ 65° |
| Maximum skewness | 2.83653 | 2.83286 | ≤ 4 |
| Minimum determinant | 0.00117036 | 0.00116479 | ≥ 0.001 |
| Minimum face weight | 0.0527937 | 0.0527937 | ≥ 0.05 |
| Minimum volume ratio | 0.0477801 | 0.0477801 | ≥ 0.01 |
| Concave / warped faces | 0 / 0 | 0 / 0 | 0 / 0 |
| Absolute hull volume change vs STL | 0.0784% | 0.0432% | < 2% |
| Contained fringe centres | 8,880 / 8,880 | 8,880 / 8,880 | All |

The [first two assemblies](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53280407319) had 15 low-quality face decompositions at the rudder and 212 low-determinant cells in the dense grid. Increasing the radial count to 72 and 96 respectively, adjusting the transition to the far field and optimising the tapered rudder fixed those failures. A [subsequent stricter check](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53281496743) rejected two warped elevator faces despite the native mesh verdict. The final grid follows the opposite shoulder as well as the two sharp tip ridges.

Each exterior control-cell centre is tested by inverting the trilinear map of a candidate background hex. This is a geometric test before hole cutting. The 95th-percentile background to control bounding-box diagonal ratios were 6.36, 8.89, 5.62 and 5.62 on the standard grid, falling to 4.77, 6.47, 4.26 and 4.26 on the dense grid, in rudder, elevator, port and starboard order. Even full containment leaves a significant interpolation-resolution mismatch.

The control counts stay fixed between these two mesh checks. A convergence study needs coordinated control and hull refinement and observable histories at several spatial and temporal resolutions. No grid-convergence index or time-step independence is inferred from cell counts.

## Separate Gmsh manufacturing test

The [last graded foil trial](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53282395084) preserved all 80 source corners, remeshed the caps on a staggered triangular lattice, mirrored panel diagonals across the sharp trailing edge and reduced the first spanwise intervals next to the caps. The maximum non-orthogonality on the hybrid dropped from 79.90° to 69.96° and then 64.48°. Netgen optimisation and boundary-preserving corner repair were followed by a native check on the same tetrahedra with and without the prisms.

| Native quantity | Tetrahedral core | Hybrid |
|---|---:|---:|
| Total cells | 377,404 | 763,564 |
| Prisms | 0 | 386,160 |
| Low determinants, open cells, negative volumes, concave cells | 0 | 0 |
| Minimum determinant | 0.002636 | 0.002567 |
| Minimum face weight | 0.17854 | 0.08055 |
| Native volume checks | Passed | Passed |

The original foil passed the source-surface check. The reconstructed 38,616-triangle foil remains rejected. OpenFOAM reported 707 surface intersections while the independent CGAL exact-predicate test reported zero. Within the exported OBJ precision, 691 points were within 1 μm of a vertex and all 707 within 1 μm of an existing edge. This suggests a shared-edge classification problem. Proximity cannot exclude crossings, so the native failure is retained. A resolution requires matching the actual intersecting edge and triangle IDs and independently checking their adjacency and intersection geometry.

A [representation sensitivity test](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53283025332) preserved all 38,616 triangles. Changing from STL to an indexed OBJ gave the same 707 locations. Reversing face order alone gave 88 and cycling the starting vertex of each face gave 867. A rigid axis permutation gave 993. This variation establishes ordering sensitivity without proving that all flagged pairs are benign. No alternative encoding is used to override the original result.

## Native interpolation audit

The geometry-only C++ utility constructs the OpenFOAM interpolation stencil at rest, records cell classifications, maps compact donor addresses to cell indices and exports the weights. It does not solve the transport equations or advance physical time. The Python audit checks the mesh digest, every receiver row, partition of unity, donor activity, cross-zone transfer, protected wall and far-field cells, and the solved portion of each control column.

The original zone-wide inverse-distance search used 320 × 192 × 192 divisions across each region. On the background region this corresponds to a search spacing of roughly 67 × 63 × 63 mm, much larger than the 10.49 mm minimum rudder clearance. OpenFOAM classified 1,661,291 of 1,665,792 background cells as holes. All 23,136 far-field cells failed the protection check. Of 6,197 receiver rows, 1,041 included an inactive or unrecognised donor. The largest weight sum error was 4.44 × 10⁻¹⁶. A correct weight sum cannot rescue a donor in the wrong region.

[Controlled comparisons on the same mesh](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53283480614) replaced the global search with a 2 mm search over the vehicle envelope and also tried cell-volume weighting. The local search protected control walls but did not restore the far field. The native debug log began with 5,932 holes and ended with 1,661,728 across the five regions, so the initial boundary marks do not account for the full loss. Volume weighting left 1,656,912 background holes. Tracking-based interpolation failed inside OpenFOAM boundary marking with exit 139 on the per-region configuration. The earlier global tracking trial exceeded the 32-bit voxel size during internal refinement. Neither tracking failure is evidence of a valid mapping.

| Native method on standard geometry | Background holes | Protected far-field cells lost | Receiver rows with an inactive or unrecognised donor |
|---|---:|---:|---:|
| Zone-wide inverse distance | 1,661,291 | 23,136 | 1,041 |
| Local inverse distance | 1,661,706 | 23,136 | 846 |
| Volume weighting | 1,656,912 | 23,136 | 954 |

## Testing the return path to the background mesh

The first geometric test asks whether each control fringe centre can find a background cell. The reverse test starts with background cell centres inside the source STL. It follows all six face neighbours and checks whether the adjacent centres outside the STL have a possible donor on the control mesh. This is a necessary screening condition for the tested placement, with a separate native stencil test.

The standard mesh had four exterior neighbours on each aileron outside every possible donor bounding box. Across a representative face, the two adjacent cell centres were about 18.3 mm apart across the thickness. The [focused comparison](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53284026760) redistributes the same number of background cells around both ailerons. It retains the four control grids, all solid STL coordinates and the radial count. Only the background sampling changes.

The initial search considered up to 96 nearby cell centres. An exhaustive fallback now checks all remaining candidate boxes, inverts their trilinear maps and verifies the Jacobian and final residual. The offline recheck below uses this additional search, which recovered one of the original two elevator misses.

| Surface | Standard unmatched centres | Focused unmatched centres |
|---|---:|---:|
| Rudder | 0 | 0 |
| Elevator | 1 | 1 |
| Port aileron | 6 | 0 |
| Starboard aileron | 6 | 0 |

One point near the elevator surface at (−0.744632, −0.046849, −0.167535) m is outside the original triangulated solid but has no verified donor. The point is 31.75 μm outside the source STL, yet lies 15.45 μm inside the fitted bilinear wall at quadrilateral 1014. This is a local disagreement between the physical and fitted surfaces. It does not explain the downstream loss of the entire far field on its own.


The focused grid again passed the native geometry check. With the same 2 mm search box spacing, the initial count of 6,250 holes grew to 1,661,292 across the five regions. Of these, 1,661,270 were in the background. All 23,136 hull-wall cells and all 23,136 outer cells were still inactive or interpolated. Of 7,585 receiver rows, 917 used at least one inactive or unrecognised donor and 3,684 had no positive weight on any solved cell. These groups can overlap. The maximum weight sum error was 4.44 × 10⁻¹⁶.

The focused grid removes the aileron misses without restoring the far field. The local donor search affects the independent screening tool. It does not change which cells OpenFOAM marks as holes.

## How much overlap remains beyond the first layer?

The first ring comprises the exterior neighbours defined above. The second ring adds their face neighbours after removing the first ring and the original interior. Each entry below is the number of unmatched background centres divided by the number examined. The second ring measures how much room the controls have for changes in the hole boundary. An uncovered second ring alone is not a proof of native failure.

| Reconstructed background with the same controls | Cells | First ring unmatched | Second ring unmatched |
|---|---:|---:|---:|
| Standard | 1,754,592 | 13 / 2,767 | 1,061 / 3,283 |
| Focused around ailerons | 1,754,592 | 1 / 2,911 | 605 / 3,449 |
| Dense | 4,082,400 | 10 / 5,002 | 805 / 5,699 |
| Concentrated, offline only | 4,609,248 | 13 / 5,565 | 157 / 6,304 |

The four offline screens used the archived standard control coordinates. The concentrated design uses 36 panels per side, 96 radial layers, an axial scale of 1.35 and angular focus parameters of 0.53 and 0.69. It has the best second-ring coverage but misses 13 first-ring positions. The 4,609,248-cell design has no native mesh or stencil verdict. More cells change the locations tested and cannot guarantee a continuous active transfer surface.

The original forward test used the mean of eight corner points as the control fringe centre. The revised search integrates signed face pyramids for a volume centroid. The largest shift was 1.575 mm. All 8,880 revised control centroids still had a geometric background candidate on each reconstructed layout. The historical quality and size ratios above come from the original runs.

## Where the interpolation fails

The [four isolated OpenFOAM probes](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53284752321) kept the same focused hull and 2 mm search spacing. Each paired the background with a single appendage at its assembled coordinates. All four two-region meshes passed the same geometry limits as the assembled grid. The diagnostic time directory 1 enables native debug output only. No flow was advanced.

| Control on the focused hull | Initial background holes | After native hole filling | Background cells with a candidate at that stage | Final background holes | Fully deactivated radial columns |
|---|---:|---:|---:|---:|---:|
| Rudder | 1,609 | 1,794 | 1,019 | 1,664,773 | 22,988 |
| Elevator | 2,891 | 3,599 | 2,229 | 1,663,563 | 22,634 |
| Port aileron | 864 | 979 | 637 | 1,665,155 | 23,051 |
| Starboard aileron | 864 | 979 | 637 | 1,665,155 | 23,051 |

The two early native fields, `allCellTypes_patch` and `allCellTypes_hole`, keep all 23,136 outer cells and all 23,136 hull-wall cells calculated. The exported final mask sets every one of them to hole in all four tests. The table counts a fully deactivated column only when all 72 radial cells are holes.

The loss occurs between initial hole filling and final stencil construction. In every pair, the final number of background holes equals the number of background cells with zero candidates in the earlier `allStencil_hole` histogram. The histograms alone cannot establish a cell-by-cell correspondence or locate the first escaping face. This is consistent with the interpolation front crossing a gap in donor coverage. The failure is reproducible without any other control present, including with either aileron whose first ring is geometrically covered. The elevator wall disagreement cannot be the sole cause.

## Release criteria and next correction

1. The revised pair probe retains spatially indexed intermediate masks and candidate counts in `native33.stages.npz`. The completed trial archived histograms only for the intermediate stages. On the next run, trace the first face where the expanding front reaches an exterior cell with no usable donor. Check the result against the source and fitted walls.
2. Resolve the local elevator geometry disagreement. Fit a local background collar to each control or redistribute its layers to provide a closed band of active donor cells around the actual native cut. Target two covered exterior rings as a design margin and preserve the physical junction gap.
3. Repeat the static pair checks and assembled test. Require active hull and outer boundaries, complete control columns, solved cross-zone donors and valid weights. A single lost physical boundary cell remains a rejection.
4. Verify the assembled grids through the specified control motion, check flux balance, and pass the existing production commissioning checks. Keep the separate Gmsh surface problem open until the reported triangle pairs have been adjudicated.
5. Only after commissioning, measure vehicle y+ and compare loads and wake histories on at least three systematically refined meshes and three time steps at matched physical times. Compare qualified loads with independent measurements before modifying simulator coefficients.

The experimental overset branch has no production flow checkpoint. Spatial and temporal studies remain blocked. The completed Gmsh diagnostics were left to finish. No independent vehicle load or power comparison was possible from this run.
## Running and interpreting the workflow

Use these commit markers on the CFD validation branch. The production solver still depends on the original commissioning and convergence checks. Diagnostic jobs cannot issue a qualified flow checkpoint.

| Marker | What it runs |
|---|---|
| `[checks-only]` | Python tests, compile checks and shell syntax checks |
| `[walls33]` | The two matched channels and six treatments per channel |
| `[controls33]` | Three moving isolated control startup tests |
| `[mesh33]` | Both assembled neutral geometry checks and geometric candidate coverage |
| `[gmsh33]` | The manufactured foil through Gmsh, CGAL and native surface and volume checks |
| `[surfaces33]` | Rigid representation sensitivity of the reconstructed foil only |
| `[adaptive33]` | Fresh diagnostic runs and the combined review, including a standard-grid native stencil probe |
| `[replay33]` | Rebuild both grids and reuse the archived control and channel runs while their artifacts remain available |
| `[weights33]` | Rebuild the standard grid and compare local, tracking and volume weighting |
| `[band33]` | Retest localised aileron spacing, reciprocal coverage and native stencils on freshly rebuilt standard controls |
| `[pairs33]` | Rebuild the focused grid and check each control separately on that hull |

The original weight, focus and pair experiments reused the same one-day standard-grid archive. The updated workflow builds the standard grid within each of those runs. Only the historical replay marker relies on the seven-day control and channel artifacts. Use the fresh diagnostic route after they expire. [evidence33.json](evidence33.json) retains the measurements, digests and run identifiers without the full mesh or field histories.

For the optional local overlap sweep, run `python3 -B margin33.py` from the benchmark directory with a checked standard `vehicle33` and its matching `sweepCase`. It reconstructs all four backgrounds with the same archived control coordinates and writes one diagnostic file per design. It never issues a native mesh acceptance or solver checkpoint.
