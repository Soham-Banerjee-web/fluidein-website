# Adaptive34 | AUV overset mesh commissioning

**Volume weighting passed the neutral grid and four fixed deflections.** All four control surfaces have a continuous two-layer band of calculated donors at these samples. Inverse distance passed neutral only. The original local error at elevator quadrilateral 1014 is corrected. The surrounding patch retains measurable fitting error.

| Scope | Decision |
|---|---|
| Neutral body-fitted mesh | Pass. 1,841,472 hexahedra across five regions |
| Two-way donor coverage at the five sampled positions | Pass for volume weighting. Inverse distance rejected for deflection |
| Original elevator test point | Pass. Calculated host at all five angles |
| Continuously moving assembly and interface flux | Pending |
| Production transient, convergence and load validation | Blocked |

No transport equations were advanced, no coefficients were changed in Flusim and no new vehicle performance is claimed. The static results apply to the benchmark geometry only.

[Neutral comparison](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53291328314) · [Angle tests](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53292080404) · [Small-angle repeat](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53292409308) · [Cell records by angle](poseFailures34.csv) · [Machine-readable evidence](evidence34.json)

## Neutral commissioning results

The [assembled OpenFOAM comparison](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53291328314) passed for both interpolation methods. Both used the same sealed mesh, SHA-256 `ea0f5aa18041d92e8e10934b4fefcafd95628c193d3a64f917e6b712943cfeaf`. The [standard input grid](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53282148322) was reused with its checksum verified. The focused hull and control collars were regenerated.

| Final metric | Inverse distance | Volume weighting |
|---|---:|---:|
| First background ring | 4,063 | 3,729 |
| Second background ring | 4,696 | 4,329 |
| Control fringe | 8,880 | 8,880 |
| Next control layer | 8,880 | 8,880 |
| Total cell centres covered in both directions | 26,519 | 25,818 |
| Missing calculated hosts | 0 | 0 |
| Incorrect first or second layer states | 0 | 0 |
| Receiver rows with positive weight on the containing calculated cell | 12,943 / 12,943 | 12,609 / 12,609 |
| Control cells blanked | 0 | 0 |
| Hull-wall or outer-boundary cells lost | 0 | 0 |
| Background cells blanked by the cut | 7,130 | 6,511 |
| Maximum absolute error in weight sum | 4.44 × 10⁻¹⁶ | 8.88 × 10⁻¹⁶ |

The two methods cut the background differently. The measurements count distinct positions within each method. They cannot be added as independent validation cases. The inverse-distance trace has **zero** uncovered faces and no missing candidates in either ring after hole filling. For volume weighting, the direct check uses the final native cut. Intermediate inverse-distance-style debug fields were unavailable.

OpenFOAM `checkMesh -allGeometry -allTopology` passed with five regions, zero concave or warped face warnings, maximum non-orthogonality 63.8702°, maximum skewness 2.83653, minimum determinant 0.00117036, minimum face weight 0.0527937 and minimum volume ratio 0.0477801. The determinant and weight have limited margin over the project minima of 0.001 and 0.05. Both maps place the corrected elevator witness in calculated cell 1752750.

### Transfer accuracy

[The affine-field check](accuracy34.py) uses each exported interpolation row once to recover three linear fields, x, y and z, from the donors' volume centres. Errors are Euclidean lengths of the reconstructed position minus the true receiver position. The **same 8,880 control receivers** give a like-for-like comparison. The background population changes with the cut.

| Receiver set | Inverse distance RMS | Volume weighting RMS |
|---|---:|---:|
| Rudder | 5.674 mm | 4.155 mm |
| Elevator | 6.746 mm | 4.615 mm |
| Port aileron | 6.022 mm | 4.092 mm |
| Starboard aileron | 6.022 mm | 4.092 mm |
| All control receivers | **6.023 mm** | **4.211 mm** |
| All receivers, including different background cuts | 6.105 mm | 4.428 mm |

Volume weighting reduces the common control RMS by 30.1%. It uses calculated inputs throughout. For inverse distance, 35 rows also use interpolated inputs with a peak combined weight of 28.73%. Every row still has a positive weight on a calculated host. The maximum individual error across all receivers is slightly larger for volume weighting, 17.65 mm versus 17.31 mm. These are single-application numerical errors in a manufactured test field. They do not measure vehicle position error, flow accuracy or force error.

## Static deflection tests

The [four-angle run](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53292080404) used a separate grid for every signed rotation. The first +0.092° job stopped because its regenerated neutral mesh did not match the required checksum. The exact source of that difference is undetermined. The [single-angle repeat](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53292409308) reproduced the original digest and proceeded. No result from a mismatched parent is included. Future builds archive the hull coordinates as well as the four control blocks.

Each snapshot rotates all four collars together by the same command about their respective signed axes. The elevator test point follows its hinge. Independent combinations of control angles and the intervening positions remain untested.

| Deflection | Volume-weighted centres covered | Volume-weighted receiver rows | Inverse-distance centres with no calculated host | Inverse-distance cells with wrong layer state |
|---|---:|---:|---:|---:|
| −5° | 25,673 / 25,673 | 12,541 | 14 | 142 |
| −0.092° | 25,812 / 25,812 | 12,606 | 0 | 2 |
| 0° | 25,818 / 25,818 | 12,609 | 0 | 0 |
| +0.092° | 25,824 / 25,824 | 12,612 | 0 | 26 |
| +5° | 26,075 / 26,075 | 12,737 | 8 | 258 |

Across these five samples volume weighting passed all 129,202 centre checks. Each of the 63,105 receiver rows used the enclosing calculated cell and none used interpolated inputs. The counts include repeats of positions across the different snapshots. The estimated hull-box screen matched the number of control cells actually blanked by inverse distance at each angle.

The comparison jobs show **failure** for each nonzero deflection because they require both methods to pass. At −0.092°, inverse distance changed elevator cell 1760561 from receiver to hole and 1760560 from calculated to receiver. At +0.092°, it shifted 13 columns. The native weights alone would have accepted both cases. At the two extremes the cut also exposed genuine second-layer gaps. The [450 affected cell and angle records](poseFailures34.csv) include each centre, layer, status, containing donor, independent trilinear mismatch and initial gap flag. A flag on an initial ring need not imply a receiver weight error.

[The evidence check](verify34.py) rejects missing angles, repeated meshes, changed parents, incomplete rings and non-calculated volume inputs. The next method for a moving-grid test is **cellVolumeWeight**. Inverse distance remains a comparison case. A successful static method does not override the failed comparison or open the full solver gate.

## Isolated hull and control checks

The [first isolated run](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53291522543) completed four OpenFOAM probes with exit status zero. A local variable named `stages` shadowed the stage-reading function in the Python review. The job failed before the intermediate masks were saved. The original exported final masks, weights, coverage files and native mesh logs were independently read back against the parent geometry.

| Isolated control on the same hull | Receiver rows with calculated host | Centres across both layers | Background holes | Missing calculated hosts |
|---|---:|---:|---:|---:|
| Rudder | 4,668 | 9,510 | 1,715 | 0 |
| Elevator | 3,015 | 6,229 | 3,503 | 0 |
| Port aileron | 2,630 | 5,390 | 956 | 0 |
| Starboard aileron | 2,630 | 5,390 | 956 | 0 |

After the name collision was fixed, the [isolated rerun](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53292721761) passed on all four pair meshes. Each pair reproduced the earlier mesh checksum and receiver count. The repeat recovered the intermediate fields and showed zero broken faces and no initial gaps in either ring. These are independent checks of inverse distance at neutral. The volume-weighted checks used the full five-region grid.

## What failed in Adaptive33

The [replay of the original focused grid](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53287919350) recorded the complete native cut, the candidate count field and the final mask. OpenFOAM v2606 first marked 6,228 background cells as holes. After filling the isolated regions this rose to 7,351. After interpolation it reached 1,661,270 out of 1,665,792. All 23,136 hull-wall cells and all 23,136 outer cells were lost.

The original STL-only geometric screen looked just outside the solid. The actual native cut extended farther. Its first exterior ring contained 1,313 cell centres without a donor. The second ring contained another 4,012. More than one face can reach the same exterior cell.

| Control | Cut faces with no candidate on the outside | First ring uncovered | Second ring uncovered |
|---|---:|---:|---:|
| Rudder | 330 | 318 / 1,224 | 1,300 / 1,398 |
| Elevator | 802 | 571 / 1,502 | 1,212 / 1,698 |
| Port aileron | 233 | 212 / 698 | 750 / 828 |
| Starboard aileron | 233 | 212 / 698 | 750 / 828 |

[The 1,598 affected faces](firstBreaks34.csv) are indexed by the two adjoining native cell IDs. The coordinates are their volume centres in metres, in the original body frame. IDs start at zero and apply only to the replayed focused grid. The two path flags each require a continuous radial sequence of exterior cells with zero initial candidates ending as holes. A zero flag does not exclude a winding path. The list identifies the first unprotected face along each local crossing, without claiming a chronological ordering of simultaneous events.

For example, rudder cell 1367585 shares a face with exterior cell 1367513. The latter has no donor and a continuous uncovered path to both the hull and the outer boundary. The [two-ring list](uncoveredRings34.csv) gives the 5,325 distinct exterior cells without a candidate, including all 4,012 second-ring cells. The original mesh SHA-256 is `660473498840d4b2ef8c6e5a94e448f9d34fe167af29491c7c86bac5c9efefbc`.

## Collar construction

The background is the same focused 72-layer hull O-grid. This retains the same positions and numbering for the background and isolates the change in control grids. The first ten layers on each appendage provide the starting geometry. Smoothed outward extrusion grows extra layers along the surface normals. Clearance limits taper the growth toward the hull. Radial spacing is redistributed in narrow columns. Local optimisation holds both fitted wall and outer collar nodes fixed.

| Control | Starting layers | Final layers | Nominal reach in open water |
|---|---:|---:|---:|
| Rudder | 10 | 19 | 78 mm |
| Elevator | 10 | 21 | 75 mm |
| Each aileron | 10 | 20 | 68 mm |

The complete neutral grid contains 1,841,472 cells, including 175,680 in the four control grids. This is below the 4.8 million cell budget. The test is specific to the neutral, zero-RPM survey benchmark. The configured tow speed is 1.5 m/s. No velocity or pressure equation is advanced by these mesh probes.

## First collar trial

The [first assembled trial](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53288821458) passed native mesh checks and removed every first-ring and second-ring candidate gap in the background. Final hole count stayed at 7,357, identical to the count after initial filling. Both protected hull boundaries remained fully active. All 13,322 interpolation rows had a positive contribution from a calculated cell in another region.

The trial nevertheless failed. Native hole cutting reached inside 143 rudder and 174 elevator columns beyond the original allowance. In a separate reconstruction using the final mask, three first-ring and 20 second-ring background centres lacked a calculated rudder cell containing the point. [Their IDs and coordinates](firstCollarMisses34.csv) are retained. In addition, rotating the first elevator collar to +5° around its hinge put 31 outer vertices inside the source hull. That test concerns mesh clearance, not a collision of the physical elevator.

## Elevator correction

The affected background centre near (−0.744632, −0.046849, −0.167535) m was in the fluid according to the source triangles and inside the original fitted quadrilateral wall. At fixed x and y, the fitted height differed from the STL by 47.448 μm. A chordwise refit followed by projection onto the unchanged STL reduced the vertical discrepancy to 0.363 μm. The earlier 31.75 μm and 15.45 μm measurements used closest distances from the test centre, so they differ slightly from the vertical measurement.

The revised fit adjusts a neighbourhood of 26 vertices and checks 38 faces. The optimiser uses a 5 × 5 sampling grid per face. The check uses a 9 × 9 grid, with 3,078 points in total. The RMS vertical deviation falls from 137.74 to 119.31 μm, with mean absolute error falling from 97.33 to 81.70 μm. Peak vertical error remains about 0.77 mm elsewhere on this patch. These figures describe the stated patch only. The index and control geometry are specific to this benchmark.

The revised elevator growth uses the most restrictive clearance of −5°, neutral and +5° at each step. The entire outer vertex set is then checked against the source hull at −5°, −2.5°, 0°, +2.5° and +5° for each control using its supplied hinge and signed axis. The reported radial margin follows rays from the hull origin. It is not a minimum Euclidean clearance or a continuous collision test.

## Locating the last cell errors

Moving the inverse-distance search from 2 mm to 1 mm changed the filled cut to 7,130 hull cells. The background had complete **initial** coverage. Once the stencils were built, 368 rudder cells and 297 elevator cells had been blanked. Two second-ring background centres lacked a calculated rudder cell.

| Background cell | Body-frame centre in m | Containing calculated rudder cell after repair |
|---:|---|---:|
| 1378011 | (−0.838751, −0.003457, 0.126778) | 1715703 |
| 1381325 | (−0.822148, −0.018563, 0.130324) | 1716102 |

The [first comparison](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53289486351) stopped in the volume-weighting method with a floating-point exception in `cellVolumeWeight::update`. The [retest with volume debug output disabled](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53290275033) used the same mesh digest and succeeded for volume weighting. The exact cause of the debug crash has not been established. Inverse distance still failed that retest. This earlier job accepted either method. New comparison runs require both requested methods to pass.

The repair raises or lowers the **mesh** at each root to clear the highest occupied hull search voxel under the complete projected cell footprint. It adds 0.16 mm to that envelope and tapers displacement to zero on the physical wall. The source hull and foil triangles are unchanged. Neither hole donors nor extrapolated points count as solved coverage.

On the [first run with the clearance envelope](https://github.com/Soham-Banerjee-web/fluidein-website/actions/runs/53290673701), both missing rudder positions had donors, and all 12,943 weight rows passed. The two-layer test still rejected one elevator column. Smoothing changed the projected extent of a cell even though the outer vertices stayed pinned. Cell 1751090 became a hole and cell 1751089 took over as the receiver. The repair now checks the envelope **after** smoothing, applies the smallest remaining tapered correction where needed and repeats the cell, wall, clearance and native geometry tests. The largest additional movement in this case was 1.00 mm.

The [native failure table](activeFailures34.csv) includes all 813 cell records with a missing calculated donor or an unexpected type from these two audits. Each row is tied to its run. Native states 0, 1 and 2 denote calculated, interpolated and blanked. A donor ID of −1 indicates no calculated host. The calculated cell enclosing a point is a coverage witness. The interpolation stencil may include several weighted cells.

## How the two-layer check works

1. Find the first and second rings by traversing shared faces outward from the final background hole set. On every control, test each outermost cell and its next neighbour toward the wall.
2. Require the first ring to be interpolated and the second to be calculated. Require a calculated cell in the opposing grid enclosing **every** centre in both rings. This provides one interpolation layer with one additional covered layer.
3. Check containment twice, using OpenFOAM cell tetrahedra and a separate trilinear hexahedral inversion with volume centroids. Check each control against its own region on the background side. A nearest-centre match alone cannot pass.
4. Check every actual receiver row for valid addresses, finite weights, non-negativity within 10⁻¹², a sum within 10⁻⁸ of unity, no contribution from holes and a positive contribution from a calculated cell across the interface. Keep every physical wall and outer-boundary cell calculated.
5. Reject missing maps, changed mesh digests, unclassified cells, unexpected front positions or lost control columns. Check the original elevator witness inside a calculated cell on the final mesh.

## What must pass before a transient benchmark

Run a short moving-grid qualification with volume weighting, beginning with each hinge independently, then combined motion. Check the donor masks and physical boundaries at every update, including reversals. Compare integrated flux through the interface and net domain continuity, test constant-field preservation and check for pressure or force spikes when cells change state. A passing snapshot cannot establish these properties between samples.

The estimated neutral wall distance in viscous units ranges from 9.54 to 68.42 on the elevator. Actual vehicle y+ needs a flow solution. The isolated wall-channel tests cannot substitute for that check. The existing production mesh and commissioning requirements remain in place. Full transient runs, time-step and mesh convergence, and experimental comparisons follow only after the required commissioning checks pass.

## Reproducing the checks

On the CFD validation branch the following commit markers are isolated from the production solver. For new work, use a fresh run and its own artifacts.

| Marker | Effect |
|---|---|
| `[checks-only]` | Run the regression suite |
| `[adaptive34]` | Generate a fresh standard parent, build the refined collars, audit both assembled methods and repeat all four isolated inverse-distance pairs |
| `[compare34]` | Explicit alias for the same strict comparison |
| `[poses34:standardRun:neutralRun]` | Insert numeric run IDs to test all four static deflections against a qualified neutral mesh |
| `[poses34:standardRun:neutralRun:0.092]` | Repeat one selected angle only |
| `[poses34:standardRun:neutralRun:0]` | Reproduce a verified neutral grid and repeat the isolated pair tests without rerunning the optimiser |

For a new comparison, both numeric IDs may refer to the same successful comparison run. The snapshot step loads the standard connectivity, checks the source, restores the archived coordinates and requires an exact mesh digest before any rotation. The signed angle is applied about each specified hinge. Every cell ID in a trace uses the numbering of its own geometry. Coordinates in the tables are in metres. The temporary diagnostic index 1 is used for mask export only. No physical time integration takes place.

The main evidence is [evidence34.json](evidence34.json). The files exported by the workflow also include `native33.mask`, `native33.donors`, `native33.coverage`, `layers34.json`, `proof34.json` and per-case traces. GitHub run artifacts expire. The report, summaries and historical cell lists are retained on the branch. The full-coordinate archive was tested locally by restoring all five blocks and reversing each sampled rotation within 10⁻¹⁴ m.

The control collar dimensions, search lattice, hinge system and local elevator patch are specific to this benchmark. This does not qualify arbitrary uploaded GLB or FBX geometry. The Gmsh reconstructed-foil discrepancy and the production prism budget in [Adaptive33](ADAPTIVE33.md) are separate issues. No Gmsh job was cancelled or restarted.
