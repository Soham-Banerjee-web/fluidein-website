# Adaptive20 engineering commissioning (public civilian survey benchmark)

Adaptive19 reconstructed native topology established 100% of castellation
concave cells and 99.20–99.36% of snapped concave cells adjacent to
refinement-level transitions. Adaptive20 abandons repeated octree retries
for the primary study. topology19.py now parses ASCII cellSet payloads even
with binary FoamFile headers (observed OpenCFD v2606 format).

Alternative pilots are independent: structured annular O-grid cylinder,
conforming TetGen PLC on synthetic closed NACA foil/axisymmetric hull and
the original public survey assembly, Gmsh with exact STL welding/winding
repair, a hybrid prism-PLC foil, and polyDualMesh on an imported tet core.
These are topology tests, not experimental CFD validation. Exact duplicate
vertices/triangles and winding may be repaired without moving geometry;
open, disconnected, degenerate or nonmanifold surfaces are rejected.
Geometry-changing repairs need approval. General uploaded-model CAD repair,
automatic block topology synthesis and browser integration are not claimed.

Hybrid commissioning builds 10 prism layers with shared nodes, constrained
outward directions, signed-volume tests and clearance bounds. TetGen -Y
must preserve every interface facet and node. OpenFOAM import must match
counts, names, prism classification, mesh digest, projected stack thickness,
strict checkMesh, nonorthogonality and skew limits. The prior local
elevator inversion was eliminated with the constrained-normal calculation.
The live tet/CFD gate remains required; no artificial snappy logs or missing
checkpoint success. Powered cases also retain actuator-resolution checks.

If hybrid commissioning passes, fourteen additional mesh cases (five
conditions times three grids including commissioning) proceed. Solver
segments and reviews require qualified proof. Spatial GCI is a screen
using cell-count spacing, reports unavailable for nonmonotonic sequences,
and never releases a database. Temporal study compares four fixed steps
on the same qualified unpowered standard mesh for 0.016 s startup,
not full mission time-step independence. Missing or nonconverged samples
fail the review; longer transient and further refinement require follow-up.
No past jobs are cancelled and no production physics are modified.
