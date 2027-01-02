# Adaptive23 — conditioned mesh experiments

- Weighted graph-Laplace (elliptic relaxation) on conforming structured sectors, frozen wall/farfield and all-corner Jacobian plus monotone centroid face-angle guard. It is not a full curvilinear PDE solver or qualified grid.
- Two manufactured planar prism fixtures, identical first layer and growth with different panel sizes; isolates numerical cell-conditioning effects from geometry. Results are topology diagnostics only.
- Per-vertex prism columns: local edge/normal-turn constraint and bounded growth, unchanged first height, physical clearance cap, shared topology and signed prism partitions. Heuristic conflicts are recorded; they do not waive OpenFOAM checks. Layer-commissioning pilot is separate and must pass before a full AUV commissioning mesh is attempted.
- Local tetra optimization now scored using internal-face angle, interpolation, volume ratio and area-weighted determinant proxies. Candidate discarded if any listed count regresses. Multi-boundary cell repair extended to pure tetra wall cells while retaining original boundary triangles.
- Gmsh relocation is accepted only if the original tagged triangle geometry is unchanged and numerical proxy counts do not worsen; subsequent multi-boundary repair and strict imported quality gate. Gmsh remains topology-only pending wall layer qualification.
- Existing commissioned-mesh and checkpoint gates unchanged; no production deployment or experimental-validation claim.
