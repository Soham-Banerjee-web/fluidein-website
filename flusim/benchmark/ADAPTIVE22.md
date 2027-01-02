# Adaptive22 — construction-first commissioning

Primary hypotheses from Adaptive21 spatial diagnostics: underconnected far-field edge/corner cells, excessively coarse surface panels relative to prism spacing, radial O-grid non-orthogonality, and discrete Gmsh surfaces without a valid fluid volume.

- Retain original far-field triangles and patch identity; replace multi-exterior-face corner/edge tetrahedra by volume-preserving four-tet subdivisions, auditing exact face incidence and signed volume. This is a repair candidate, not an established geometric or numerical improvement.
- Conforming longest-edge surface split preserves original STL triangles and interpolates original feasible extrusion normals. Bound outer prism growth, check all signed prism partitions and reject excessive estimated layer counts.
- Normal-guided structured hull pilot with backtracking and all-corner Jacobian checks; no claim of elliptic smoothing or grid convergence.
- Explicit exterior and cavity surface loops for Gmsh, retaining premeshed discrete faces; strict imported mesh check required.
- Automated VTP spatial attribution, and centroid-based finite-volume proxy metrics before/after corner repair, kept distinct from OpenFOAM quality. No acceptance threshold relaxed.
- Full-AUV commissioning alone unlocks existing spatial/time-step studies; no production change, older runs untouched.
