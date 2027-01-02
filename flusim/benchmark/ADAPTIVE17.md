# Adaptive18 public benchmark concavity recovery

The preceding commissioning job produced two reconstructed cores (~717k cells).
Both passed the conventional geometric checks but failed full checkMesh
with 41,665 and 41,634 concave cells respectively (~5.8%). No layers or
solver results were accepted. The source of those cells was not yet located.

This experiment preserves the public fixed-body test geometry and flow
conditions, existing clearance checks, wall resolution and hard mesh gates.
It separates castellation from snapping and retains strict mesh diagnostics,
including the cell/face sets and VTK exports where written by checkMesh.
The intermediate basic check must pass; an intermediate strict failure is
allowed to proceed to snapping only if concavity is the sole reported failure.
The snapped mesh and final layered mesh must pass the full strict checks.

Three bounded recipes test smoother level transitions (5–6 cells rather
than 3), reduced snap attraction, longer smoothing/solve iterations, and
consistent sharp-edge refinement at the requested local surface level instead
of an extra edge-only refinement spike. One fallback uses implicit feature
snapping; the gentler explicit recipe widens near-surface bands and existing
clearance-based boxes without changing the solids. These are proposed
corrections, not evidence of a converged mesh. All three preserve budgets.

Stage-local JSON records identify whether concavity was present before or
after snapping and after layer addition. Each rejected attempt retains
diagnostic logs and available spatial sets. Adaptive extrusion separately
budgets and retries layers on a qualified snapped core. A commissioning
success unlocks the remaining eight mesh jobs. Qualified meshes alone
reach the checkpointed steady solver; comparison rejects mixed recipes,
unresolved walls, non-converged cases and inconsistent wake evidence.

The workflow is intentionally bounded by runner and cell budgets. A failed
commissioning or convergence review requires a subsequent qualified study;
no result can be called mesh independent on this basis alone. Existing
transient time-step studies are unaffected. Full automatic arbitrary geometry
repair and feedback-driven field AMR remain unverified.
