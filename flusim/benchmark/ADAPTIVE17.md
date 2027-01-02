# Adaptive19: spatially diagnosed topology recovery

Study 53245908107 showed 50,333/53,171/50,330 concave cells before snapping and
34,202/34,963/33,793 after snapping. VTK diagnostic polygon analysis found 100%
axis alignment before snapping, 12.66–13.15% non-quadrilateral polygons, and
92.42–93.14% of face centroids in the longitudinal body region [-1.2,1.2] m.
These are diagnostic faces, not independent cell counts. This supports but does
not prove octree transition causation; the prior exports lack full addressing.

New topology19 audit associates reconstructed defective-cell labels with
rank-resolved cellLevel/cellProcAddressing and reconstructed owner/neighbour
adjacency. It explicitly reports unavailable evidence if fields cannot be read.
Two new recipes double background resolution uniformly and reduce all octree
levels by one, preserving specified physical hull/appendage/wake/gap spacing.
They use different transition widths and snapping methods. The strict core and
layer quality gates are unchanged. The rudder-safe trial uses ten requested
layers and smaller growth, more smoothing and restricted thickness limits;
achieved coverage remains mandatory. A failed commissioning launches an
independent Gmsh conforming tetrahedral topology pilot using the same solids
and farfield. This is deliberately not a prism-resolved CFD benchmark.

Continuation jobs may only skip resuming a checkpoint if identity, completion,
mesh, wall treatment and convergence evidence all match an accepted final
result. Missing/invalid checkpoints without such evidence fail. Historical
workflow executions remain unchanged. No unqualified loads are published.
