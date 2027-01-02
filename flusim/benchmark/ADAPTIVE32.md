# Adaptive32 hull and rudder overlap

The survey benchmark pilot cuts a local water domain from the hull STL and builds a separate sliding rudder region. It tests the gap for the neutral rudder rotating at 0.5 rad/s and fixed deflections of −5° and +5°. The 32 steps at 0.0001 s cover 3.2 ms of laminar startup. This cannot establish converged hydrodynamic loads or qualify an uploaded vehicle.

## Geometry and reference frame

The benchmark supplies the neutral STL gap witness, hinge, +z rotation axis, water density, kinematic viscosity and 1.5 m/s tow speed. The hinge used by the survey model lies 58.5 mm forward of the bounding-box centre. The prescribed velocity points in the negative x direction. The rotation origin and force moment reference are identical. Unsupported axes and pre-deflected input fail before case generation.

The root24 grid uses 110 × 54 × 94 background cells with vertical levels following the hull. The wall-normal target is 0.8 mm. The donor region has six radial layers on each of 3,456 rudder faces. The smooth taper restricts the extrusion near the root while maintaining the sampled solid surface. The generator rejects inverted cells and checks at least 2 mm of nodal clearance at the start, midpoint and end of a moving case. The physical mesh has 579,096 cells. The search lattice stays at 320 × 116 × 320. The older spacing field is a nominal CLI input. Actual ranges are recorded in physical32.json.

## How to read a run

- **physical32.json** records the hinge, grid, volume tests, gap probes and sampled fringe clearance. Nodal sampling does not prove continuous collision clearance.
- **preflight31.json** records the one-step count check. The full trace begins again at zero with a clean loads folder.
- **mask32.json** checks six-neighbour water connectivity, exterior and hull coverage, both directions of interpolation, agreement with native classifications and the nine background columns nearest the moving gap witness. Each rudder column must transfer on its outer layer or immediately inside a clipped outer cell. Each witness column requires four or more active background layers and at least two solved layers before interpolation.
- **linear32-full.json** checks both pressure corrections and all three velocity solves at each time. The limits remain 1e−7 for pressure and 1e−8 for velocity. The peak Courant number is recorded. A time-step study is still required.
- **audit31.json** checks force and moment samples, continuity, late startup jumps and cell totals. The raw OpenFOAM masks show which cells receive interpolation. They do not certify each donor weight or flux transfer.
- **junction32.json** replays the raw outputs and requires exactly one compatible result for every requested pose. Any incomplete artifact or failed numerical check blocks advancement.

## Workflow isolation

On the validation branch, use the following commit markers to limit the run.

| Marker | Jobs |
| --- | --- |
| [checks-only] | Regression suite |
| [overlap-only] | Regression suite, three local junction pilots and independent replay |
| [audit32:RUN_ID] | Replay one existing run in this repository, with no commissioning permission |
| [gmsh-only] | Independent Gmsh diagnostic on the locked foil |
| [component-only] | Structured component and isolated rudder checks |

An ordinary push runs the gated qualification workflow. Full-domain mesh commissioning requires the current junction review, the native overset test, the fixed coupons, all structured component checks, isolated rudder pilots and a qualified conforming hybrid builder. Only successful full-domain commissioning enables the spatial, temporal and AUV solver jobs. The Gmsh fixture runs independently and cannot release a vehicle mesh.
