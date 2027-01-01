# Public survey AUV CFD benchmark (January 2027)

Scope: the existing public 2.30 m demonstration assembly. No custom or team measurements are included. This is a numerical comparison suite, not physical validation of a specific AUV.

- Steady OpenFOAM run 53174700910: 1.0, 1.5 and 2.0 m/s unpowered; powered trim and mixed controls at 1.5 m/s, 2° incidence, 2° sideslip and 800 rpm. Each of five points uses standard, fine and finer meshes, with ten-layer requested wall resolution. SST and bounded upwind are held constant. A successful Actions job can still contain a rejected numerical result.
- Transient recovery run 53174548631: four checkpoint chains from the original survey vehicle and three fixed-step segments for the finest isolated VP1304 model. Ignore the failed steady subjobs in this first run; the steady launcher was repaired and the replacement run is listed above.
- Startup run 53175060728: one shared fine-grid mesh and four short 30 ms startup tests, with different initial step/Courant controls. These do not average or release load coefficients.

To compare the steady artifacts, download each steady-* archive to its own directory under one folder. Run:

    python3 compare_flow15.py ./steady-artifacts --out review.json

The reducer requires matching assembly, conditions, mesh levels and individual numerical checks. It compares two adjacent grids, total and per-patch loads, matched neutral increments, wake velocity and turbulence intensity. It does not fill missing cases, publish a database or substitute predictions for measured data. If even one required comparison fails, exit 2 is returned and the report remains inconclusive. The existing independent SVA propeller wake experiment is distinct from the full vehicle. Complete time histories on a qualified mesh and experimental load and motion data are still necessary.

Workflow source for each run is retained at its own checkout commit, under .github/workflows/flusim-cfd.yml. Restart checkpoints must stay available while downstream jobs are queued.
