Adaptive28 commissioning experiments

The hull pilot uses the existing six-sector O-grid at three resolutions. For each named control surface, the section pilot intersects its STL at midspan and builds a wake-cut C-grid. Section coordinates are local, with downstream positive x. The 3D junction is a separate two-block O-grid construction with shared nodes. Its separator and block dimensions are specific to this benchmark. All of these outer surfaces are artificial and cannot supply vehicle loads.

The TetGen 1.6 diagnostic build omits two internal optimization calls at a pinned revision. Its output must still pass independent topology, interface, transition and OpenFOAM checks. The system and double-Y variants remain negative controls. The full vehicle solver still uses the existing hybrid mesh only after isolated and full geometry checks. The structured blocks are not a finished far-field assembly.

The plate dictionary includes freestreamValue. Airfoil trials resample NASA wall coordinates on a new C-grid. Their experimental tolerances and steady force drift screen remain independent of the vehicle. The rotating overlap test uses manufactured fields only. It is not a moving-body CFD solve or a propeller experiment. No wall model, overset, experimental coefficients or new vehicle loads are released to production.
