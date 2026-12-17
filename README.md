# Rover Rim Design Sweep

Abaqus finite-element code for the paper *Environment-conditioned mobility for transient robotic deployment* (S. Lee, D. T. Farrell, E. Challita, K. Bertoldi, R. J. Wood, submitted, 2026).

## Repository contents

```
simulation/
├── abaqus/abaqus_rim_class.py            # Rim model: geometry, materials, mesh, contact, rubber band pre-strain, job, exporting functions 
├── materials/
│   ├── basswood_veneer.py                # Linear-elastic veneer (E is overwritten per hydration time, see below)
│   └── rubber_band.py                    # Neo-Hookean band, C10 = 0.333 MPa
└── sampling/sweep_displacement/
    └── abaqusRun.py                      # Runs the parameter sweep (the file to run)
example_output/                           # Output of the demo case below, for comparison
```

Units system is defined in are mm, N and MPa throughout.

## 1. System requirements

| | Version |
|---|---|
| Abaqus/CAE (Standard solver) | 2025. Needs a valid Abaqus licence. |
| Python | Abaqus's own bundled Python and NumPy. You don't need a separate Python install. |
| Operating system | Windows 11. |

**Tested on:** Abaqus/CAE 2025 on Windows 11 Home, with an Intel Core Ultra 7 255H and 32 GB RAM.

**Hardware:** No special hardware is needed. Each job runs on one CPU core.

## 2. Installation guide

1. Install Abaqus 2025 and set up its licence by following the Dassault Systèmes instructions.
2. Clone this repository:
   ```
   git clone https://github.com/bertoldi-collab/rover_rim_design_sweep.git
   ```
3. Open Abaqus 2025 in sampling/sweep_displacement/. Use File->Run Script and sleect abaqusRun.py   

Total install time taking approximately 30-60 minutes.

**Expected output** (written under `simulation/sampling/sweep_displacement/results/`):

```
results/wood_0.300mm/
├── no_rubber/hydration_7min/actuation.csv                      # rim with no band
└── rubber_thickness_0.300mm/hydration_7min/ep_a_0.40/
    ├── Job.odb                                                 # Abaqus results database
    └── actuation.csv                                           # force-displacement curve
```

Each `actuation.csv` has the columns `Time, U1, U2, RF1, RF2`. These are the displacement (mm) and reaction force (N) at the rim mid-point, in x and y. The mid-point is pushed 25 mm inward along 45°, so the last row should show `U1 = U2 ≈ -17.68 mm`. The script should end with `Finished with 0 errors`. Check your result against the files in `example_output/`. Normal run time of <5 mins for each individual sample.

## 4. Instructions for use

All sweep settings are at the top of `abaqusRun.py`:

| Variable | Meaning | Value used in the paper |
|---|---|---|
| `tasks` | List of `(veneer thickness mm, hydration time min, run band-free reference)` | 0.15 and 0.30 mm; 0, 1, 3, 7 min |
| `hydration_E_table` | Veneer Young's modulus (MPa) at each hydration time | 11470.38, 9165.85, 5206.06, 4326.80 |
| `eps` | Band pre-strain | 0.10, 0.20, 0.30, 0.40 |
| `thicknesses` | Band thickness (mm) | 8 values from 0.15 to 0.50 |
| `radius`, `beam_width` | Rim radius and width (mm) | 62.5, 5.0 |
| `arc_start_deg`, `arc_total_deg` | Where the band starts on the arc, and how far it reaches | 24.75°, 40.5° |
| `max_inward_actuation_mm` | How far the mid-point is pushed inward | 25 |

To model a different veneer or band, edit the files in `simulation/materials/`. Remember that `abaqusRun.py` replaces the veneer's `E` with the value from `hydration_E_table`.

## License

MIT.

## Citation

Full reference will be added here once published.
