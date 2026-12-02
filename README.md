# Smooth Leg Surface

**A reusable Python tool for reconstructing a smooth outer leg surface from scanned point-cloud data.**

The tool reads points, estimates the leg axis and centreline, fits and smooths the outer surface, fills small gaps by interpolation, optionally trims each end, and exports **STEP, STL and PLY** files. It also saves a preview, settings, geometry checks and a compact fitted-data file.

> [!NOTE]
> The result is an **outer surface with both ends open**, without an inner wall or wall thickness. This tool does **not** use Ball Pivoting. The STEP output is a cubic B-spline CAD surface, rather than thousands of independent triangular faces.

## Contents

- [First-time setup on Windows](#first-time-setup-on-windows)
- [Choose the cuts visually](#choose-the-cuts-visually)
- [Command-line controls](#command-line-controls)
- [Output files](#output-files)
- [Smoothing](#smoothing)
- [Input formats and units](#input-formats-and-units)
- [Checks and limitations](#checks-and-limitations)
- [Optional distance calculation](#optional-distance-calculation)
- [Validation](#validation)
- [Dependency references](#dependency-references)

## First-time setup on Windows

1. Install **64-bit Python 3.12** if it is not already installed.
2. Extract the tool folder. In File Explorer, open the folder containing `leg_shell.py` and `requirements.txt`.
3. Click the File Explorer address bar, type `cmd`, then press **Enter**.
4. In the Command Prompt window, run these commands **one line at a time**:

   ```bat
   py -3.12 -m venv .venv
   .venv\Scripts\python.exe -m pip install --upgrade pip
   .venv\Scripts\python.exe -m pip install -r requirements.txt
   ```

No SolidWorks, MeshLab, FreeCAD or paid CAD licence is required to run the tool. **CadQuery/OpenCascade** provides the CAD surface export. Setup downloads packages; reconstruction runs locally on your computer.

## Choose the cuts visually

1. Double-click **`Run_Interactive.bat`**.
2. Choose your **ASC or PLY** file in the file picker.
3. Wait for the fitting process and selection window to appear.
4. Rotate the point cloud with the mouse if needed.
5. Move **Remove from A (mm)** to remove more or less of the first end.
6. Move **Remove from B (mm)** to remove more or less of the other end.
7. Review the retained region and cut positions.
8. Click **Export STEP / STL / PLY** when the region looks correct.
9. Find the exported files inside the tool's **`results`** folder, in a dated subfolder.

### Selection colours

| Display | Meaning |
| --- | --- |
| **Blue points** | Region retained in the output. |
| **Grey points** | Regions removed from the output. |
| **Orange rings** | The two cut positions. |

Each end is independently adjustable. The displayed retained length updates as you change either value. Closing the window cancels the export, and overlapping cuts are rejected. The GUI makes transverse open cuts without adding caps.

> [!NOTE]
> For the example scan **`finalscan.asc`**, end **A** is the knee/top side and end **B** is the foot side. New scans may have a different anatomical orientation. A/B identify geometric ends; the tool does not automatically recognise the knee or foot.

You can also drag a point-cloud file onto `Run_Interactive.bat`, or launch the selection window from Command Prompt:

```bat
.venv\Scripts\python.exe leg_shell.py "C:\Scans\finalscan.asc" --interactive --output my_result
```

The initial slider positions remove **22%** of the long-axis range at A and **16%** at B. These are starting positions for review, rather than anatomical measurements.

## Command-line controls

### Set each end cut independently

To reproduce the included initial trimmed model, copy `finalscan.asc` next to the script and run:

```bat
.venv\Scripts\python.exe leg_shell.py finalscan.asc --cut-start 140 --cut-end 100 --name Leg_Trimmed --output trimmed_result
```

| Option | Effect in this example |
| --- | --- |
| `--cut-start 140` | Removes 140 mm from end A, the knee/top side for this file. |
| `--cut-end 100` | Removes 100 mm from end B, the foot side for this file. |
| `--name Leg_Trimmed` | Sets the output filename stem. |
| `--output trimmed_result` | Sets the output folder. |

Increasing either cut value removes more from that end. Decreasing it keeps more. These cuts retain approximately **370.993 mm** along the fitted long axis, assuming the source coordinates are in millimetres.

### Adjust the specified cuts visually

Add **`--interactive`** to open the selection window with the sliders starting at the specified values:

```bat
.venv\Scripts\python.exe leg_shell.py finalscan.asc --cut-start 140 --cut-end 100 --interactive --output adjusted_result
```

### Keep the original scan extent

Use no cut options to preserve the original extent with its uneven open ends:

```bat
.venv\Scripts\python.exe leg_shell.py finalscan.asc --output full_result
```

### Keep a fixed axial length

```bat
.venv\Scripts\python.exe leg_shell.py finalscan.asc --keep-length 300 --center-fraction 0.5 --output length_300
```

Here, **300 mm** is axial distance, rather than distance along the curved skin or centreline. `--center-fraction 0.5` centres the retained region on the full scan's long-axis extent.

Another mode is `--trim-fractions 0.22 0.84`, which keeps the region from **22% to 84%** of that extent.

Use **only one trimming mode per command**. Choose a new output folder, or deliberately add `--overwrite` to replace an earlier generated result. The source input is never edited.

## Output files

| File ending | Contents |
| --- | --- |
| `.step` | One periodic cubic B-spline CAD surface; open in SolidWorks as a surface body. |
| `.stl` | Triangular surface mesh sampled from the CAD surface. |
| `.ply` | The same mesh for MeshLab or other processing. |
| `_Preview.png` | Scan, chosen cuts and output in two views. |
| `_Settings.json` | Source hash, smoothing values, cuts, axis/planes, package versions and checks. |
| `_Fit.npz` | Compact numerical fitted-data checkpoint for technical inspection. |
| `_Notes.txt` | Units and geometry notes. |

The imported STEP has no SolidWorks sketch or feature history. You can save the imported surface as **SLDPRT**. The tool does not add printing thickness or fit clearance.

## Smoothing

The defaults closely match the previous reconstruction. To increase smoothing:

```bat
.venv\Scripts\python.exe leg_shell.py finalscan.asc --cut-start 140 --cut-end 100 --smooth-length 4 --smooth-angle 3 --output smoother_result
```

| Option | Meaning | Default |
| --- | --- | --- |
| `--smooth-length` | Gaussian sigma along the leg, in mm. | `2.75` |
| `--smooth-angle` | Gaussian sigma around the leg, in degrees. | `1.8` |

Larger values remove more detail. Hole interiors are estimated, rather than measured.

For all available options, run:

```bat
python leg_shell.py --help
```

## Input formats and units

### Supported inputs

| Format | Required data |
| --- | --- |
| **ASC / XYZ / TXT** | Numeric data with X, Y and Z in the first three columns. Additional normal/colour columns are ignored. Lines beginning with `#` are comments. |
| **CSV** | Comma-separated X, Y and Z in the first three columns. |
| **PLY** | ASCII or binary PLY with vertex properties named `x`, `y` and `z`. |

Use `--skiprows 1` for one header line, or `--delimiter ";"` for semicolon-separated data. PLY is convenient, but the supplied ASC is already suitable.

### Units and scaling

- Output assumes **millimetres**.
- Use `--scale 1000` for input in metres, or `--scale 10` for input in centimetres.
- Scan files do not reliably declare units: **check a known dimension**.
- Original position and orientation are retained after any requested unit conversion.
- End offsets are measured inward from the extremes of the projected scan axis, rather than an automatically detected knee or ankle landmark.
- Cut values depend on the source file's extent and should not be transferred blindly to another scan.

## Checks and limitations

### Geometry checks

The script checks CAD shape validity, reimports the STEP, and verifies that the mesh has:

- One connected component.
- Two open boundary loops.
- No non-manifold edges.
- No zero-area triangles.

It does not claim a complete self-intersection proof.

### Suitable scan geometry

The method is designed for a **fairly straight, approximately tubular leg** with points around its circumference. It models one outer radius per direction at each section.

Strongly bent legs, overlapping limbs, deep undercuts, large missing sides, separate objects or incorrect units need manual review and can produce an unsuitable reconstruction.

> [!IMPORTANT]
> Small gaps can be estimated. Missing anatomy cannot be recovered reliably.

## Optional distance calculation

The optional input-point-to-mesh distance calculation uses **Open3D**:

```bat
.venv\Scripts\python.exe -m pip install -r requirements-optional.txt
.venv\Scripts\python.exe leg_shell.py finalscan.asc --cut-start 140 --cut-end 100 --distance-check --output checked_result
```

With cuts, only input points inside the retained interval are compared. These distances assess agreement with the source, rather than scanner accuracy or clinical fit.

Without `--distance-check`, the settings explicitly record that distances were not computed. Geometric checks run in either case.

## Validation

The tool was tested with the supplied **239,097-point ASC**, including full and trimmed reconstruction.

The automated checks also:

- Use a known cylindrical surface with a missing patch.
- Verify independently adjustable cut controls.
- Reject invalid cuts.
- Check ASC unit conversion and PLY/STL output.

Run the tests with:

```bat
.venv\Scripts\python.exe -m unittest discover -s . -p test_leg_shell.py -v
```

The calculation was executed on **Linux with Python 3.12**. The Windows launcher and installation commands are supplied for Windows use; they have not been run on Windows. Matplotlib's slider/button event handling was tested with a headless canvas.

## Dependency references

- [CadQuery installation documentation](https://cadquery.readthedocs.io/en/stable/installation.html)
- [plyfile on PyPI](https://pypi.org/project/plyfile/)
