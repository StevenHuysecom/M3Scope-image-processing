# M3Scope image processing

MATLAB code for processing data from the **M³Scope**, a multiplane, multimodal widefield microscope. It handles both multiplane 3D data and standard 2D data. The pipeline covers:

- **Calibration**: plane positions, channel registration, super-resolution and z calibration, and rotational calibration
- **Per-channel analyses**:
  - 3D/2D single-particle tracking (translational and rotational)
  - Cell segmentation
  - Quantitative phase imaging
  - DDM, TICS and TARDIS
- **Downstream microrheology**: MSD, diffusion coefficients, viscosity and motion classification

The code builds on [BorisLouis/3D-image-processing](https://github.com/BorisLouis/3D-image-processing) (B. Louis, R. Camacho).

---

## Requirements

- MATLAB R2021a or newer. The GUIs use `uifigure`.
- Toolboxes: Image Processing, Optimization, Statistics and Machine Learning, Curve Fitting, and Parallel Computing (optional). `+CytosolSegNet` also needs the Deep Learning Toolbox.
- [Bio-Formats](https://www.openmicroscopy.org/bio-formats/downloads/). The MATLAB toolbox is included as `+bfmatlab` and `bioformats_package.jar`.

## Installation

```matlab
addpath(genpath('path\to\M3Scope-image-processing'))
```

`javaclasspath.txt` contains an absolute path to `bioformats_package.jar`. Edit it to point to the jar in your clone, or remove it and call `javaaddpath('path\to\bioformats_package.jar')` once per session.

---

## Data organisation

All `main*.m` scripts take `file.path` as a **parent folder**. Each subfolder of that folder holds one movie, and every subfolder is processed:

```
file.path/
├── 2DCal/            % calibration movies (one subfolder per stack)
├── mov1/  xxx.ome.tif
├── mov2/  xxx.ome.tif
└── ...
```

Supported extensions are `.ome.tif`, `.tif`, `.his`, `.lif`, `.spe` and `.mpg`. Results (`.mat`, figures) are written next to the data, in the movie subfolders or in `file.path`.

`info.runMethod = 'load'` reuses existing results if they are found. `'run'` forces a full re-analysis.

---

## Workflow

### 1. Calibrations

Run these in order. Only the plane calibration is mandatory for multiplane data.

| Script | Class | Purpose | Output |
|---|---|---|---|
| `mainPlaneCalibration.m` | `Core.MPPlaneCalibration` | Finds the 8 (2 cams × 4) planes, ROIs and their z positions, using a bead z-stack | 2D calibration in the `2DCal` folder. If `offTarget` is > 20 nm, check the alignment. |
| `main2DChannelCalibration.m` | `Core.Channel2DCalibration` | Registers the channels for single-plane 2D data (e.g. `.his`) | channel calibration |
| `mainSRCalibration.m` | `Core.SRCalibrationMultiModal` | Sub-pixel plane-to-plane registration (translation/rotation) for 3D localisation | SR calibration |
| `mainZCalibration.m` | `Core.ZCalibration` | Calibrates z from the PSF ellipticity. Only needed for `zMethod = 'PSFE'`. | z calibration |
| `mainRotCalibration.m` | `Core.TrackingExperimentRotational` | Calibrates intensity/amplitude for rotational tracking of Au bipyramids | `RotCalib.mat` |

### 2. Experiment analysis: `mainMultiModalExp.m`

```matlab
path2Cal  = 'X:\...\2DCal';          % plane calibration
path2SRCal = []; path2ZCal = [];     % optional
file.path = 'X:\...\experiment';     % parent folder of the movies
[info, info1, info2, file] = UserInput.infoGUI(file);
exp = Core.MultiModalExperiment(file, path2Cal, info, info1, info2, path2SRCal, path2ZCal);
exp.RetrieveMovies;
exp.RunAnalysis;
```

`UserInput.infoGUI` opens a window with three sections:

- **General settings**: extension, `normal`/`transmission`, `run`/`load`, `2D`/`3D`, multimodal on/off, pixel size (nm), FWHM (px), frames to load, a test frame, and an optional ROI or cytoplasm mask (`drawROI`).
- **Channel 1 and Channel 2**: each channel (one per camera) gets its own analysis type and parameters:

| Channel type | What it does | Key parameters | Main output |
|---|---|---|---|
| Translational Tracking | Detection (`MaxLR` = GLRT, or `Intensity`), phasor/Gauss localisation, 3D position from plane intensities, tracking | `delta`, `chi2` (detection threshold: about 24 for single molecules, 80–120 for bright particles), `consThresh`, `track.radius` (nm), `track.memory` (frames), drift correction | `Traces3D.mat` per movie, `traces3D*.mat` |
| Rotational Tracking | Both channels track the same particles in orthogonal polarisations, which gives in- and out-of-plane orientation | as above, plus `Bipyramid` size and `RotationalCalib` | `TracesChannel*`, `TracesDiff*` |
| Segmentation | Threshold-based cell or cytoplasm segmentation | `threshold`, `diskDim`, `GlobalBgThr` | `SegmentMovie*` |
| Phase | Quantitative phase from the multiplane stack (`+QP_package`) | NA, illumination NA, refractive index, λ, Δλ, `alpha` (calibration optional), mirror flags | `PhaseMovie*`, `PhaseMapsPerPlane*` |
| DDM | Differential dynamic microscopy | particle radius, exposure time, Qmin/Qmax, temperature, bleaching correction, diffusion fit range | `DDMResults.mat` |
| TICS | Temporal image correlation, diffusion and viscosity maps | exposure time, particle radius, TICS window, SACF (ω), wavelength, NA | `TICSResults.mat` |
| TARDIS | Jump-distance analysis of localisations with no linking (`+TARDISanalysis`) | frame time, localisation uncertainty, populations, background frame distances | TARDIS fit results |

Each channel is analysed separately. For rotational tracking, the two channels are consolidated afterwards.

### 3. Microrheology: `mainCalcMSD_microrheology.m`

```matlab
[raw.FilePath, info.Experiment, ...] = UserInput.CalcMSDinfoGUI;
M = MicrorheologyAnalysis.Microrheology(raw, info);
M.setMovies;
M.RunAnalysis;
```

This step reads the trace files from step 2 (`traces3D_`, `TracesWMask`, `TraceswPhase` and so on). It calculates, per trace and per channel:

- the MSD and the diffusion coefficient (fit over `DiffFit` points)
- the anomalous exponent α and the diffusion type
- the viscosity, using Stokes–Einstein with the particle radius and temperature
- the confinement radius
- a step-size analysis
- for rotational data, the rotational diffusion

Traces shorter than `MinSize` are discarded, and long traces can be cut into pieces of `CutTraces` frames. Results are saved as `ResCalcMSD<n>.mat` in each data folder. The script loops over a list of subfolders, so it can batch-process several conditions.

---

## Package overview

| Package | Content |
|---|---|
| `+Core` | Experiment and movie classes: `MultiModalExperiment`, `MPMovie`, `MPTrackingMovie(Rotational)`, `MPPhaseMovie`, `MPSegmentMovie`, `MPDDMMovie`, `MPTICSMovie`, `MPTARDISMovie`, and the calibration classes |
| `+Load` | Readers for `.his`, `.tif`, `.ome.tif` and `.lif`, plus folder handling |
| `+Localization` | Detection (GLRT, intensity), phasor and Gaussian fitting, radial centre, focus metric |
| `+mpSetup` | Multiplane setup: channel finding, ROIs, plane positions, image registration |
| `+MSD` | MSD, diffusion coefficients, α, viscosity, confinement, trap stiffness, rotational speed |
| `+MicrorheologyAnalysis` | Microrheology pipeline (translational and rotational), viscosity maps |
| `+TARDISanalysis` | TARDIS jump-distance fitting (custom PDFs, background estimation) |
| `+QP_package` | Quantitative phase retrieval |
| `+CytosolSegNet` | U-Net cytosol segmentation from temporal projections of `.his` movies. Start with `demo_pipeline.m`. |
| `+imSegmentation`, `+SDcalc` | Threshold segmentation and shape descriptors |
| `+EmitterSim`, `+ImageNoise` | Simulation of PSFs and noisy images |
| `+Plotting`, `+Misc`, `+SimpleFitting`, `+Minimization`, `+imProc`, `+dataStorage`, `+expMic`, `+rendering3D` | Utilities (plotting, ROI selection, Hungarian assignment, TIFF writing, 3D rendering) |
| `+UserInput` | Parameter GUIs (`infoGUI`, `CalcMSDinfoGUI`, `SegmentDiameterGUI`) |
| `+bfmatlab`, `bf*.m`, `bioformats_package.jar` | Bio-Formats MATLAB toolbox |
| `Cellular-Imaging-…-ImagingLIF`, `rharkes-RawLIFreader` | Third-party Leica `.lif` readers |

---

## Typical parameters

| Sample | `chi2` | `delta` | `track.radius` |
|---|---|---|---|
| Single molecules, dim NPs | 24–35 | 6 | depends on D and frame rate |
| Bright NPs or beads | 80–120 | 6–10 | ~1.5× the expected max step |

Choose `track.radius` generously, because ambiguous links are resolved by global assignment (`+Minimization/munkres`).

## Contact

Steven Huysecom, Molecular Imaging and Photonics, KU Leuven ([steven.huysecom@kuleuven.be](mailto:steven.huysecom@kuleuven.be))

## License

MIT (see `LICENSE`).
