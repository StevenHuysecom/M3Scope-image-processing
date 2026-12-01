# CytosolSegNet

Automatic cytosol segmentation for nanoparticle microscopy movies, trained on
the manual segmentations you already made.

Two things you asked for:

1. **A training script** that learns from the existing labelled cells
   (`buildSegmentationDataset` + `trainCytosolNet`).
2. **A one-call function** to drop into your big pipeline
   (`segmentCytosol`).

Everything is plain MATLAB and needs only the **Deep Learning Toolbox** and the
**Image Processing Toolbox**. No Computer Vision Toolbox, no Python, no
Elastix, no Napari — see "Why no Napari/Elastix" at the bottom.

---

## Quick start

```matlab
addpath('C:\path\to\CytosolSegNet');

roots      = {'D:\Data Hannah\ToDo for paper\20260708_Rapamycin_1000_nM\Before'};
datasetDir = 'D:\Data Hannah\CytosolSegNet\dataset';
modelFile  = 'D:\Data Hannah\CytosolSegNet\cytosolNet.mat';

index   = buildSegmentationDataset(roots, datasetDir);      % 1. mine the labels
%    --> look at datasetDir\previews\*.png before continuing
net     = trainCytosolNet(datasetDir, modelFile);           % 2. train
report  = qcSegmentation(datasetDir, modelFile, ...         % 3. check
              fullfile(datasetDir,'qc'));

mask    = segmentCytosol('...\Cell1\cell.HIS', modelFile);  % 4. use it
```

`demo_pipeline.m` is the same thing with comments, ready to run section by
section.

---

## The idea in one paragraph

Your labels are **one static mask per movie**, and the nanoparticles only
reveal the cytosol *over time* — no single frame shows the whole compartment.
So instead of feeding frames to the network, each movie is collapsed into four
temporal projection images (mean, robust max, standard deviation, and
frame-to-frame motion energy). Those four channels are exactly the evidence you
use when you scroll through the stack yourself. A compact U-Net maps them to
one probability image, which is thresholded and cleaned into the final mask.
This also means one movie = one training sample, so the augmentation and the
train/validation split are done **per cell**, never per frame.

---

## Files

| File | What it does |
|---|---|
| `buildSegmentationDataset.m` | Walks your folders, recovers the binary mask from `calibratedPlane1.tif`, computes the input channels from the `.HIS`, writes one `.mat` + QC preview per cell |
| `trainCytosolNet.m` | Trains the U-Net, holds out whole cells, tunes the threshold, saves the model |
| `segmentCytosol.m` | **The function for your pipeline.** Movie in → mask out |
| `qcSegmentation.m` | Scores the model against your manual masks, writes agreement overlays |
| `buildUNet.m` | The network (Deep Learning Toolbox only) |
| `computeMovieFeatures.m` | The projections + normalisation, shared by training and inference |
| `defaultFeatureConfig.m` | Preprocessing settings (stored inside the model file) |
| `readHIS.m` | Hamamatsu `.HIS` reader |
| `readTiffStack.m` | Multi-page TIFF reader, incl. ImageJ's single-IFD stacks |
| `writeTiffStack.m` | Writes a float TIFF stack (to regenerate `calibratedPlane1`-style files) |
| `openMovie.m`, `predictProbability.m`, `postprocessMask.m` | Small shared helpers |
| `demo_pipeline.m` | Worked example with your paths |

---

## How the labels are recovered

The calibrated movie has non-cytosol pixels set to `NaN` **or** to `0` for the
whole video. Both conventions are detected automatically:

* NaNs present → cytosol = pixels that are *never* NaN;
* otherwise → cytosol = pixels that are non-zero in *at least one* frame,
  checked across all frames and then de-speckled.

Speckle holes smaller than `MaxHoleFill` (default 100 px) are closed. **Bigger
holes are deliberately left open** — that is where the nuclei are, and you cut
them out of your masks. Nothing in this toolbox ever calls `imfill`.

---

## Reading `.HIS` files

The reader parses the 64-byte per-frame header and then *verifies* the number
of bytes per pixel by checking that the next frame's `IM` magic lands exactly
where that assumption predicts. This matters because the data-type code in the
header is not written consistently by every Hamamatsu acquisition program. If
your files turn out to be compression-encoded HIS (rare), the reader says so
explicitly rather than returning garbage; in that case, read them with the
Bio-Formats MATLAB toolbox (`bfopen`) and pass the resulting array to
`segmentCytosol` directly — every function here accepts an `H x W x T` array
instead of a path.

**Please check this first.** Run

```matlab
[stack, info] = readHIS('...\Cell1\cell.HIS');
disp(info)
imagesc(mean(stack,3)); axis image; colormap gray
```

on one cell before anything else. If `info.frames` is ~500, `info.width`/
`info.height` are 512, and the mean projection looks like your cell, the rest
of the pipeline will work. This is the one part I could not test against your
actual files.

---

## Tuning knobs that actually matter

**Training**

* `PatchSize` — 256 by default. Use 512 if you have ≥8 GB of GPU memory; it
  gives the network more context, at ~4× the cost per iteration.
* `MaxEpochs` / `Patience` — training stops automatically when the held-out
  Dice stops improving.
* `HoldOutCellLine` — train on SW480, test on SW620 (or the reverse) to see
  whether one model really covers both. Worth running once.

**Inference** (`segmentCytosol`)

* `KeepLargest` — `true` by default: keeps only the largest region. Right for
  SW480 (one big cell, unlabelled neighbours partly in frame) and for SW620
  clumps (the clump is one connected region). Set it to `false` if you ever
  want several separated cells in one field.
* `MinArea` — 2000 px, drops fragments.
* `MaxHoleFill` — 100 px. Keep it far below a nucleus area so nuclei stay
  excluded.
* `Threshold` — the model ships with the value tuned on the held-out cells.
  Lower it if the mask is systematically too tight.

**Expected performance.** Dice > 0.90 on held-out cells means the network
reproduces what you do by hand. 0.80–0.90 is usually still usable with a quick
visual check. Below that, look at the QC previews first — it is nearly always a
handful of inconsistent labels rather than the network.

---

## Making it better, in order of effect

1. **More variety, not more cells of the same kind.** Twenty cells spread over
   conditions, days and both cell lines beat sixty from one dish. Just add more
   folders to `roots` and rebuild.
2. **Delete bad labels.** One inconsistent mask (a cell where you were sloppier
   about the nucleus edge) hurts more than several good ones help. The preview
   PNGs exist for exactly this.
3. **Correct-and-retrain.** For a new condition, run the model, fix the few
   masks that are wrong (in Fiji, as you do now), save them as
   `calibrated1\calibratedPlane1.tif`, and rebuild the dataset. Fixing is much
   faster than drawing from scratch, and the second round is usually the last.

---

## Why no Napari / Elastix

You allowed them, but neither fits this problem. Elastix does image
*registration* — aligning images to each other — which does not transfer a
cytosol boundary to an unrelated cell in a different dish. Napari is a Python
*viewer*; going through it would mean a Python bridge, an environment to
maintain and a second place for things to break, for the exact same U-Net.
Since you have the Deep Learning Toolbox, everything stays inside MATLAB and
inside your existing pipeline. If you later want a semi-automatic labelling GUI
for correcting masks, Fiji's labkit or Napari makes sense — but for the
segmentation itself, this is the shorter path.

---

## Requirements

MATLAB R2021a or newer (for `dlnetwork(..., 'Initialize', false)` and
`initialize`), Deep Learning Toolbox, Image Processing Toolbox. A GPU is
optional but makes training ~10–20× faster; on CPU expect a couple of hours for
80 epochs, on a modern GPU roughly ten minutes. Inference is ~1–3 s per movie
either way, dominated by reading the `.HIS` from disk.
