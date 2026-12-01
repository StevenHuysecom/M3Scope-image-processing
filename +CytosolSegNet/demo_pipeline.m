%% CytosolSegNet - from your manual labels to automatic segmentation
%
% Run this file section by section (Ctrl+Enter).  Adapt the three paths in
% the first section and nothing else needs to change.
%
% Part of the CytosolSegNet toolbox.

%% 0. Paths -------------------------------------------------------------
addpath(fileparts(mfilename('fullpath')));   % make the toolbox visible

% Every folder listed here is searched recursively for cell folders that
% contain calibrated1\calibratedPlane1.tif next to a .HIS file.  Add more
% experiments/conditions to the list to train on more data - more variety
% is the single most effective way to make the network robust.
roots = { ...
    'D:\Data Hannah\ToDo for paper\20260708_Rapamycin_1000_nM\Before' ...
    };

datasetDir = 'D:\Data Hannah\CytosolSegNet\dataset';
modelFile  = 'D:\Data Hannah\CytosolSegNet\cytosolNet.mat';


%% 1. Build the training dataset ----------------------------------------
% Reads every HIS movie, collapses it into 4 temporal projection channels,
% recovers the binary mask from the manually calibrated TIFF, and saves one
% .mat per cell.  Expect roughly 5-20 s per cell.
index = buildSegmentationDataset(roots, datasetDir);

% >>> NOW OPEN datasetDir\previews\ AND FLIP THROUGH THE PNGs. <<<
% Each preview shows the four input channels and the red outline of the
% mask that was recovered from your manual work.  Delete the .mat file of
% any cell whose outline is wrong - one bad label costs you more than ten
% good ones gain, and re-running section 1 will not recreate a deleted
% cell unless you pass 'Overwrite', true.


%% 2. Train --------------------------------------------------------------
% 25% of the cells of each cell line are held out and never trained on, so
% the reported Dice is an honest estimate of performance on new cells.
[net, results] = trainCytosolNet(datasetDir, modelFile, ...
    'MaxEpochs',    80, ...
    'PatchSize',    256, ...   % 512 if you have a GPU with >=8 GB
    'MiniBatchSize', 8);

% results.history holds the curves, results.perCell the per-cell scores.
% A training-curve PNG is written next to the model file.


%% 3. Check it against your manual masks ---------------------------------
report = qcSegmentation(datasetDir, modelFile, fullfile(datasetDir, 'qc'));

% The overlays are sorted worst-first in the printout: green = your mask
% only, magenta = network only.  Look at the three worst before you trust
% it on new data.


%% 4. Segment ONE new movie ----------------------------------------------
newHIS = 'D:\Data Hannah\NewExperiment\After\SW480\Cell1\cell.HIS';

[mask, prob, info] = segmentCytosol(newHIS, modelFile, 'ShowOverlay', true);
fprintf('%.1f%% of the field of view is cytosol (%.1f s)\n', ...
    100*info.fgFraction, info.elapsedSec);


%% 5. The way you will actually use it - inside your own loop ------------
% segmentCytosol caches the model, so the load cost is paid only once.

newRoot = 'D:\Data Hannah\NewExperiment\After';
hits = dir(fullfile(newRoot, '**', '*.HIS'));

for i = 1:numel(hits)
    hisFile = fullfile(hits(i).folder, hits(i).name);

    mask = segmentCytosol(hisFile, modelFile);

    % ---- your existing analysis goes here, restricted to the mask ----
    % e.g.  particles = trackParticles(hisFile);
    %       inside = mask(sub2ind(size(mask), round(particles.y), round(particles.x)));
    %       particles = particles(inside, :);

    fprintf('%s : %.1f%% cytosol\n', hisFile, 100*mean(mask(:)));
end


%% 6. Optional - write a calibratedPlane1-style masked movie -------------
[mask, ~, ~, masked] = segmentCytosol(newHIS, modelFile);

outFolder = fullfile(fileparts(newHIS), 'calibrated_auto');
if exist(outFolder, 'dir') ~= 7
    mkdir(outFolder);
end
writeTiffStack(fullfile(outFolder, 'calibratedPlane1.tif'), masked);


%% 7. Optional - how well does it transfer between cell lines? -----------
% Trains on SW480 only and tests on SW620 (or the other way around).  Worth
% running once: if the score stays high, one model covers both lines, and
% you can be relaxed about applying it to a new cell type.
[netCross, resultsCross] = trainCytosolNet(datasetDir, ...
    strrep(modelFile, '.mat', '_holdout_SW620.mat'), ...
    'HoldOutCellLine', 'SW620', 'MaxEpochs', 60);
