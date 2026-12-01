function [mask, prob, info, maskedMovie] = segmentCytosol(source, model, varargin)
%SEGMENTCYTOSOL  Automatic cytosol mask for one nanoparticle movie.
%
%   This is the function to drop into your existing analysis pipeline; it
%   replaces the manual segmentation step.
%
%   MASK = SEGMENTCYTOSOL(SOURCE, MODELFILE)
%       SOURCE     path to a .HIS file, path to a .tif stack, or an
%                  H x W x T array already in memory
%       MODELFILE  path to the .mat saved by TRAINCYTOSOLNET (or the loaded
%                  struct itself).  Leave empty to use 'cytosolNet.mat'
%                  from the MATLAB path.
%       MASK       H x W logical, true = cytosol
%
%   [MASK, PROB] = ...          also returns the raw probability map
%   [MASK, PROB, INFO] = ...    also returns timings and QC numbers
%   [MASK, PROB, INFO, MASKED] = ...
%       additionally returns the movie with everything outside the mask set
%       to NaN, i.e. the equivalent of your calibratedPlane1.tif.  Asking
%       for this output means the movie is read fully into memory.
%
%   Name/value options
%     'Threshold'    probability cut-off (default: the value tuned on the
%                    validation cells during training)
%     'KeepLargest'  keep only the biggest region (true).  Set false if you
%                    expect several separated cells in one field of view.
%     'MinArea'      drop regions smaller than this many pixels (2000)
%     'MaxHoleFill'  close holes below this size (100 px).  Bigger holes -
%                    the nuclei - are left open on purpose.
%     'SmoothRadius' morphological open+close radius, 0 = off
%     'FillValue'    value used outside the mask for MASKED (NaN)
%     'ExecutionEnvironment'  'auto' | 'gpu' | 'cpu'
%     'ShowOverlay'  draw a quick check figure (false)
%     'Verbose'      print timing (false)
%
%   EXAMPLE - inside a loop over cells
%       modelFile = 'C:\models\cytosolNet.mat';
%       for i = 1:numel(cellFolders)
%           hisFile = fullfile(cellFolders{i}, 'cell.HIS');
%           mask = segmentCytosol(hisFile, modelFile);
%           % ... your tracking / diffusion analysis, restricted to mask
%       end
%   The model is cached between calls, so the loop only pays the loading
%   cost once.
%
%   Part of the CytosolSegNet toolbox.

opt = struct( ...
    'Threshold',            0.80, ...
    'KeepLargest',          true, ...
    'MinArea',              2000, ...
    'MaxHoleFill',          100, ...
    'SmoothRadius',         0, ...
    'FillValue',            NaN, ...
    'ExecutionEnvironment', 'auto', ...
    'ShowOverlay',          false, ...
    'Verbose',              false);
if mod(numel(varargin), 2) ~= 0
    error('segmentCytosol:badArgs', 'Name/value options must come in pairs.');
end
names = fieldnames(opt);
for k = 1:2:numel(varargin)
    opt.(validatestring(varargin{k}, names, 'segmentCytosol')) = varargin{k+1};
end

if nargin < 2 || isempty(model)
    model = 'cytosolNet.mat';
end

tStart = tic;
[net, cfg, modelName] = loadModelCached(model);

if isempty(opt.Threshold)
    opt.Threshold = cfg.threshold;
end
useGPU = resolveGPU(opt.ExecutionEnvironment);

% ---- 1. same preprocessing as during training ---------------------------
mv = CytosolSegNet.openMovie(source);
[X, featStats] = CytosolSegNet.computeMovieFeatures(mv, cfg.featureConfig);

if size(X, 3) ~= cfg.numChannels
    error('segmentCytosol:channelMismatch', ...
        'The model expects %d input channels but the features have %d.', ...
        cfg.numChannels, size(X, 3));
end

% ---- 2. network ---------------------------------------------------------
prob = CytosolSegNet.predictProbability(net, X, cfg.stride, useGPU);

% ---- 3. clean up --------------------------------------------------------
mask = CytosolSegNet.postprocessMask(prob, opt);

elapsed = toc(tStart);

info = struct( ...
    'source',      mv.source, ...
    'frames',      mv.frames, ...
    'size',        [mv.height mv.width], ...
    'threshold',   opt.Threshold, ...
    'fgFraction',  mean(mask(:)), ...
    'meanProbInMask', mean(prob(mask)), ...
    'featureStats', featStats, ...
    'model',       modelName, ...
    'elapsedSec',  elapsed);

if isempty(mask) || ~any(mask(:))
    warning('segmentCytosol:emptyMask', ...
        ['No cytosol found in %s. Lower ''Threshold'' or check that this ', ...
         'movie looks like the training data.'], mv.source);
end

if opt.Verbose
    fprintf('segmentCytosol: %d frames, %.1f%% cytosol, %.1f s\n', ...
        mv.frames, 100*info.fgFraction, elapsed);
end

if opt.ShowOverlay
    showOverlay(X, prob, mask, mv.source);
end

% ---- 4. optional masked movie ------------------------------------------
if nargout >= 4
    stack = mv.read(1:mv.frames);
    maskedMovie = stack;
    fill = cast(opt.FillValue, 'like', maskedMovie);
    for t = 1:size(maskedMovie, 3)
        f = maskedMovie(:, :, t);
        f(~mask) = fill;
        maskedMovie(:, :, t) = f;
    end
end
end % segmentCytosol


% =========================================================================
function [net, cfg, modelName] = loadModelCached(model)
%LOADMODELCACHED  Load the model once, keep it for later calls.

persistent cachedNet cachedCfg cachedKey cachedName

if isstruct(model)
    if ~isfield(model, 'net') || ~isfield(model, 'cfg')
        error('segmentCytosol:badModel', ...
            'A model struct must have the fields "net" and "cfg".');
    end
    net = model.net;
    cfg = model.cfg;
    modelName = '<in-memory struct>';
    return
end

modelPath = char(model);
found = which(modelPath);
if ~isempty(found)
    modelPath = found;
end
if exist(modelPath, 'file') ~= 2
    error('segmentCytosol:modelNotFound', ...
        ['Model file "%s" not found. Train one with trainCytosolNet, or ', ...
         'pass the full path.'], modelPath);
end

d = dir(modelPath);
key = sprintf('%s|%.6f|%d', modelPath, d.datenum, d.bytes);

if ~isempty(cachedKey) && strcmp(key, cachedKey)
    net = cachedNet;
    cfg = cachedCfg;
    modelName = cachedName;
    return
end

S = load(modelPath, 'net', 'cfg');
if ~isfield(S, 'net') || ~isfield(S, 'cfg')
    error('segmentCytosol:badModelFile', ...
        '%s does not contain the variables "net" and "cfg".', modelPath);
end

cachedNet  = S.net;
cachedCfg  = S.cfg;
cachedKey  = key;
cachedName = modelPath;

net = cachedNet;
cfg = cachedCfg;
modelName = cachedName;
end


% =========================================================================
function useGPU = resolveGPU(mode)
switch lower(mode)
    case 'gpu'
        useGPU = true;
    case 'cpu'
        useGPU = false;
    otherwise
        useGPU = false;
        if ~isempty(which('canUseGPU'))
            try
                useGPU = canUseGPU();
            catch
                useGPU = false;
            end
        end
end
end


% =========================================================================
function showOverlay(X, prob, mask, name)
figure('Name', ['segmentCytosol: ' name], 'Color', 'w');

subplot(1, 3, 1);
imagesc(X(:, :, 1)); axis image off; colormap(gca, gray);
title('mean projection');

subplot(1, 3, 2);
imagesc(prob, [0 1]); axis image off; colormap(gca, parula);
title('probability');

subplot(1, 3, 3);
base = mat2gray(X(:, :, 1));
rgb  = repmat(base, 1, 1, 3);
edge = bwperim(mask);
r = rgb(:, :, 1); g = rgb(:, :, 2); b = rgb(:, :, 3);
r(edge) = 1; g(edge) = 0.15; b(edge) = 0.15;
imshow(cat(3, r, g, b)); title('final mask');
end
