function [net, results] = trainCytosolNet(datasetDir, modelFile, varargin)
%TRAINCYTOSOLNET  Train the cytosol segmentation U-Net on your manual labels.
%
%   [NET, RESULTS] = TRAINCYTOSOLNET(DATASETDIR, MODELFILE) trains on the
%   .mat files written by BUILDSEGMENTATIONDATASET and saves the trained
%   model (plus everything needed to reproduce the preprocessing) to
%   MODELFILE.
%
%   Name/value options
%     'ValFraction'         fraction of cells held out per cell line (0.25)
%     'ValCells'            cell array of cell names to force into the
%                           validation set (overrides ValFraction)
%     'HoldOutCellLine'     e.g. 'SW620' to test cross-line generalisation
%     'PatchSize'           training crop size (256; use 512 if GPU allows)
%     'MiniBatchSize'       patches per iteration (8)
%     'MaxEpochs'           (80)
%     'IterationsPerEpoch'  (50)
%     'InitialLearnRate'    (1e-3)
%     'LearnRateDropPeriod' epochs between LR drops (25)
%     'LearnRateDropFactor' (0.5)
%     'Patience'            stop after this many epochs without improvement (30)
%     'BaseFilters'         (16)
%     'Depth'               (4)
%     'DropoutRate'         (0.2)
%     'ForegroundBias'      probability a crop is centred on cytosol (0.7)
%     'UseAffine'           rotation/scale augmentation (true)
%     'IntensityJitter'     gain/offset/noise augmentation (true)
%     'ExecutionEnvironment' 'auto' | 'gpu' | 'cpu'
%     'Seed'                RNG seed (0)
%     'Verbose'             (true)
%     'Plot'                save a training-curve PNG next to MODELFILE (true)
%
%   RESULTS contains the loss/Dice history, the per-cell validation scores
%   and the split that was used.
%
%   WHAT TO EXPECT
%   Dice above ~0.90 on held-out cells means the network is doing what your
%   manual segmentation does.  0.80-0.90 is usually still usable with a
%   quick visual check.  Below that, look at the QC previews first - it is
%   almost always a handful of inconsistent labels, not the network.
%
%   Part of the CytosolSegNet toolbox.

% --------------------------------------------------------------- options
opt = struct( ...
    'ValFraction',          0.25, ...
    'ValCells',             {{}}, ...
    'HoldOutCellLine',      '', ...
    'PatchSize',            256, ...
    'MiniBatchSize',        8, ...
    'MaxEpochs',            80, ...
    'IterationsPerEpoch',   50, ...
    'InitialLearnRate',     1e-3, ...
    'LearnRateDropPeriod',  25, ...
    'LearnRateDropFactor',  0.5, ...
    'Patience',             30, ...
    'BaseFilters',          16, ...
    'Depth',                4, ...
    'DropoutRate',          0.2, ...
    'ForegroundBias',       0.7, ...
    'UseAffine',            true, ...
    'IntensityJitter',      true, ...
    'ExecutionEnvironment', 'auto', ...
    'Seed',                 0, ...
    'Verbose',              true, ...
    'Plot',                 true);
if mod(numel(varargin), 2) ~= 0
    error('trainCytosolNet:badArgs', 'Name/value options must come in pairs.');
end
names = fieldnames(opt);
for k = 1:2:numel(varargin)
    opt.(validatestring(varargin{k}, names, 'trainCytosolNet')) = varargin{k+1};
end

assertToolbox('Deep Learning Toolbox', 'dlnetwork');
assertToolbox('Image Processing Toolbox', 'imrotate');
rng(opt.Seed);

% ------------------------------------------------------------ load data
idxFile = fullfile(datasetDir, 'dataset_index.mat');
if exist(idxFile, 'file') ~= 2
    error('trainCytosolNet:noIndex', ...
        'No dataset_index.mat in %s - run buildSegmentationDataset first.', datasetDir);
end
S = load(idxFile);
index = S.index;

if opt.Verbose
    fprintf('Loading %d cells into memory ...\n', numel(index));
end

data = struct('X', {}, 'Y', {}, 'cellLine', {}, 'name', {}, 'file', {});
for i = 1:numel(index)
    f = index(i).file;
    if exist(f, 'file') ~= 2
        f = fullfile(datasetDir, [index(i).cellName '.mat']);   % moved folder
        if exist(f, 'file') ~= 2
            warning('trainCytosolNet:missing', 'Missing %s, skipped.', index(i).file);
            continue
        end
    end
    L = load(f, 'X', 'Y');
    data(end+1) = struct('X', single(L.X), 'Y', logical(L.Y), ...
        'cellLine', index(i).cellLine, ...
        'name', sprintf('%s/%s', index(i).cellLine, index(i).cellName), ...
        'file', f); %#ok<AGROW>
end

n = numel(data);
if n < 4
    error('trainCytosolNet:tooFewCells', 'Only %d usable cells found.', n);
end
C = size(data(1).X, 3);

% ---------------------------------------------------------------- split
[trainIdx, valIdx] = splitCells(data, opt);
if opt.Verbose
    fprintf('Split: %d training cells, %d validation cells.\n', numel(trainIdx), numel(valIdx));
    fprintf('Validation cells: %s\n', strjoin({data(valIdx).name}, ', '));
end

% ------------------------------------------------------------- hardware
useGPU = false;
switch lower(opt.ExecutionEnvironment)
    case 'gpu'
        useGPU = true;
    case 'cpu'
        useGPU = false;
    otherwise
        if ~isempty(which('canUseGPU'))
            try
                useGPU = canUseGPU();
            catch
                useGPU = false;
            end
        end
end
if opt.Verbose
    if useGPU, fprintf('Training on GPU.\n'); else, fprintf('Training on CPU (this will be slow).\n'); end
end

% -------------------------------------------------------------- network
net = buildUNet(C, 'BaseFilters', opt.BaseFilters, 'Depth', opt.Depth, ...
    'DropoutRate', opt.DropoutRate, 'ExampleSize', [opt.PatchSize opt.PatchSize]);
stride = 2^opt.Depth;

avgGrad   = [];
avgSqGrad = [];
iteration = 0;
lr        = opt.InitialLearnRate;

history = struct('epoch', [], 'loss', [], 'valDice', [], 'valIoU', [], 'lr', []);
bestDice  = -Inf;
bestNet   = net;
bestEpoch = 0;

if opt.Verbose
    fprintf('\n%-6s %-10s %-10s %-10s %-8s\n', 'epoch', 'loss', 'valDice', 'valIoU', 'lr');
end

for epoch = 1:opt.MaxEpochs
    epochLoss = 0;

    for it = 1:opt.IterationsPerEpoch
        [Xb, Tb] = makeBatch(data, trainIdx, opt, C);

        dlX = dlarray(Xb, 'SSCB');
        dlT = dlarray(Tb, 'SSCB');
        if useGPU
            dlX = gpuArray(dlX);
            dlT = gpuArray(dlT);
        end

        [loss, grads, state] = dlfeval(@modelLoss, net, dlX, dlT);
        net.State = state;

        iteration = iteration + 1;
        [net, avgGrad, avgSqGrad] = adamupdate(net, grads, avgGrad, avgSqGrad, iteration, lr);

        epochLoss = epochLoss + double(gather(extractdata(loss)));
    end
    epochLoss = epochLoss / opt.IterationsPerEpoch;

    [valDice, valIoU] = evaluateCells(net, data, valIdx, 0.5, stride, useGPU);

    history.epoch(end+1)   = epoch;
    history.loss(end+1)    = epochLoss;
    history.valDice(end+1) = valDice;
    history.valIoU(end+1)  = valIoU;
    history.lr(end+1)      = lr;

    if valDice > bestDice
        bestDice  = valDice;
        bestNet   = net;
        bestEpoch = epoch;
        marker = '  <- best';
    else
        marker = '';
    end

    if opt.Verbose
        fprintf('%-6d %-10.4f %-10.4f %-10.4f %-8.1e%s\n', ...
            epoch, epochLoss, valDice, valIoU, lr, marker);
    end

    if mod(epoch, opt.LearnRateDropPeriod) == 0
        lr = lr * opt.LearnRateDropFactor;
    end
    if epoch - bestEpoch >= opt.Patience
        if opt.Verbose
            fprintf('No improvement for %d epochs - stopping early.\n', opt.Patience);
        end
        break
    end
end

net = bestNet;

% ------------------------------------------------- pick the best threshold
thrGrid = 0.20:0.05:0.80;
thrDice = zeros(size(thrGrid));
valProb = cell(numel(valIdx), 1);
for i = 1:numel(valIdx)
    valProb{i} = predictProbability(net, data(valIdx(i)).X, stride, useGPU);
end
for t = 1:numel(thrGrid)
    d = zeros(numel(valIdx), 1);
    for i = 1:numel(valIdx)
        d(i) = diceScore(valProb{i} >= thrGrid(t), data(valIdx(i)).Y);
    end
    thrDice(t) = mean(d);
end
[bestThrDice, tBest] = max(thrDice);
threshold = thrGrid(tBest);

% ---------------------------------------------------- per-cell val report
perCell = struct('name', {}, 'dice', {}, 'iou', {});
for i = 1:numel(valIdx)
    m = valProb{i} >= threshold;
    perCell(end+1) = struct('name', data(valIdx(i)).name, ...
        'dice', diceScore(m, data(valIdx(i)).Y), ...
        'iou',  iouScore(m, data(valIdx(i)).Y)); %#ok<AGROW>
end

% ------------------------------------------------------------ save model
featureConfig = defaultFeatureConfig();
try
    M = load(data(1).file, 'meta');
    if isfield(M, 'meta') && isfield(M.meta, 'featureConfig')
        featureConfig = M.meta.featureConfig;
    end
catch
end

cfg = struct( ...
    'featureConfig', featureConfig, ...
    'numChannels',   C, ...
    'depth',         opt.Depth, ...
    'stride',        stride, ...
    'baseFilters',   opt.BaseFilters, ...
    'threshold',     threshold, ...
    'patchSize',     opt.PatchSize, ...
    'valDice',       bestThrDice, ...
    'trainCells',    {{data(trainIdx).name}}, ...
    'valCells',      {{data(valIdx).name}}, ...
    'datasetDir',    datasetDir, ...
    'trainedOn',     char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), ...
    'toolboxVersion','CytosolSegNet 1.0');

outDir = fileparts(modelFile);
if ~isempty(outDir) && exist(outDir, 'dir') ~= 7
    mkdir(outDir);
end
save(modelFile, 'net', 'cfg', '-v7.3');

results = struct('history', history, 'perCell', perCell, ...
    'threshold', threshold, 'valDice', bestThrDice, ...
    'bestEpoch', bestEpoch, 'trainCells', {{data(trainIdx).name}}, ...
    'valCells', {{data(valIdx).name}}, 'thresholdGrid', thrGrid, ...
    'thresholdDice', thrDice);

if opt.Verbose
    fprintf('\nBest epoch %d, threshold %.2f, validation Dice %.4f\n', ...
        bestEpoch, threshold, bestThrDice);
    for i = 1:numel(perCell)
        fprintf('   %-24s Dice %.3f  IoU %.3f\n', perCell(i).name, perCell(i).dice, perCell(i).iou);
    end
    fprintf('Model saved to %s\n', modelFile);
end

% ------------------------------------------------------------ plot curves
if opt.Plot
    try
        fig = figure('Visible', 'off', 'Position', [100 100 900 350]);
        subplot(1, 2, 1);
        plot(history.epoch, history.loss, 'LineWidth', 1.4);
        xlabel('epoch'); ylabel('training loss'); grid on; title('Loss');
        subplot(1, 2, 2);
        plot(history.epoch, history.valDice, 'LineWidth', 1.4); hold on;
        plot(history.epoch, history.valIoU, 'LineWidth', 1.4);
        xlabel('epoch'); ylabel('score'); ylim([0 1]); grid on;
        legend({'val Dice', 'val IoU'}, 'Location', 'southeast'); title('Validation');
        [p, b] = fileparts(modelFile);
        print(fig, fullfile(p, [b '_training.png']), '-dpng', '-r150');
        close(fig);
    catch err
        warning('trainCytosolNet:plot', 'Could not save the training curve: %s', err.message);
    end
end
end % trainCytosolNet


% =========================================================================
function [loss, grads, state] = modelLoss(net, X, T)
%MODELLOSS  Half binary cross-entropy, half soft Dice.
%
%   BCE alone under-segments thin cytosol rims; Dice alone is unstable at
%   the start of training.  The mix behaves well for both cell lines.

[Y, state] = forward(net, X);

epsv = single(1e-6);
bceMap = -(T .* log(Y + epsv) + (1 - T) .* log(1 - Y + epsv));
bce = mean(bceMap, [1 2 3 4]);

num  = 2 * sum(Y .* T, [1 2 3]) + 1;
den  = sum(Y, [1 2 3]) + sum(T, [1 2 3]) + 1;
dice = 1 - mean(num ./ den, [1 2 3 4]);

loss  = 0.5 * bce + 0.5 * dice;
grads = dlgradient(loss, net.Learnables);
end


% =========================================================================
function [Xb, Tb] = makeBatch(data, trainIdx, opt, C)
B = opt.MiniBatchSize;
P = opt.PatchSize;
Xb = zeros(P, P, C, B, 'single');
Tb = zeros(P, P, 1, B, 'single');

for b = 1:B
    d = data(trainIdx(randi(numel(trainIdx))));
    [xp, yp] = samplePatch(d.X, d.Y, opt);
    Xb(:, :, :, b) = xp;
    Tb(:, :, 1, b) = single(yp);
end
end


% =========================================================================
function [xp, yp] = samplePatch(X, Y, opt)
%SAMPLEPATCH  One augmented training crop.

% --- lossless geometry ---------------------------------------------------
if rand < 0.5, X = flip(X, 2); Y = flip(Y, 2); end
if rand < 0.5, X = flip(X, 1); Y = flip(Y, 1); end
k = randi(4) - 1;
if k > 0, X = rot90(X, k); Y = rot90(Y, k); end

valid = true(size(Y));

% --- rotation / scale ----------------------------------------------------
if opt.UseAffine && rand < 0.7
    ang = (rand*2 - 1) * 25;
    sc  = 1 + (rand*2 - 1) * 0.15;

    % channel by channel: imrotate is documented for images, and looping
    % removes any doubt about how it treats a 4-channel array
    Xr = zeros(size(X), 'single');
    for c = 1:size(X, 3)
        Xr(:, :, c) = imrotate(X(:, :, c), ang, 'bilinear', 'crop');
    end
    Yr = imrotate(single(Y), ang, 'nearest', 'crop');
    Vr = imrotate(ones(size(Y), 'single'), ang, 'nearest', 'crop');

    if abs(sc - 1) > 0.01
        newSize = max(round([size(Y,1) size(Y,2)] * sc), opt.PatchSize);
        Xr = imresize(Xr, newSize, 'bilinear');
        Yr = imresize(Yr, newSize, 'nearest');
        Vr = imresize(Vr, newSize, 'nearest');
    end

    X = Xr;
    Y = Yr > 0.5;
    valid = Vr > 0.5;
end

% --- crop ----------------------------------------------------------------
[H, W] = size(Y);
P = min(opt.PatchSize, min(H, W));
if P < opt.PatchSize
    % should not happen with 512 px frames, but stay safe
    X = imresize(X, [opt.PatchSize opt.PatchSize], 'bilinear');
    Y = imresize(single(Y), [opt.PatchSize opt.PatchSize], 'nearest') > 0.5;
    valid = true(opt.PatchSize);
    [H, W] = size(Y);
    P = opt.PatchSize;
end

fgIdx = find(Y & valid);
r0 = 1; c0 = 1; fallback = [];
for attempt = 1:15
    if rand < opt.ForegroundBias && ~isempty(fgIdx)
        p = fgIdx(randi(numel(fgIdx)));
        [ry, cx] = ind2sub([H W], p);
        r0 = min(max(ry - floor(P/2), 1), H - P + 1);
        c0 = min(max(cx - floor(P/2), 1), W - P + 1);
    else
        r0 = randi(H - P + 1);
        c0 = randi(W - P + 1);
    end
    if isempty(fallback)
        fallback = [r0 c0];
    end
    vp = valid(r0:r0+P-1, c0:c0+P-1);
    if all(vp(:))
        fallback = [r0 c0];
        break
    end
end
r0 = fallback(1);
c0 = fallback(2);

xp = X(r0:r0+P-1, c0:c0+P-1, :);
yp = Y(r0:r0+P-1, c0:c0+P-1);

% --- photometry ----------------------------------------------------------
if opt.IntensityJitter
    for c = 1:size(xp, 3)
        gain   = single(0.85 + 0.30*rand);
        offset = single((rand - 0.5) * 0.15);
        xp(:, :, c) = gain * xp(:, :, c) + offset;
    end
    xp = xp + single(0.02) * randn(size(xp), 'single');
end
xp = single(xp);
end


% =========================================================================
function [mDice, mIoU] = evaluateCells(net, data, ids, thr, stride, useGPU)
d = zeros(numel(ids), 1);
u = zeros(numel(ids), 1);
for i = 1:numel(ids)
    prob = predictProbability(net, data(ids(i)).X, stride, useGPU);
    m = prob >= thr;
    d(i) = diceScore(m, data(ids(i)).Y);
    u(i) = iouScore(m, data(ids(i)).Y);
end
mDice = mean(d);
mIoU  = mean(u);
end


% =========================================================================
function s = diceScore(pred, truth)
pred = logical(pred); truth = logical(truth);
inter = sum(pred(:) & truth(:));
tot   = sum(pred(:)) + sum(truth(:));
if tot == 0
    s = 1;
else
    s = 2*inter / tot;
end
end

function s = iouScore(pred, truth)
pred = logical(pred); truth = logical(truth);
inter = sum(pred(:) & truth(:));
uni   = sum(pred(:) | truth(:));
if uni == 0
    s = 1;
else
    s = inter / uni;
end
end


% =========================================================================
function [trainIdx, valIdx] = splitCells(data, opt)
%SPLITCELLS  Hold out whole cells (never patches from a training cell).

n = numel(data);
allIdx = 1:n;

if ~isempty(opt.HoldOutCellLine)
    isHeld = strcmpi({data.cellLine}, opt.HoldOutCellLine);
    valIdx   = allIdx(isHeld);
    trainIdx = allIdx(~isHeld);
    if isempty(valIdx) || isempty(trainIdx)
        error('trainCytosolNet:badHoldOut', ...
            'HoldOutCellLine "%s" leaves one of the sets empty.', opt.HoldOutCellLine);
    end
    return
end

if ~isempty(opt.ValCells)
    names = {data.name};
    isVal = false(1, n);
    for i = 1:numel(opt.ValCells)
        isVal = isVal | contains(names, opt.ValCells{i});
    end
    valIdx   = allIdx(isVal);
    trainIdx = allIdx(~isVal);
    if isempty(valIdx) || isempty(trainIdx)
        error('trainCytosolNet:badValCells', 'The ValCells list leaves one set empty.');
    end
    return
end

% stratified per cell line
lines = unique({data.cellLine});
isVal = false(1, n);
for L = 1:numel(lines)
    ids = allIdx(strcmp({data.cellLine}, lines{L}));
    ids = ids(randperm(numel(ids)));
    nVal = max(1, round(opt.ValFraction * numel(ids)));
    nVal = min(nVal, max(1, numel(ids) - 1));
    isVal(ids(1:nVal)) = true;
end
valIdx   = allIdx(isVal);
trainIdx = allIdx(~isVal);
end


% =========================================================================
function assertToolbox(niceName, probeFunction)
if isempty(which(probeFunction))
    error('trainCytosolNet:missingToolbox', ...
        '%s is required (function "%s" not found).', niceName, probeFunction);
end
end
