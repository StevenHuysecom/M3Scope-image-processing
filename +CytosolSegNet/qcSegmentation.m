function report = qcSegmentation(datasetDir, modelFile, outDir, varargin)
%QCSEGMENTATION  Score the trained network against your manual labels.
%
%   REPORT = QCSEGMENTATION(DATASETDIR, MODELFILE, OUTDIR) runs the model
%   over every cell in the dataset, compares the result with the manual
%   mask and writes a side-by-side overlay PNG per cell into OUTDIR.
%
%   REPORT is a struct array with the cell name, Dice, IoU, the fraction of
%   cytosol found and whether the cell was in the training or validation
%   set (validation numbers are the honest ones).
%
%   Name/value options
%     'FromRaw'      re-read the original .HIS files instead of the cached
%                    features - slower, but tests the whole chain (false)
%     'Threshold'    override the model threshold
%     'KeepLargest'  (true)
%     'MinArea'      (2000)
%     'MaxHoleFill'  (100)
%     'SortWorstFirst'  print the ranking worst-to-best (true)
%
%   Look at the worst three or four overlays before trusting the model on
%   new data.  If the network and your manual mask disagree in a way you
%   find acceptable, fine.  If it misses whole protrusions or eats into the
%   nuclei, add a few more labelled cells of that type and retrain.
%
%   Part of the CytosolSegNet toolbox.

opt = struct('FromRaw', false, 'Threshold', [], 'KeepLargest', true, ...
    'MinArea', 2000, 'MaxHoleFill', 100, 'SmoothRadius', 0, ...
    'SortWorstFirst', true);
if mod(numel(varargin), 2) ~= 0
    error('qcSegmentation:badArgs', 'Name/value options must come in pairs.');
end
names = fieldnames(opt);
for k = 1:2:numel(varargin)
    opt.(validatestring(varargin{k}, names, 'qcSegmentation')) = varargin{k+1};
end

if exist(outDir, 'dir') ~= 7
    mkdir(outDir);
end

S = load(fullfile(datasetDir, 'dataset_index.mat'));
index = S.index;

M = load(modelFile, 'net', 'cfg');
net = M.net;
cfg = M.cfg;
if isempty(opt.Threshold)
    opt.Threshold = cfg.threshold;
end
valNames = {};
if isfield(cfg, 'valCells')
    valNames = cfg.valCells;
end

useGPU = false;
if ~isempty(which('canUseGPU'))
    try
        useGPU = canUseGPU();
    catch
        useGPU = false;
    end
end

report = struct('name', {}, 'split', {}, 'dice', {}, 'iou', {}, ...
    'predFraction', {}, 'trueFraction', {}, 'file', {});

for i = 1:numel(index)
    name = sprintf('%s/%s', index(i).cellLine, index(i).cellName);
    try
        L = load(index(i).file, 'X', 'Y');
        Ytrue = logical(L.Y);

        if opt.FromRaw
            [pred, prob] = segmentCytosol(index(i).hisFile, M, ...
                'Threshold', opt.Threshold, 'KeepLargest', opt.KeepLargest, ...
                'MinArea', opt.MinArea, 'MaxHoleFill', opt.MaxHoleFill, ...
                'SmoothRadius', opt.SmoothRadius);
        else
            prob = predictProbability(net, single(L.X), cfg.stride, useGPU);
            pred = postprocessMask(prob, opt);
        end

        if any(strcmp(valNames, name))
            split = 'val';
        else
            split = 'train';
        end

        rec = struct('name', name, 'split', split, ...
            'dice', dice(pred, Ytrue), 'iou', iou(pred, Ytrue), ...
            'predFraction', mean(pred(:)), 'trueFraction', mean(Ytrue(:)), ...
            'file', index(i).file);
        report(end+1) = rec; %#ok<AGROW>

        tag = regexprep(sprintf('%s_%s_%s', index(i).cellLine, index(i).cellName, split), ...
            '[^A-Za-z0-9_\-]', '_');
        imwrite(overlayImage(single(L.X(:, :, 1)), Ytrue, pred), ...
            fullfile(outDir, sprintf('%s_dice%03.0f.png', tag, 100*rec.dice)));

    catch err
        warning('qcSegmentation:failed', 'Skipping %s: %s', name, err.message);
    end
end

if isempty(report)
    error('qcSegmentation:nothing', 'No cell could be evaluated.');
end

% -------------------------------------------------------------- printout
d = [report.dice];
if opt.SortWorstFirst
    [~, order] = sort(d, 'ascend');
else
    order = 1:numel(report);
end

fprintf('\n%-28s %-6s %-7s %-7s %-9s %-9s\n', ...
    'cell', 'split', 'Dice', 'IoU', 'pred %', 'manual %');
for k = order
    fprintf('%-28s %-6s %-7.3f %-7.3f %-9.1f %-9.1f\n', report(k).name, ...
        report(k).split, report(k).dice, report(k).iou, ...
        100*report(k).predFraction, 100*report(k).trueFraction);
end

isVal = strcmp({report.split}, 'val');
fprintf('\nmean Dice  all cells %.3f', mean(d));
if any(isVal)
    fprintf('   held-out cells %.3f', mean(d(isVal)));
end
fprintf('\nOverlays written to %s\n', outDir);
fprintf('(green = manual only, magenta = network only, grey = agreement)\n');
end % qcSegmentation


% =========================================================================
function rgb = overlayImage(base, truth, pred)
b = mat2gray(base);
rgb = repmat(b, 1, 1, 3);

agree     = truth & pred;
missed    = truth & ~pred;   % network too small
extra     = pred & ~truth;   % network too big

r = rgb(:, :, 1); g = rgb(:, :, 2); bl = rgb(:, :, 3);
r(agree)  = 0.5*r(agree)  + 0.5*0.75;  g(agree)  = 0.5*g(agree)  + 0.5*0.75;  bl(agree) = 0.5*bl(agree) + 0.5*0.75;
r(missed) = 0.2*r(missed); g(missed) = 0.3 + 0.7*g(missed);                    bl(missed) = 0.2*bl(missed);
r(extra)  = 0.3 + 0.7*r(extra);                                                bl(extra) = 0.3 + 0.7*bl(extra);
g(extra)  = 0.2*g(extra);

rgb = im2uint8(cat(3, r, g, bl));
end

function s = dice(pred, truth)
inter = sum(pred(:) & truth(:));
tot   = sum(pred(:)) + sum(truth(:));
if tot == 0, s = 1; else, s = 2*inter/tot; end
end

function s = iou(pred, truth)
inter = sum(pred(:) & truth(:));
uni   = sum(pred(:) | truth(:));
if uni == 0, s = 1; else, s = inter/uni; end
end
