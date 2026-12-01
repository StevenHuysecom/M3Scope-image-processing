function index = buildSegmentationDataset(rootFolders, outDir, varargin)
%BUILDSEGMENTATIONDATASET  Turn manually calibrated cells into training data.
%
%   INDEX = BUILDSEGMENTATIONDATASET(ROOTS, OUTDIR) walks ROOTS (a folder or
%   a cell array of folders), finds every cell folder that contains a
%   manually segmented movie, and writes one .mat file per cell into OUTDIR
%   containing
%       X     H x W x C single   network input (temporal projections)
%       Y     H x W logical      cytosol mask derived from the manual work
%       meta  struct             provenance + QC numbers
%
%   Expected layout (only the last two levels actually matter):
%       <root>\<condition>\<cellLine>\<Cell#>\something.HIS
%       <root>\<condition>\<cellLine>\<Cell#>\calibrated1\calibratedPlane1.tif
%
%   Name/value options
%     'MaskSubfolder'    default 'calibrated1'
%     'MaskFilePattern'  default 'calibratedPlane*.tif'
%     'MinObjectArea'    px, remove label specks smaller than this (500)
%     'MaxHoleFill'      px, close label holes smaller than this (100).
%                        Keep this WELL below a nucleus area - the nuclei
%                        are supposed to stay excluded from the mask.
%     'MaxLabelFrames'   frames of the calibrated TIFF used to build the
%                        mask (Inf = all; more frames = fewer speckle holes)
%     'FeatureConfig'    struct from DEFAULTFEATURECONFIG
%     'SavePreviews'     write a QC PNG per cell (true)
%     'Overwrite'        recompute cells that are already done (false)
%     'Verbose'          progress printing (true)
%
%   HOW THE MASK IS RECOVERED
%   The calibrated movie has non-cytosol pixels set to NaN or to 0 for the
%   whole video.  Both conventions are detected automatically:
%     * if NaNs are present, cytosol = pixels that are never NaN;
%     * otherwise,           cytosol = pixels that are non-zero in at least
%       one frame (checked over many frames, then de-speckled).
%   Holes larger than 'MaxHoleFill' are preserved on purpose, because that
%   is where the nuclei are.
%
%   Part of the CytosolSegNet toolbox.

opt = struct( ...
    'MaskSubfolder',   'calibrated1', ...
    'MaskFilePattern', 'calibratedPlane*.tif', ...
    'MinObjectArea',   500, ...
    'MaxHoleFill',     100, ...
    'MaxLabelFrames',  Inf, ...
    'FeatureConfig',   [], ...
    'SavePreviews',    true, ...
    'Overwrite',       false, ...
    'Verbose',         true);
opt = parseOpts(opt, varargin, 'buildSegmentationDataset');

if isempty(opt.FeatureConfig)
    opt.FeatureConfig = defaultFeatureConfig();
end
if ischar(rootFolders) || isstring(rootFolders)
    rootFolders = cellstr(rootFolders);
end
if exist(outDir, 'dir') ~= 7
    mkdir(outDir);
end
previewDir = fullfile(outDir, 'previews');
if opt.SavePreviews && exist(previewDir, 'dir') ~= 7
    mkdir(previewDir);
end

% ------------------------------------------------------------- find cells
maskFiles = {};
for r = 1:numel(rootFolders)
    root = char(rootFolders{r});
    if exist(root, 'dir') ~= 7
        warning('buildSegmentationDataset:noRoot', 'Skipping missing folder: %s', root);
        continue
    end
    hits = dir(fullfile(root, '**', opt.MaskSubfolder, opt.MaskFilePattern));
    for k = 1:numel(hits)
        if ~hits(k).isdir
            maskFiles{end+1} = fullfile(hits(k).folder, hits(k).name); %#ok<AGROW>
        end
    end
end
maskFiles = unique(maskFiles);

if isempty(maskFiles)
    error('buildSegmentationDataset:nothingFound', ...
        ['No files matching %s\\%s were found under the given root(s). ', ...
         'Check the paths and the ''MaskSubfolder''/''MaskFilePattern'' options.'], ...
        opt.MaskSubfolder, opt.MaskFilePattern);
end

if opt.Verbose
    fprintf('Found %d calibrated movies.\n', numel(maskFiles));
end

% --------------------------------------------------------------- process
records = struct('file', {}, 'cellLine', {}, 'cellName', {}, 'condition', {}, ...
    'experiment', {}, 'hisFile', {}, 'maskFile', {}, 'frames', {}, ...
    'fgFraction', {}, 'maskMode', {}, 'flag', {});

for k = 1:numel(maskFiles)
    maskFile = maskFiles{k};
    cellDir  = fileparts(fileparts(maskFile));

    [cellLine, cellName, condition, experiment] = describeCell(cellDir);
    tag  = sanitize(sprintf('%s_%s_%s_%s', experiment, condition, cellLine, cellName));
    outFile = fullfile(outDir, [tag '.mat']);

    if opt.Verbose
        fprintf('[%3d/%3d] %s ... ', k, numel(maskFiles), tag);
    end

    if exist(outFile, 'file') == 2 && ~opt.Overwrite
        reused = false;
        try
            S = load(outFile, 'meta');
            records(end+1) = metaToRecord(outFile, S.meta); %#ok<AGROW>
            reused = true;
        catch
            reused = false;   % stale/incompatible file, just rebuild it
        end
        if reused
            if opt.Verbose, fprintf('cached\n'); end
            continue
        end
    end

    try
        hisFile = findHISFile(cellDir);

        % ---- label ------------------------------------------------------
        [Y, maskMode, rawFg] = maskFromCalibratedMovie(maskFile, opt);

        % ---- input ------------------------------------------------------
        mvInfo = openMovie(hisFile);
        if mvInfo.height ~= size(Y, 1) || mvInfo.width ~= size(Y, 2)
            error('buildSegmentationDataset:sizeMismatch', ...
                'HIS is %dx%d but the calibrated TIFF is %dx%d.', ...
                mvInfo.height, mvInfo.width, size(Y, 1), size(Y, 2));
        end
        X = computeMovieFeatures(mvInfo, opt.FeatureConfig);

        fgFraction = mean(Y(:));
        flag = '';
        if fgFraction < 0.02
            flag = 'tiny-foreground';
        elseif fgFraction > 0.95
            flag = 'almost-everything-foreground';
        elseif abs(fgFraction - rawFg) > 0.05
            flag = 'cleanup-changed-mask-a-lot';
        end

        meta = struct('cellLine', cellLine, 'cellName', cellName, ...
            'condition', condition, 'experiment', experiment, ...
            'hisFile', hisFile, 'maskFile', maskFile, ...
            'frames', mvInfo.frames, 'fgFraction', fgFraction, ...
            'maskMode', maskMode, 'flag', flag, ...
            'featureConfig', opt.FeatureConfig, ...
            'createdOn', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));

        save(outFile, 'X', 'Y', 'meta', '-v7');

        if opt.SavePreviews
            imwrite(makePreview(X, Y), fullfile(previewDir, [tag '.png']));
        end

        records(end+1) = metaToRecord(outFile, meta); %#ok<AGROW>

        if opt.Verbose
            if isempty(flag)
                fprintf('ok (%.0f%% cytosol, %d frames)\n', 100*fgFraction, mvInfo.frames);
            else
                fprintf('ok but CHECK: %s (%.0f%% cytosol)\n', flag, 100*fgFraction);
            end
        end

    catch err
        warning('buildSegmentationDataset:cellFailed', ...
            'Skipping %s: %s', cellDir, err.message);
        if opt.Verbose, fprintf('FAILED\n'); end
    end
end

if isempty(records)
    error('buildSegmentationDataset:allFailed', 'No cell could be processed.');
end

index = records;
save(fullfile(outDir, 'dataset_index.mat'), 'index');
try
    writetable(struct2table(index), fullfile(outDir, 'dataset_index.csv'));
catch
    % writetable is optional, the .mat index is what the trainer reads
end

if opt.Verbose
    flagged = sum(~cellfun(@isempty, {records.flag}));
    fprintf('\nDataset ready: %d cells in %s\n', numel(records), outDir);
    if flagged > 0
        fprintf('%d cell(s) flagged - look at the previews before training.\n', flagged);
    end
    lines = unique({records.cellLine});
    for i = 1:numel(lines)
        fprintf('  %-10s %d cells\n', lines{i}, sum(strcmp({records.cellLine}, lines{i})));
    end
end
end % buildSegmentationDataset


% =========================================================================
function [mask, mode, rawFg] = maskFromCalibratedMovie(maskFile, opt)
%MASKFROMCALIBRATEDMOVIE  Recover the binary cytosol mask from the TIFF.

mv = openMovie(maskFile);
T  = mv.frames;
if isfinite(opt.MaxLabelFrames) && T > opt.MaxLabelFrames
    idx = unique(round(linspace(1, T, opt.MaxLabelFrames)));
else
    idx = 1:T;
end

nanCount = zeros(mv.height, mv.width);
nzCount  = zeros(mv.height, mv.width);

chunk = 50;
for a = 1:chunk:numel(idx)
    b = min(a + chunk - 1, numel(idx));
    block = mv.read(idx(a:b));
    bad = ~isfinite(block);
    nanCount = nanCount + sum(bad, 3);
    block(bad) = 0;
    nzCount = nzCount + sum(block ~= 0, 3);
end

neverNaN = (nanCount == 0);
if sum(nanCount(:)) > 0 && mean(neverNaN(:)) < 0.98
    mask = neverNaN;
    mode = 'nan';
else
    mask = nzCount > 0;
    mode = 'zero';
end

rawFg = mean(mask(:));

% de-speckle without touching the nuclei
if opt.MinObjectArea > 1
    mask = bwareaopen(mask, opt.MinObjectArea);
end
if opt.MaxHoleFill > 0
    holes    = ~mask;
    bigHoles = bwareaopen(holes, opt.MaxHoleFill + 1);
    mask     = mask | (holes & ~bigHoles);
end
end


% =========================================================================
function hisFile = findHISFile(cellDir)
%FINDHISFILE  Locate the raw movie next to the calibrated folder.

hits = [dir(fullfile(cellDir, '*.HIS')); dir(fullfile(cellDir, '*.his'))];
if isempty(hits)
    error('buildSegmentationDataset:noHIS', 'No .HIS file in %s', cellDir);
end

names = cell(numel(hits), 1);
for i = 1:numel(hits)
    names{i} = fullfile(hits(i).folder, hits(i).name);
end
[~, ia] = unique(lower(names));
hits = hits(sort(ia));

% prefer the conventional name, otherwise the biggest file
isCell = strcmpi({hits.name}, 'cell.HIS');
if any(isCell)
    pick = find(isCell, 1);
else
    [~, pick] = max([hits.bytes]);
end
hisFile = fullfile(hits(pick).folder, hits(pick).name);
end


% =========================================================================
function [cellLine, cellName, condition, experiment] = describeCell(cellDir)
parts = strsplit(strrep(cellDir, '/', filesep), filesep);
parts = parts(~cellfun(@isempty, parts));
getPart = @(n) subsref_safe(parts, numel(parts) - n);
cellName   = getPart(0);
cellLine   = getPart(1);
condition  = getPart(2);
experiment = getPart(3);
end

function s = subsref_safe(parts, i)
if i >= 1 && i <= numel(parts)
    s = parts{i};
else
    s = 'unknown';
end
end


% =========================================================================
function rec = metaToRecord(outFile, meta)
rec = struct('file', outFile, 'cellLine', meta.cellLine, ...
    'cellName', meta.cellName, 'condition', meta.condition, ...
    'experiment', meta.experiment, 'hisFile', meta.hisFile, ...
    'maskFile', meta.maskFile, 'frames', meta.frames, ...
    'fgFraction', meta.fgFraction, 'maskMode', meta.maskMode, ...
    'flag', meta.flag);
end


% =========================================================================
function rgb = makePreview(X, Y)
%MAKEPREVIEW  Channel montage plus the label outline, for eyeballing.

nCh = size(X, 3);
tiles = cell(1, nCh);
for c = 1:nCh
    tiles{c} = toUint8(X(:, :, c));
end
% pad to an even number of tiles
if mod(nCh, 2) == 1
    tiles{end+1} = zeros(size(X, 1), size(X, 2), 'uint8');
    nCh = nCh + 1;
end
rows = cell(1, nCh/2);
for r = 1:nCh/2
    rows{r} = [tiles{2*r-1} tiles{2*r}];
end
montage2d = vertcat(rows{:});
rgb = repmat(montage2d, 1, 1, 3);

% outline of the label on the first channel tile
edge = bwperim(Y);
overlay = toUint8(X(:, :, 1));
ov = repmat(overlay, 1, 1, 3);
r = ov(:, :, 1); g = ov(:, :, 2); b = ov(:, :, 3);
r(edge) = 255; g(edge) = 40; b(edge) = 40;
ov = cat(3, r, g, b);

rgb = [ov repmat(zeros(size(overlay), 'uint8'), 1, 1, 3); rgb];
end

function u = toUint8(img)
img = double(img);
lo = min(img(:));
hi = max(img(:));
if hi <= lo, hi = lo + 1; end
u = uint8(255 * (img - lo) / (hi - lo));
end


% =========================================================================
function s = sanitize(s)
s = regexprep(s, '[^A-Za-z0-9_\-]', '_');
s = regexprep(s, '_+', '_');
end


% =========================================================================
function opt = parseOpts(opt, args, fname)
if mod(numel(args), 2) ~= 0
    error([fname ':badArgs'], 'Name/value options must come in pairs.');
end
names = fieldnames(opt);
for k = 1:2:numel(args)
    name = validatestring(args{k}, names, fname);
    opt.(name) = args{k+1};
end
end
