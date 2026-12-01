function [cytoMask, out] = segmentCytoplasm(mov, varargin)
%SEGMENTCYTOPLASM  Segment cytoplasm from a nanoparticle-tracking movie.
%
%   CYTOMASK = SEGMENTCYTOPLASM(TIFPATH) reads a multi-frame TIFF stack and
%   returns a logical mask that is TRUE on cytoplasm and FALSE on background
%   and on locally-dim interior regions (nucleus and similar dark blobs).
%
%   CYTOMASK = SEGMENTCYTOPLASM(MOV) same, for a Y-by-X-by-T array.
%
%   CYTOMASK = SEGMENTCYTOPLASM(MAP) same, for a single 2-D map that you
%   computed yourself (e.g. the temporal-mean image you were already
%   plotting). Everything downstream of the feature computation is identical,
%   so this is the quickest way to try parameters on a map you can see.
%
%   [CYTOMASK, OUT] = SEGMENTCYTOPLASM(...) also returns:
%       OUT.meanImg    temporal mean
%       OUT.stdImg     temporal std of the detrended signal (fluctuations)
%       OUT.score      combined, smoothed [0 1] map used for segmentation
%       OUT.cellMask   whole-cell footprint (cytoplasm + dim regions)
%       OUT.dimMask    the regions that were cut out
%       OUT.relDepth   relative local depth map (the criterion, see below)
%       OUT.locBg      the local background estimate
%       OUT.thrCell    threshold applied to OUT.score
%       OUT.thrDepth   threshold applied to OUT.relDepth
%       OUT.params     the parameter struct actually used
%
% ---------------------------------------------------------------------------
% HOW THE DIM REGIONS ARE CUT OUT ("local background")
% ---------------------------------------------------------------------------
%   A global threshold cannot separate the nucleus from the background,
%   because both are dark. What distinguishes them is that the nucleus is
%   dark *relative to what surrounds it* while the background is not.
%
%   So for every pixel inside the cell a LOCAL BACKGROUND is estimated: a
%   grayscale morphological closing with a disk of radius R, evaluated only
%   over cell pixels. That closing is, by construction, "what the cell would
%   look like if the dark blobs smaller than R were not there". The criterion
%   is then the RELATIVE LOCAL DEPTH
%
%       relDepth = (localBackground - score) / (localBackground - background)
%
%   i.e. the fraction of the locally available signal that is missing at that
%   pixel. It is dimensionless: 0.3 means "30 % dimmer than its own
%   surroundings", whatever the exposure, the gain or the particle loading.
%   That is what makes it transfer between samples. R is likewise not a fixed
%   number of pixels but a fraction of the cell's own radius (DepthScale), so
%   it rescales with the cell.
%
%   Regions with relDepth above the threshold are cut out, provided they are
%   big enough (MinDimAreaFrac) and deep enough (MinRelDepth). That last test
%   is the safety catch: on a cell with no visible nucleus, nothing is deep
%   enough and nothing is removed.
%
% ---------------------------------------------------------------------------
% OPTIONS
% ---------------------------------------------------------------------------
%   -- feature computation (ignored when the input is already a 2-D map) --
%   'MaxFrames'        Inf    use at most this many frames (evenly spaced)
%   'DetrendWindow'    21     moving-average window (frames) removed from each
%                             pixel trace before the temporal std is taken;
%                             kills bleaching, keeps diffusion flicker
%   'SmoothSigma'      2      Gaussian smoothing (px) of the feature maps
%   'Weights'          [.5 .5] weight of [meanImg stdImg] in the score
%
%   -- cell footprint ------------------------------------------------------
%   'Footprint'        'otsu'  how to separate cell from background:
%                             'hysteresis' - generous. Otsu gives seeds, which
%                                       are then grown into everything
%                                       connected to them above a lower
%                                       threshold. Dim parts of the cell stay
%                                       inside the footprint (they touch the
%                                       bright cytoplasm), while dim patches
%                                       in the background stay out (no seed).
%                                       The local-depth step, not an arbitrary
%                                       global threshold, then decides what to
%                                       cut. Use this with a larger DepthScale
%                                       (~0.55) if you want dim regions that
%                                       run out to the cell margin cut too.
%                             'otsu'  - DEFAULT. Plain Otsu on the score. Dim
%                                       cell margins fall outside the footprint
%                                       rather than being cut explicitly, which
%                                       on real cells usually lands closer to
%                                       where you would draw the edge by hand.
%   'LowFactor'        0.35   only for 'hysteresis': the lower threshold sits
%                             this fraction of the way from the background
%                             level up to the Otsu threshold. Larger = tighter
%                             footprint. Dimensionless, so it transfers.
%   'ThreshFactor'     1.0    multiplies the footprint threshold (>1 stricter)
%   'CloseRadius'      5      morphological closing radius (px)
%   'OpenRadius'       3      morphological opening radius (px)
%   'MinCellArea'      500    discard objects smaller than this (px)
%   'FillHoles'        true   fill enclosed holes in the footprint
%   'ExcludeBorderCells' false remove cells touching the image border
%
%   -- cutting out the dim regions -----------------------------------------
%   'CutDimRegions'    true   set false to return the whole-cell footprint
%   'DepthScale'       0.35   radius of the local-background disk, as a
%                             fraction of the cell's equivalent radius. Must
%                             be larger than the dim blobs you want to cut and
%                             smaller than the cell. 0.3-0.5 is the useful
%                             range; too large starts eating real cytoplasm.
%   'DepthThresh'      'auto' 'auto' = Otsu on the in-cell relDepth values,
%                             or give a number in [0 1] to fix it.
%   'MinRelDepth'      0.12   a region must be at least this much dimmer than
%                             its local surroundings to be cut at all. This is
%                             what stops the algorithm inventing a nucleus in
%                             a cell that hasn't got a visible one.
%   'MinDimAreaFrac'   0.02   dim region must be at least this fraction of its
%                             cell's area
%   'MaxDimAreaFrac'   0.70   ... and at most this fraction
%   'DropBorderDim'    true   discard dim regions touching the image border
%                             (these are edge artefacts, not nuclei)
%   'DimOpenRadius'    3      opening radius applied to the dim regions
%   'RefineEdges'      true   after a dim region is detected, re-delineate its
%                             border with an Otsu threshold computed in a local
%                             ring around it. Detection stays scale-free;
%                             delineation gets the crisp edge back.
%
%   -- output ---------------------------------------------------------------
%   'MinCytoArea'      300    drop cytoplasm fragments smaller than this (px)
%   'Preview'          false  show a diagnostic figure
%
%   EXAMPLES
%       % whole movie
%       m = segmentCytoplasm('calibratedPlane1.tif', 'Preview', true);
%
%       % try parameters on a map you already have on screen
%       [m, out] = segmentCytoplasm(meanImage, 'Preview', true);
%
%       % cut more aggressively
%       m = segmentCytoplasm(mov, 'DepthScale', 0.5, 'DepthThresh', 0.2);
%
%   Requires the Image Processing Toolbox.

% ---------------------------------------------------------------- parameters
p = inputParser;
p.FunctionName = 'segmentCytoplasm';
addParameter(p, 'MaxFrames',          Inf,     @(x) isscalar(x) && x > 1);
addParameter(p, 'DetrendWindow',      21,      @(x) isscalar(x) && x > 1);
addParameter(p, 'SmoothSigma',        2,       @(x) isscalar(x) && x >= 0);
addParameter(p, 'Weights',            [.5 .5], @(x) numel(x) == 2);
addParameter(p, 'Footprint',          'otsu',  @(x) ischar(x) || isstring(x));
addParameter(p, 'LowFactor',          0.35,    @isscalar);
addParameter(p, 'ThreshFactor',       0.25,     @isscalar);
addParameter(p, 'CloseRadius',        5,       @isscalar);
addParameter(p, 'OpenRadius',         3,       @isscalar);
addParameter(p, 'MinCellArea',        500,     @isscalar);
addParameter(p, 'FillHoles',          true,    @islogical);
addParameter(p, 'ExcludeBorderCells', false,   @islogical);
addParameter(p, 'CutDimRegions',      true,    @islogical);
addParameter(p, 'DepthScale',         0.35,    @isscalar);
addParameter(p, 'DepthThresh',        'auto',  @(x) isscalar(x) || ischar(x) || isstring(x));
addParameter(p, 'MinRelDepth',        0.12,    @isscalar);
addParameter(p, 'MinDimAreaFrac',     0.02,    @isscalar);
addParameter(p, 'MaxDimAreaFrac',     0.70,    @isscalar);
addParameter(p, 'DropBorderDim',      true,    @islogical);
addParameter(p, 'DimOpenRadius',      3,       @isscalar);
addParameter(p, 'RefineEdges',        true,    @islogical);
addParameter(p, 'MinCytoArea',        300,     @isscalar);
addParameter(p, 'Preview',            false,   @islogical);
parse(p, varargin{:});
prm = p.Results;
prm.Weights = prm.Weights(:).' / sum(prm.Weights);

% ------------------------------------------------------------------- input
mov = double(mov);
[H, W, T] = size(mov);
if T < 3
    error('segmentCytoplasm:tooFewFrames', ...
        ['Need at least 3 frames; got %d. This method relies on temporal ' ...
         'fluctuations. Pass a 2-D map instead if that is what you have.'], T);
end

% ------------------------------------ feature maps (blocked over rows)
meanImg = zeros(H, W, 'single');
stdImg  = zeros(H, W, 'single');
win = min(max(3, round(prm.DetrendWindow)), T);
blk = max(1, floor(2e7 / max(W * T, 1)));
for r0 = 1:blk:H
    r = r0:min(r0 + blk - 1, H);
    B = mov(r, :, :);
    meanImg(r, :) = mean(B, 3);
    if isfinite(prm.DetrendWindow) && win < T
        B = B - movingMean3(B, win);
    else
        B = B - mean(B, 3);
    end
    stdImg(r, :) = std(B, 0, 3);
end
clear B mov

% ------------------------------------------------------------------ score
meanS = smoothMap(meanImg, prm.SmoothSigma);
score = robustNorm(meanS);
[H, W] = size(score);

% ---------------------------------------------------- step 1: cell footprint
thHigh = min(max(otsuThresh(score) * prm.ThreshFactor, 0), 1);
switch lower(char(prm.Footprint))
    case 'otsu'
        thr = thHigh;
        cellMask = score > thr;
    case 'hysteresis'
        % Seeds = confidently-cell pixels (Otsu). Grow them into everything
        % connected that is above a lower threshold placed a fixed fraction
        % of the way from background up to Otsu. Dim parts of the cell get
        % pulled in because they touch the bright cytoplasm; dim patches in
        % the background do not, because they contain no seed.
        bg0  = backgroundLevel(score);
        thr  = bg0 + prm.LowFactor * (thHigh - bg0);
        seed = bwareaopen(score > thHigh, round(prm.MinCellArea));
        low  = score > thr;
        cellMask = imreconstruct(seed & low, low);
    otherwise
        error('segmentCytoplasm:badFootprint', ...
            '''Footprint'' must be ''hysteresis'' or ''otsu'', got ''%s''.', ...
            char(prm.Footprint));
end
cellMask = morphDisk(cellMask, prm.CloseRadius, 'close');
if prm.FillHoles, cellMask = imfill(cellMask, 'holes'); end
cellMask = morphDisk(cellMask, prm.OpenRadius, 'open');
if prm.FillHoles, cellMask = imfill(cellMask, 'holes'); end
cellMask = bwareaopen(cellMask, round(prm.MinCellArea));
if prm.ExcludeBorderCells, cellMask = imclearborder(cellMask); end

% -------------------------------------- step 2: cut out locally-dim regions
dimMask  = false(H, W);
relDepth = zeros(H, W, 'single');
locBg    = zeros(H, W, 'single');
thrDepth = NaN;

if prm.CutDimRegions && any(cellMask(:))
    bgLevel = backgroundLevel(score, cellMask);

    CC = bwconncomp(cellMask);
    for c = 1:CC.NumObjects
        pix = CC.PixelIdxList{c};
        thisCell = false(H, W); thisCell(pix) = true;

        Rcell = sqrt(numel(pix) / pi);
        R     = min(max(round(prm.DepthScale * Rcell), 3), 400);

        L = maskedClosing(score, thisCell, R);
        rel = (L - score) ./ max(L - bgLevel, eps('single'));
        rel(~thisCell) = 0;
        rel = min(max(rel, 0), 1);
        rel = smoothMap(rel, prm.SmoothSigma);
        rel(~thisCell) = 0;

        relDepth(pix) = rel(pix);
        locBg(pix)    = L(pix);

        if ischar(prm.DepthThresh) || isstring(prm.DepthThresh)
            tD = otsuThresh(rel(pix));
        else
            tD = prm.DepthThresh;
        end
        tD = max(tD, prm.MinRelDepth);
        thrDepth = tD;

        cand = thisCell & (rel > tD);
        cand = morphDisk(cand, prm.DimOpenRadius, 'open');
        cand = imfill(cand, 'holes');

        cellArea = numel(pix);
        CD = bwconncomp(cand);
        for k = 1:CD.NumObjects
            q = CD.PixelIdxList{k};
            a = numel(q);
            if a < prm.MinDimAreaFrac * cellArea, continue; end
            if a > prm.MaxDimAreaFrac * cellArea, continue; end
            if median(rel(q)) < prm.MinRelDepth, continue; end

            core = false(H, W); core(q) = true;
            if prm.RefineEdges
                core = refineDimRegion(score, thisCell, core, R);
            end
            dimMask = dimMask | core;
        end
    end

    if prm.DropBorderDim
        dimMask = imclearborder(dimMask);
    end
    dimMask = imfill(dimMask, 'holes');
end

% -------------------------------------------------------------- cytoplasm
cytoMask = cellMask & ~dimMask;
cytoMask = morphDisk(cytoMask, max(1, round(prm.OpenRadius / 2)), 'open');
cytoMask = bwareaopen(cytoMask, round(prm.MinCytoArea));

out = struct('meanImg', meanImg, 'stdImg', stdImg, 'score', score, ...
    'cellMask', cellMask, 'dimMask', dimMask, 'relDepth', relDepth, ...
    'locBg', locBg, 'thrCell', thr, 'thrDepth', thrDepth, 'params', prm);

if prm.Preview
    previewFigure(score, relDepth, cellMask, dimMask, cytoMask);
end
end

% ========================================================================= %
function refined = refineDimRegion(score, cellMask, core, R)
%REFINEDIMREGION  Sharpen the border of a detected dim region.
%   The relative-depth map is deliberately smooth, so it detects a region
%   reliably but places its edge a little inside the true one. Here the
%   region is re-delineated with an Otsu threshold computed on the score in a
%   local ring around it - a purely local decision, so it stays independent
%   of anything happening elsewhere in the image.
refined = core;
ring = imdilate(core, strel('disk', max(2, round(R / 2)), 0)) & cellMask;
v = score(ring);
if numel(v) < 50 || max(v) - min(v) < eps('single'), return; end

tLoc = otsuThresh(v);
dark = ring & (score < tLoc);
dark = imfill(dark, 'holes');

CC = bwconncomp(dark);
grown = false(size(core));
for i = 1:CC.NumObjects
    if any(core(CC.PixelIdxList{i}))
        grown(CC.PixelIdxList{i}) = true;
    end
end

a0 = nnz(core); a1 = nnz(grown);
if a1 >= 0.5 * a0 && a1 <= 2.5 * a0      % sanity: refuse runaway growth
    refined = grown;
end
end

% ------------------------------------------------------------------------- %
function L = maskedClosing(I, mask, R, target)
%MASKEDCLOSING  Grayscale closing with a disk of radius R, using only pixels
%   inside MASK. Done on a downsampled copy so the cost does not grow with R.
if nargin < 4, target = 12; end
s = max(1, round(R / target));

if s > 1
    Iw = imresize(double(I) .* double(mask), 1 / s, 'bilinear');
    Mw = imresize(double(mask),              1 / s, 'bilinear');
    Id = Iw ./ max(Mw, eps);
    Md = Mw > 0.5;
    if ~any(Md(:)), L = zeros(size(I), 'like', I); return; end
    Id(~Md) = -Inf;
    Ld = imclose(Id, strel('disk', max(1, round(R / s)), 0));
    fin = isfinite(Ld);
    Ld(~fin) = max(Ld(fin));
    L = cast(imresize(Ld, size(I), 'bilinear'), 'like', I);
else
    M = double(I); M(~mask) = -Inf;
    Ld = imclose(M, strel('disk', R, 0));
    fin = isfinite(Ld);
    Ld(~fin) = max(Ld(fin));
    L = cast(Ld, 'like', I);
end
end

% ------------------------------------------------------------------------- %
function [lvl, sg] = backgroundLevel(score, cellMask)
%BACKGROUNDLEVEL  Robust level and spread of the background.
%   With no mask, the background is taken as everything below the median
%   (the background usually dominates the frame); with a mask, as everything
%   outside the dilated cells.
if nargin > 1 && any(cellMask(:))
    v = score(~imdilate(cellMask, strel('disk', 10, 0)));
    if numel(v) < 100, v = score(~cellMask); end
else
    v = score(:);
    v = v(v <= median(v));
end
v = double(v(isfinite(v)));
if isempty(v), lvl = 0; sg = eps; return; end
lvl = median(v);
sg  = max(1.4826 * median(abs(v - lvl)), eps);
end

% ------------------------------------------------------------------------- %
function mov = readTiffStack(fname, maxFrames)
info = imfinfo(fname);
nT   = numel(info);
idx  = 1:nT;
if isfinite(maxFrames) && nT > maxFrames
    idx = unique(round(linspace(1, nT, maxFrames)));
end
mov = zeros(info(1).Height, info(1).Width, numel(idx), 'single');

useTiff = true;
try
    t = Tiff(fname, 'r');
catch
    useTiff = false;
end

if useTiff
    cleanupObj = onCleanup(@() close(t)); %#ok<NASGU>
    for k = 1:numel(idx)
        t.setDirectory(idx(k));
        f = t.read();
        if ndims(f) == 3, f = f(:, :, 1); end
        mov(:, :, k) = single(f);
    end
else
    for k = 1:numel(idx)
        f = imread(fname, 'Index', idx(k), 'Info', info);
        if ndims(f) == 3, f = f(:, :, 1); end
        mov(:, :, k) = single(f);
    end
end
end

% ------------------------------------------------------------------------- %
function M = movingMean3(A, w)
%MOVINGMEAN3  Centred moving average along dim 3, shrinking at the endpoints.
[h, wd, t] = size(A);
w = 2 * floor(w / 2) + 1;
if w >= t
    M = repmat(mean(A, 3), [1 1 t]);
    return
end
half = (w - 1) / 2;
C = cumsum(double(A), 3);
C = cat(3, zeros(h, wd, 'double'), C);
j  = 1:t;
i1 = max(j - half, 1);
i2 = min(j + half, t);
n  = reshape(i2 - i1 + 1, 1, 1, t);
M  = cast((C(:, :, i2 + 1) - C(:, :, i1)) ./ n, 'like', A);
end

% ------------------------------------------------------------------------- %
function M = smoothMap(M, sigma)
if sigma > 0
    M = imgaussfilt(M, sigma);
end
end

% ------------------------------------------------------------------------- %
function N = robustNorm(M, loPct, hiPct)
if nargin < 2, loPct = 1;  end
if nargin < 3, hiPct = 99; end
v = sort(double(M(isfinite(M))));
if isempty(v), N = zeros(size(M)); return; end
lo = v(max(1, round(loPct / 100 * numel(v))));
hi = v(max(1, round(hiPct / 100 * numel(v))));
if hi <= lo, hi = lo + eps; end
N = min(max((double(M) - lo) / (hi - lo), 0), 1);
end

% ------------------------------------------------------------------------- %
function t = otsuThresh(v, nbins)
%OTSUTHRESH  Otsu's threshold in the units of V (works on vectors and images).
if nargin < 2, nbins = 256; end
v  = double(v(:)); v = v(isfinite(v));
lo = min(v); hi = max(v);
if isempty(v) || hi <= lo, t = lo; return; end
idx = min(floor((v - lo) / (hi - lo) * nbins) + 1, nbins);
h   = accumarray(idx, 1, [nbins 1]);
ctr = lo + (hi - lo) * ((1:nbins)' - 0.5) / nbins;
pp    = h / sum(h);
omega = cumsum(pp);
mu    = cumsum(pp .* ctr);
den   = omega .* (1 - omega);
sigB  = (mu(end) * omega - mu).^2 ./ den;
sigB(den <= 0) = -Inf;
[~, k] = max(sigB);
t = ctr(k);
end

% ------------------------------------------------------------------------- %
function B = morphDisk(B, r, op)
r = round(r);
if r < 1, return; end
se = strel('disk', r, 0);
switch op
    case 'close',  B = imclose(B, se);
    case 'open',   B = imopen(B, se);
    case 'erode',  B = imerode(B, se);
    case 'dilate', B = imdilate(B, se);
end
end

% ------------------------------------------------------------------------- %
function previewFigure(score, relDepth, cellMask, dimMask, cytoMask)
figure('Color', 'w', 'Name', 'segmentCytoplasm', 'NumberTitle', 'off');

subplot(2, 2, 1); imshow(score, [0 1]);      title('score');
subplot(2, 2, 2); imshow(relDepth, [0 0.5]); title('relative local depth');
subplot(2, 2, 3); imshow(cellMask);          title('cell footprint');

subplot(2, 2, 4);
rgb = repmat(mat2gray(score), 1, 1, 3);
g = bwperim(cytoMask); r = bwperim(dimMask);
c1 = rgb(:, :, 1); c2 = rgb(:, :, 2); c3 = rgb(:, :, 3);
c1(g) = 0; c2(g) = 1; c3(g) = 0;
c1(r) = 1; c2(r) = 0; c3(r) = 0;
imshow(cat(3, c1, c2, c3));
title('cytoplasm (green) / cut out (red)');
end