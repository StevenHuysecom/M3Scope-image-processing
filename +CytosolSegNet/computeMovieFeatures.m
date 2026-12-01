function [X, stats] = computeMovieFeatures(source, fcfg)
%COMPUTEMOVIEFEATURES  Collapse a movie into the network's input channels.
%
%   X = COMPUTEMOVIEFEATURES(SOURCE) returns an H x W x C single array.
%   SOURCE is anything OPENMOVIE accepts (.HIS path, .tif path, or an
%   H x W x T array).
%
%   X = COMPUTEMOVIEFEATURES(SOURCE, FCFG) uses the configuration struct
%   FCFG (see DEFAULTFEATURECONFIG).
%
%   [X, STATS] = ... also returns the raw (pre-scaling) percentiles per
%   channel plus the number of frames used - handy for QC.
%
%   WHY PROJECTIONS INSTEAD OF SINGLE FRAMES
%   The manual labels are one static mask per movie, so there is no
%   supervision for frame-to-frame variation.  More importantly, in any
%   single frame the nanoparticles only occupy part of the cytosol; it is
%   the accumulation over time that reveals the whole compartment.  Feeding
%   temporal projections gives the network the same evidence a human uses
%   when scrolling through the stack.
%
%   All accumulators are streaming, so memory stays at O(H*W) regardless of
%   how many frames the movie has.
%
%   Part of the CytosolSegNet toolbox.

if nargin < 2 || isempty(fcfg)
    fcfg = defaultFeatureConfig();
else
    fcfg = mergeConfig(CytosolSegNet.defaultFeatureConfig(), fcfg);
end

mv = CytosolSegNet.openMovie(source);
H = mv.height;
W = mv.width;
T = mv.frames;

% ---- which frames to use ------------------------------------------------
if isfinite(fcfg.MaxFrames) && T > fcfg.MaxFrames
    idx = unique(round(linspace(1, T, fcfg.MaxFrames)));
else
    idx = 1:T;
end
nUsed = numel(idx);

% ---- streaming accumulators --------------------------------------------
sum1      = zeros(H, W, 'double');
sum2      = zeros(H, W, 'double');
motionSum = zeros(H, W, 'double');
motionN   = 0;
runMax    = -inf(H, W, 'single');
haveMax   = false;
prevFrame = [];

win  = max(1, round(fcfg.SmoothWindow));
ring = zeros(H, W, win, 'single');
ringFill = 0;

chunk = max(1, round(fcfg.ChunkSize));
for a = 1:chunk:nUsed
    b = min(a + chunk - 1, nUsed);
    block = mv.read(idx(a:b));
    block(~isfinite(block)) = 0;   % calibrated TIFFs may carry NaNs

    for k = 1:size(block, 3)
        f = block(:, :, k);

        sum1 = sum1 + double(f);
        sum2 = sum2 + double(f).^2;

        if ~isempty(prevFrame)
            motionSum = motionSum + double(abs(f - prevFrame));
            motionN   = motionN + 1;
        end
        prevFrame = f;

        % moving-average buffer -> robust maximum
        ring = circshift(ring, [0 0 -1]);
        ring(:, :, end) = f;
        ringFill = min(ringFill + 1, win);
        if ringFill == win
            runMax = max(runMax, mean(ring, 3));
            haveMax = true;
        end
    end
end

if ~haveMax
    % movie shorter than the smoothing window
    runMax = single(sum1 ./ max(nUsed, 1));
end

meanImg = single(sum1 ./ nUsed);
varImg  = sum2 ./ nUsed - (sum1 ./ nUsed).^2;
stdImg  = single(sqrt(max(varImg, 0)));
if motionN > 0
    motionImg = single(motionSum ./ motionN);
else
    motionImg = zeros(H, W, 'single');
end

% ---- assemble the requested channels -----------------------------------
nCh = numel(fcfg.Channels);
X = zeros(H, W, nCh, 'single');
stats = struct('framesUsed', nUsed, 'channels', {fcfg.Channels}, ...
    'low', zeros(1, nCh), 'high', zeros(1, nCh));

for c = 1:nCh
    switch lower(fcfg.Channels{c})
        case 'mean',      raw = meanImg;
        case 'robustmax', raw = runMax;
        case 'std',       raw = stdImg;
        case 'motion',    raw = motionImg;
        otherwise
            error('computeMovieFeatures:badChannel', ...
                'Unknown feature channel "%s".', fcfg.Channels{c});
    end
    [X(:, :, c), lo, hi] = robustScale(raw, fcfg);
    stats.low(c)  = lo;
    stats.high(c) = hi;
end
end % computeMovieFeatures


% =========================================================================
function [y, lo, hi] = robustScale(img, fcfg)
%ROBUSTSCALE  Per-image percentile scaling (no Statistics Toolbox needed).
%
%   This is what makes the network transferable: absolute intensities
%   depend on laser power, exposure and camera gain, but the *shape* of the
%   scaled image does not.

v = img(:);
v = v(isfinite(v));
if isempty(v)
    y = zeros(size(img), 'single');
    lo = 0; hi = 1;
    return
end
v  = sort(double(v));
lo = pickPercentile(v, fcfg.ScaleLowPct);
hi = pickPercentile(v, fcfg.ScaleHighPct);
span = hi - lo;
if ~isfinite(span) || span <= 0
    span = max(eps, double(max(v) - lo));
end

y = (single(img) - single(lo)) / single(span);
y(~isfinite(y)) = 0;
y = max(single(fcfg.ClipLow), min(single(fcfg.ClipHigh), y));
end


% =========================================================================
function q = pickPercentile(sortedVec, pct)
n = numel(sortedVec);
i = max(1, min(n, round(pct/100 * n)));
q = sortedVec(i);
end


% =========================================================================
function base = mergeConfig(base, user)
f = fieldnames(user);
for k = 1:numel(f)
    base.(f{k}) = user.(f{k});
end
end
