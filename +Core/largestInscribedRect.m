function [rows, cols, info] = largestInscribedRect(Mask, MinSide, Objective)
% LARGESTINSCRIBEDRECT  Largest axis-aligned rectangle fully inside a binary mask.
%
%   [rows, cols, info] = largestInscribedRect(Mask)
%   [rows, cols, info] = largestInscribedRect(Mask, MinSide)
%   [rows, cols, info] = largestInscribedRect(Mask, MinSide, Objective)
%
% Classic O(ny*nx) "largest rectangle in a histogram" scan: for each row,
% maintain the height of the run of consecutive true pixels ending at that
% row, then find the largest rectangle in that histogram with a monotone
% stack.
%
% INPUTS
%   Mask       logical (or numeric 0/1) 2D array. True = inside the cell.
%   MinSide    (optional, default 1) reject rectangles whose height or width
%              is below this. Use it to avoid the degenerate long-thin
%              rectangle that a lobed or elongated cell tends to produce --
%              a 300x4 ROI has a large area but gives you essentially no
%              lag range in one direction, which is useless for fitting a
%              2D Gaussian. A reasonable choice is ~6-8x the expected omega
%              in pixels.
%   Objective  (optional, default 'area')
%              'area'   maximize height*width, tie-break on min(h,w)
%              'square' maximize min(height,width), tie-break on area.
%                       Usually the better choice for ICS: it buys you
%                       isotropic lag range instead of raw pixel count.
%
% OUTPUTS
%   rows, cols  index vectors, so the ROI is Frame(rows, cols). Empty if no
%               rectangle satisfies MinSide.
%   info        struct with fields:
%                 found          logical
%                 rows, cols     as above
%                 height, width  ROI size in pixels
%                 area           height*width
%                 maskArea       number of true pixels in Mask
%                 fractionOfMask area / maskArea
%                 rectPosition   [x y w h], ready for rectangle('Position',...)
%
% NOTE ON SPEED: this is a genuine double loop and costs order tens of ms on
% a 512x512 mask. For a time series where the segmentation does not change
% frame to frame, call this ONCE and pass the result into SACF via the
% 'ROI' option rather than re-solving it for every frame.
%
% Correctness note for MinSide: every valid rectangle is contained in some
% maximal rectangle, and if a contained rectangle satisfies MinSide then so
% does its container (which has larger area and larger min-side). So it is
% safe to search only the maximal rectangles that this scan enumerates.

    if nargin < 2 || isempty(MinSide),   MinSide = 1;        end
    if nargin < 3 || isempty(Objective), Objective = 'area'; end

    M = logical(Mask);
    [ny, nx] = size(M);
    useSquare = strcmpi(Objective, 'square');

    h     = zeros(1, nx);
    stack = zeros(1, nx + 2);

    bestScore = -inf;  bestTie = -inf;
    r0 = 0; r1 = 0; c0 = 0; c1 = 0;

    for i = 1:ny
        h = (h + 1) .* double(M(i, :));   % run of ones ending at row i
        top = 0;

        for j = 1:nx + 1
            if j <= nx, cur = h(j); else, cur = 0; end

            while top > 0 && h(stack(top)) >= cur
                ht  = h(stack(top));
                top = top - 1;
                if top > 0
                    leftIdx = stack(top) + 1;
                else
                    leftIdx = 1;
                end
                rightIdx = j - 1;
                w = rightIdx - leftIdx + 1;

                if ht >= MinSide && w >= MinSide
                    if useSquare
                        score = min(ht, w);  tie = ht * w;
                    else
                        score = ht * w;      tie = min(ht, w);
                    end
                    if score > bestScore || (score == bestScore && tie > bestTie)
                        bestScore = score;  bestTie = tie;
                        r0 = i - ht + 1;    r1 = i;
                        c0 = leftIdx;       c1 = rightIdx;
                    end
                end
            end

            top = top + 1;
            stack(top) = j;
        end
    end

    if bestScore == -inf
        rows = [];  cols = [];
        info = struct('found', false, 'rows', [], 'cols', [], ...
                      'height', 0, 'width', 0, 'area', 0, ...
                      'maskArea', sum(M(:)), 'fractionOfMask', 0, ...
                      'rectPosition', []);
        return
    end

    rows = r0:r1;
    cols = c0:c1;

    H = numel(rows);  W = numel(cols);
    info = struct( ...
        'found',          true, ...
        'rows',           rows, ...
        'cols',           cols, ...
        'height',         H, ...
        'width',          W, ...
        'area',           H * W, ...
        'maskArea',       sum(M(:)), ...
        'fractionOfMask', (H * W) / max(sum(M(:)), 1), ...
        'rectPosition',   [c0 - 0.5, r0 - 0.5, W, H]);
end