function mask = postprocessMask(prob, opt)
%POSTPROCESSMASK  Turn a probability map into the final cytosol mask.
%
%   MASK = POSTPROCESSMASK(PROB, OPT) where OPT has the fields
%     Threshold     probability cut-off
%     MinArea       remove connected components smaller than this (px)
%     KeepLargest   keep only the largest component (true/false)
%     MaxHoleFill   fill holes smaller than this (px) - keep it far below a
%                   nucleus area, the nuclei must stay excluded
%     SmoothRadius  optional morphological opening/closing radius (0 = off)
%
%   Deliberately NO IMFILL: in this dataset the nuclei are cut out of the
%   cytosol mask, so the mask legitimately has large holes.
%
%   Part of the CytosolSegNet toolbox.

mask = prob >= opt.Threshold;

if isfield(opt, 'SmoothRadius') && opt.SmoothRadius > 0
    se = strel('disk', opt.SmoothRadius);
    mask = imopen(mask, se);
    mask = imclose(mask, se);
end

if isfield(opt, 'MinArea') && opt.MinArea > 0
    mask = bwareaopen(mask, opt.MinArea);
end

if isfield(opt, 'KeepLargest') && opt.KeepLargest
    cc = bwconncomp(mask, 8);
    if cc.NumObjects > 1
        counts = cellfun(@numel, cc.PixelIdxList);
        [~, keep] = max(counts);
        mask = false(size(mask));
        mask(cc.PixelIdxList{keep}) = true;
    end
end

if isfield(opt, 'MaxHoleFill') && opt.MaxHoleFill > 0
    holes    = ~mask;
    bigHoles = bwareaopen(holes, opt.MaxHoleFill + 1);
    mask     = mask | (holes & ~bigHoles);
end
end
