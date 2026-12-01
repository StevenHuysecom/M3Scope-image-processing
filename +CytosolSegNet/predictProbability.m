function prob = predictProbability(net, X, stride, useGPU)
%PREDICTPROBABILITY  Run the U-Net on a full feature image.
%
%   PROB = PREDICTPROBABILITY(NET, X, STRIDE, USEGPU) returns an H x W
%   single array of cytosol probabilities for the H x W x C input X.
%
%   The image is symmetrically padded to a multiple of STRIDE (= 2^Depth)
%   so that the encoder/decoder sizes match, then cropped back.  Padding is
%   'symmetric' rather than zeros so the network does not see an artificial
%   dark border.
%
%   Part of the CytosolSegNet toolbox.

if nargin < 4 || isempty(useGPU)
    useGPU = false;
end

[H, W, ~] = size(X);
padH = mod(-H, stride);
padW = mod(-W, stride);

if padH > 0 || padW > 0
    Xp = padarray(X, [padH padW 0], 'symmetric', 'post');
else
    Xp = X;
end

dlX = dlarray(single(Xp), 'SSCB');
if useGPU
    dlX = gpuArray(dlX);
end

dlY = predict(net, dlX);
prob = gather(extractdata(dlY));
prob = single(prob(1:H, 1:W, 1, 1));
end
