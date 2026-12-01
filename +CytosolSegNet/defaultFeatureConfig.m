function fcfg = defaultFeatureConfig()
%DEFAULTFEATURECONFIG  Settings that turn a movie into the network's input.
%
%   These settings are stored inside the trained model file and reused at
%   inference time, so training and application always see *identical*
%   preprocessing.  Do not change them between training and inference - if
%   you want different features, retrain.
%
%   Fields
%     Channels      cell array, any subset/order of
%                     'mean'      temporal mean            (where particles live)
%                     'robustmax' max of a short moving average of frames
%                                 (the territory explored by the particles,
%                                  without single-frame hot pixels)
%                     'std'       temporal standard deviation
%                     'motion'    mean |frame(t) - frame(t-1)|  (activity)
%     SmoothWindow  frames averaged before taking the max (odd, >=1)
%     MaxFrames     Inf = use every frame; otherwise evenly spaced subset
%     ChunkSize     frames read from disk at a time (memory vs speed)
%     ScaleLowPct   lower percentile used for per-image robust scaling
%     ScaleHighPct  upper percentile
%     ClipLow/High  values are clipped to this range after scaling
%
%   Part of the CytosolSegNet toolbox.

fcfg = struct( ...
    'Channels',     {{'mean', 'robustmax', 'std', 'motion'}}, ...
    'SmoothWindow', 3, ...
    'MaxFrames',    Inf, ...
    'ChunkSize',    50, ...
    'ScaleLowPct',  1, ...
    'ScaleHighPct', 99.5, ...
    'ClipLow',      -1, ...
    'ClipHigh',     4);
end
