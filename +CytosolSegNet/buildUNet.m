function net = buildUNet(numInputChannels, varargin)
%BUILDUNET  A compact U-Net as a dlnetwork, using Deep Learning Toolbox only.
%
%   NET = BUILDUNET(C) builds a U-Net with C input channels and one sigmoid
%   output channel (probability of "cytosol").
%
%   Name/value options
%     'BaseFilters'  filters in the first encoder block (16)
%     'Depth'        number of down/up sampling stages (4)
%     'DropoutRate'  dropout in the bridge (0.2)
%     'ExampleSize'  spatial size used to initialise the weights ([256 256])
%
%   Notes
%   * Deliberately built by hand instead of with UNETLAYERS, because that
%     function lives in the Computer Vision Toolbox.  This one only needs
%     the Deep Learning Toolbox.
%   * There is no input layer, so the same network accepts 256x256 patches
%     during training and full 512x512 images at inference, as long as the
%     size is a multiple of 2^Depth (PREDICTPROBABILITY pads for you).
%
%   Part of the CytosolSegNet toolbox.

opt = struct('BaseFilters', 16, 'Depth', 4, 'DropoutRate', 0.2, ...
             'ExampleSize', [256 256]);
if mod(numel(varargin), 2) ~= 0
    error('buildUNet:badArgs', 'Name/value options must come in pairs.');
end
names = fieldnames(opt);
for k = 1:2:numel(varargin)
    opt.(validatestring(varargin{k}, names, 'buildUNet')) = varargin{k+1};
end

f     = opt.BaseFilters;
depth = opt.Depth;

% ------------------------------------------------------------- encoder
layers = [];
skipNames = cell(depth, 1);
for d = 1:depth
    nf = f * 2^(d-1);
    layers = [layers
        convolution2dLayer(3, nf, 'Padding', 'same', 'Name', sprintf('enc%d_conv1', d))
        batchNormalizationLayer('Name', sprintf('enc%d_bn1', d))
        reluLayer('Name', sprintf('enc%d_relu1', d))
        convolution2dLayer(3, nf, 'Padding', 'same', 'Name', sprintf('enc%d_conv2', d))
        batchNormalizationLayer('Name', sprintf('enc%d_bn2', d))
        reluLayer('Name', sprintf('enc%d_relu2', d))
        maxPooling2dLayer(2, 'Stride', 2, 'Name', sprintf('enc%d_pool', d))]; %#ok<AGROW>
    skipNames{d} = sprintf('enc%d_relu2', d);
end

% -------------------------------------------------------------- bridge
nb = f * 2^depth;
layers = [layers
    convolution2dLayer(3, nb, 'Padding', 'same', 'Name', 'bridge_conv1')
    batchNormalizationLayer('Name', 'bridge_bn1')
    reluLayer('Name', 'bridge_relu1')
    dropoutLayer(opt.DropoutRate, 'Name', 'bridge_drop')
    convolution2dLayer(3, nb, 'Padding', 'same', 'Name', 'bridge_conv2')
    batchNormalizationLayer('Name', 'bridge_bn2')
    reluLayer('Name', 'bridge_relu2')];

lgraph = layerGraph(layers);

% ------------------------------------------------------------- decoder
prev = 'bridge_relu2';
for d = depth:-1:1
    nf = f * 2^(d-1);
    upName  = sprintf('dec%d_up',  d);
    catName = sprintf('dec%d_cat', d);

    lgraph = addLayers(lgraph, ...
        transposedConv2dLayer(2, nf, 'Stride', 2, 'Name', upName));
    lgraph = addLayers(lgraph, ...
        concatenationLayer(3, 2, 'Name', catName));
    lgraph = addLayers(lgraph, [
        convolution2dLayer(3, nf, 'Padding', 'same', 'Name', sprintf('dec%d_conv1', d))
        batchNormalizationLayer('Name', sprintf('dec%d_bn1', d))
        reluLayer('Name', sprintf('dec%d_relu1', d))
        convolution2dLayer(3, nf, 'Padding', 'same', 'Name', sprintf('dec%d_conv2', d))
        batchNormalizationLayer('Name', sprintf('dec%d_bn2', d))
        reluLayer('Name', sprintf('dec%d_relu2', d))]);

    lgraph = connectLayers(lgraph, prev, upName);
    lgraph = connectLayers(lgraph, upName, [catName '/in1']);
    lgraph = connectLayers(lgraph, skipNames{d}, [catName '/in2']);
    lgraph = connectLayers(lgraph, catName, sprintf('dec%d_conv1', d));

    prev = sprintf('dec%d_relu2', d);
end

% ---------------------------------------------------------------- head
lgraph = addLayers(lgraph, [
    convolution2dLayer(1, 1, 'Name', 'head_conv')
    sigmoidLayer('Name', 'prob')]);
lgraph = connectLayers(lgraph, prev, 'head_conv');

% ------------------------------------------------------------ finalise
net = dlnetwork(lgraph, 'Initialize', false);
X0  = dlarray(zeros([opt.ExampleSize numInputChannels 1], 'single'), 'SSCB');
net = initialize(net, X0);
end
