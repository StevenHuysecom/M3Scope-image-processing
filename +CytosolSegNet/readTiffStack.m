function [stack, info] = readTiffStack(filename, varargin)
%READTIFFSTACK  Read a (possibly ImageJ-written) multi-page TIFF stack.
%
%   STACK = READTIFFSTACK(FILE) returns an H x W x T single array.
%
%   [STACK, INFO] = READTIFFSTACK(...) also returns a struct describing the
%   file; pass it back via 'Info' to skip the (slow) IMFINFO call when you
%   read the file in chunks.
%
%   Name/value options
%     'Frames'      1-based frame indices ([] = all)
%     'Info'        struct returned by a previous call
%     'Class'       'single' (default) | 'double' | 'native'
%     'HeaderOnly'  true to only inspect the file
%
%   Why this exists instead of plain IMREAD: Fiji/ImageJ writes large
%   stacks with a *single* IFD plus an "ImageJ=...\nimages=N" description,
%   with all planes stored contiguously after the first strip.  IMFINFO
%   then reports one page and IMREAD can only give you the first frame.
%   This function detects that layout and reads the planes directly.
%
%   NaNs are preserved for floating point TIFFs (that is how the manually
%   masked calibratedPlane1.tif files encode "not cytosol").
%
%   Part of the CytosolSegNet toolbox.

opt = struct('Frames', [], 'Info', [], 'Class', 'single', 'HeaderOnly', false);
if mod(numel(varargin), 2) ~= 0
    error('readTiffStack:badArgs', 'Name/value options must come in pairs.');
end
validNames = fieldnames(opt);
for k = 1:2:numel(varargin)
    name = validatestring(varargin{k}, validNames, 'readTiffStack');
    opt.(name) = varargin{k+1};
end

filename = char(filename);
if exist(filename, 'file') ~= 2
    error('readTiffStack:notFound', 'File not found: %s', filename);
end

if isempty(opt.Info)
    info = scanTiff(filename);
else
    info = opt.Info;
end

if opt.HeaderOnly
    stack = [];
    return
end

idx = opt.Frames;
if isempty(idx)
    idx = 1:info.frames;
end
idx = idx(:).';
if any(idx < 1) || any(idx > info.frames)
    error('readTiffStack:badFrames', ...
        'Requested frames outside 1..%d for %s.', info.frames, filename);
end

outClass = opt.Class;
if strcmpi(outClass, 'native')
    outClass = info.pixelClass;
end

stack = zeros(info.height, info.width, numel(idx), outClass);

if info.contiguous
    % ---- ImageJ style: one IFD, planes packed back to back --------------
    fid = fopen(filename, 'r', info.machineFormat);
    if fid < 0
        error('readTiffStack:cannotOpen', 'Cannot open %s', filename);
    end
    closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
    planeBytes = info.width * info.height * info.bytesPerPixel;
    readSpec = ['*' info.pixelClass];
    for k = 1:numel(idx)
        fseek(fid, info.dataOffset + (idx(k)-1)*planeBytes, 'bof');
        raw = fread(fid, info.width*info.height, readSpec);
        if numel(raw) < info.width*info.height
            error('readTiffStack:truncated', ...
                '%s appears truncated at frame %d.', filename, idx(k));
        end
        stack(:, :, k) = cast(reshape(raw, [info.width info.height]).', outClass);
    end
else
    % ---- Normal multi-IFD TIFF ------------------------------------------
    for k = 1:numel(idx)
        frame = imread(filename, 'Index', idx(k), 'Info', info.imfinfo);
        if size(frame, 3) > 1
            frame = frame(:, :, 1);
        end
        stack(:, :, k) = cast(frame, outClass);
    end
end
end % readTiffStack


% =========================================================================
function info = scanTiff(filename)

raw = imfinfo(filename);
first = raw(1);
nDir = numel(raw);

% How many planes does ImageJ claim?
nImages = nDir;
if isfield(first, 'ImageDescription') && ~isempty(first.ImageDescription)
    tok = regexp(first.ImageDescription, 'images=(\d+)', 'tokens', 'once');
    if ~isempty(tok)
        nImages = max(nImages, str2double(tok{1}));
    end
end

contiguous = (nDir == 1) && (nImages > 1);

% Pixel class from BitDepth + SampleFormat.
bits = first.BitsPerSample;
if numel(bits) > 1
    bits = bits(1);
end
sampleFormat = 'Unsigned integer';
if isfield(first, 'SampleFormat') && ~isempty(first.SampleFormat)
    sf = first.SampleFormat;
    if iscell(sf), sf = sf{1}; end
    sampleFormat = sf;
end

switch lower(sampleFormat)
    case {'ieee floating point', 'ieee floating point number'}
        switch bits
            case 32, pixelClass = 'single';
            case 64, pixelClass = 'double';
            otherwise, error('readTiffStack:bits', 'Unsupported float depth %d.', bits);
        end
    case {'two''s complement signed integer', 'signed integer'}
        switch bits
            case 8,  pixelClass = 'int8';
            case 16, pixelClass = 'int16';
            case 32, pixelClass = 'int32';
            otherwise, error('readTiffStack:bits', 'Unsupported signed depth %d.', bits);
        end
    otherwise
        switch bits
            case 8,  pixelClass = 'uint8';
            case 16, pixelClass = 'uint16';
            case 32, pixelClass = 'uint32';
            otherwise, error('readTiffStack:bits', 'Unsupported depth %d.', bits);
        end
end

if strncmpi(first.ByteOrder, 'little', 6)
    machineFormat = 'l';
else
    machineFormat = 'b';
end

dataOffset = 0;
if contiguous
    so = first.StripOffsets;
    if isempty(so)
        error('readTiffStack:noStrips', ...
            '%s looks like an ImageJ contiguous stack but has no strip offsets.', filename);
    end
    dataOffset = double(so(1));
end

info = struct( ...
    'filename',      filename, ...
    'width',         double(first.Width), ...
    'height',        double(first.Height), ...
    'frames',        nImages, ...
    'pixelClass',    pixelClass, ...
    'bytesPerPixel', bits/8, ...
    'contiguous',    contiguous, ...
    'dataOffset',    dataOffset, ...
    'machineFormat', machineFormat, ...
    'imfinfo',       raw);
end
