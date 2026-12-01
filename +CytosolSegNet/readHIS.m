function [stack, info] = readHIS(filename, varargin)
%READHIS  Read a Hamamatsu HIS (image sequence) file into MATLAB.
%
%   STACK = READHIS(FILE) reads every frame and returns an H x W x T array
%   (single precision by default).
%
%   [STACK, INFO] = READHIS(...) also returns a struct with the parsed
%   header table (see below).  Pass that struct back in via 'Info' to avoid
%   re-scanning the file on subsequent (chunked) reads.
%
%   Name/value options
%     'Frames'      vector of 1-based frame indices to read ([] = all)
%     'Info'        previously returned INFO struct (skips header scan)
%     'Class'       'single' (default) | 'double' | 'native'
%     'HeaderOnly'  true to only parse headers (STACK is returned empty)
%
%   INFO fields: filename, width, height, frames, pixelClass, bytesPerPixel,
%                dataOffsets (1 x T), dataType (raw code from the header)
%
%   FORMAT NOTES
%   A .HIS file is a bare concatenation of frames.  Every frame starts with
%   a 64-byte header:
%       bytes  0- 1  'IM' magic
%       bytes  2- 3  uint16  comment length (bytes)
%       bytes  4- 5  uint16  image width
%       bytes  6- 7  uint16  image height
%       bytes  8- 9  uint16  x offset
%       bytes 10-11  uint16  y offset
%       bytes 12-13  uint16  data type code
%       bytes 14-63  reserved
%   followed by <comment length> bytes of comment and then width*height raw
%   pixels, little endian, stored row by row.
%
%   The data-type code is not written consistently by every Hamamatsu
%   acquisition program, so this reader *verifies* the number of bytes per
%   pixel: it checks that the 'IM' magic of the next frame lands exactly
%   where the assumed pixel size predicts.  If the header code is wrong the
%   reader silently falls back to the candidate that does line up.
%
%   Part of the CytosolSegNet toolbox.

% ---------------------------------------------------------------- options
opt = struct('Frames', [], 'Info', [], 'Class', 'single', 'HeaderOnly', false);
if mod(numel(varargin), 2) ~= 0
    error('readHIS:badArgs', 'Name/value options must come in pairs.');
end
validNames = fieldnames(opt);
for k = 1:2:numel(varargin)
    name = validatestring(varargin{k}, validNames, 'readHIS');
    opt.(name) = varargin{k+1};
end

filename = char(filename);
if exist(filename, 'file') ~= 2
    error('readHIS:notFound', 'File not found: %s', filename);
end

% ----------------------------------------------------------- header scan
if isempty(opt.Info)
    info = scanHISHeaders(filename);
else
    info = opt.Info;
end

if opt.HeaderOnly
    stack = [];
    return
end

% -------------------------------------------------------------- read data
idx = opt.Frames;
if isempty(idx)
    idx = 1:info.frames;
end
idx = idx(:).';
if any(idx < 1) || any(idx > info.frames)
    error('readHIS:badFrames', ...
        'Requested frames outside 1..%d for %s.', info.frames, filename);
end

outClass = opt.Class;
if strcmpi(outClass, 'native')
    outClass = info.pixelClass;
end

fid = fopen(filename, 'r', 'l');
if fid < 0
    error('readHIS:cannotOpen', 'Cannot open %s', filename);
end
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>

w = info.width;
h = info.height;
n = numel(idx);
stack = zeros(h, w, n, outClass);
readSpec = ['*' info.pixelClass];

for k = 1:n
    if fseek(fid, info.dataOffsets(idx(k)), 'bof') ~= 0
        error('readHIS:seek', 'Cannot seek to frame %d in %s', idx(k), filename);
    end
    raw = fread(fid, w*h, readSpec);
    if numel(raw) < w*h
        error('readHIS:truncated', ...
            'File %s appears truncated at frame %d.', filename, idx(k));
    end
    stack(:, :, k) = cast(reshape(raw, [w h]).', outClass);
end
end % readHIS


% =========================================================================
function info = scanHISHeaders(filename)
%SCANHISHEADERS  Walk every frame header and record where the pixels start.

fid = fopen(filename, 'r', 'l');
if fid < 0
    error('readHIS:cannotOpen', 'Cannot open %s', filename);
end
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>

fseek(fid, 0, 'eof');
fileBytes = ftell(fid);
fseek(fid, 0, 'bof');

hdr = fread(fid, 64, '*uint8').';
if numel(hdr) < 64 || ~isequal(char(hdr(1:2)), 'IM')
    error('readHIS:notHIS', ...
        '%s does not start with the HIS magic bytes ''IM''.', filename);
end

commentBytes = double(typecast(hdr(3:4),  'uint16'));
width        = double(typecast(hdr(5:6),  'uint16'));
height       = double(typecast(hdr(7:8),  'uint16'));
dataType     = double(typecast(hdr(13:14),'uint16'));

if width == 0 || height == 0
    error('readHIS:badHeader', 'Frame size read as %dx%d in %s.', width, height, filename);
end

[pixelClass, bytesPerPixel] = resolvePixelType(fid, dataType, ...
    commentBytes, width, height, fileBytes);

% Walk the file frame by frame (the comment length may vary per frame).
maxFrames   = ceil(fileBytes / (64 + width*height*bytesPerPixel)) + 8;
dataOffsets = zeros(1, maxFrames);
nFrames     = 0;
offset      = 0;

while offset + 64 <= fileBytes
    fseek(fid, offset, 'bof');
    hdr = fread(fid, 64, '*uint8').';
    if numel(hdr) < 64 || ~isequal(char(hdr(1:2)), 'IM')
        break   % trailing garbage / end of the sequence
    end
    cb = double(typecast(hdr(3:4), 'uint16'));
    w  = double(typecast(hdr(5:6), 'uint16'));
    h  = double(typecast(hdr(7:8), 'uint16'));
    if w ~= width || h ~= height
        warning('readHIS:sizeChange', ...
            ['Frame %d of %s is %dx%d instead of %dx%d; stopping there.'], ...
            nFrames+1, filename, w, h, width, height);
        break
    end
    dataStart = offset + 64 + cb;
    if dataStart + w*h*bytesPerPixel > fileBytes
        break   % incomplete final frame
    end
    nFrames = nFrames + 1;
    dataOffsets(nFrames) = dataStart;
    offset = dataStart + w*h*bytesPerPixel;
end

if nFrames == 0
    error('readHIS:noFrames', 'No complete frames found in %s.', filename);
end

info = struct( ...
    'filename',      filename, ...
    'width',         width, ...
    'height',        height, ...
    'frames',        nFrames, ...
    'pixelClass',    pixelClass, ...
    'bytesPerPixel', bytesPerPixel, ...
    'dataType',      dataType, ...
    'dataOffsets',   dataOffsets(1:nFrames));
end


% =========================================================================
function [pixelClass, bpp] = resolvePixelType(fid, dataType, commentBytes, w, h, fileBytes)
%RESOLVEPIXELTYPE  Trust, but verify, the header's data-type code.

% Nominal mapping used by HiPic / DCAM writers.
switch dataType
    case 1, guess = {'uint8',  1};
    case 2, guess = {'uint16', 2};
    case 3, guess = {'uint32', 4};
    case 4, guess = {'int32',  4};
    case 5, guess = {'single', 4};
    case 6, guess = {'double', 8};
    otherwise, guess = {'uint16', 2};
end

candidates = [guess; {'uint16', 2}; {'uint8', 1}; {'single', 4}; {'uint32', 4}; {'double', 8}];

singleFrameFit = [];
for c = 1:size(candidates, 1)
    thisClass = candidates{c, 1};
    thisBpp   = candidates{c, 2};
    nextHdr   = 64 + commentBytes + w*h*thisBpp;

    if nextHdr == fileBytes
        % Exactly one frame in the file - remember it as a fallback.
        if isempty(singleFrameFit)
            singleFrameFit = {thisClass, thisBpp};
        end
        continue
    end
    if nextHdr + 2 > fileBytes
        continue
    end
    fseek(fid, nextHdr, 'bof');
    magic = fread(fid, 2, '*char').';
    if isequal(magic, 'IM')
        pixelClass = thisClass;
        bpp = thisBpp;
        return
    end
end

if ~isempty(singleFrameFit)
    pixelClass = singleFrameFit{1};
    bpp        = singleFrameFit{2};
    return
end

error('readHIS:unknownPixelType', ...
    ['Could not determine the pixel size of this HIS file (header data ', ...
     'type code = %d).  The file may use HIS compression, which this ', ...
     'reader does not support - try the Bio-Formats MATLAB toolbox ', ...
     '(bfopen) for that file.'], dataType);
end
