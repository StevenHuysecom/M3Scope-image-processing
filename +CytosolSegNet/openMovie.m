function mv = openMovie(source)
%OPENMOVIE  Uniform, memory-friendly access to a microscopy movie.
%
%   MV = OPENMOVIE(SOURCE) where SOURCE is
%       - a path to a Hamamatsu .HIS file
%       - a path to a (multi-page) .tif / .tiff file
%       - an in-memory H x W x T numeric array
%
%   Returns a struct with
%       mv.type     'his' | 'tif' | 'array'
%       mv.source   the original path (or '' for arrays)
%       mv.height, mv.width, mv.frames
%       mv.read     function handle: FRAMES = mv.read(IDX) returns
%                   H x W x numel(IDX) single precision
%
%   The point of the read handle is that nothing ever holds the whole movie
%   in RAM unless you ask for it - a 512x512x500 single stack is 0.5 GB, and
%   you will be looping over dozens of cells.
%
%   Part of the CytosolSegNet toolbox.

% Already an open movie handle - pass it straight through, so callers can
% do  mv = openMovie(file);  ... ;  computeMovieFeatures(mv)  without the
% file headers being parsed twice.
if isstruct(source) && isfield(source, 'read') && isfield(source, 'frames')
    mv = source;
    return
end

if isnumeric(source) || islogical(source)
    arr = source;
    if ndims(arr) > 3
        error('openMovie:tooManyDims', 'Expected an H x W x T array.');
    end
    mv = struct('type', 'array', 'source', '', ...
        'height', size(arr, 1), 'width', size(arr, 2), 'frames', size(arr, 3), ...
        'read', @(idx) single(arr(:, :, idx)));
    return
end

source = char(source);
[~, ~, ext] = fileparts(source);

switch lower(ext)
    case '.his'
        [~, info] = readHIS(source, 'HeaderOnly', true);
        mv = struct('type', 'his', 'source', source, ...
            'height', info.height, 'width', info.width, 'frames', info.frames, ...
            'read', @(idx) readHIS(source, 'Frames', idx, 'Info', info, 'Class', 'single'));

    case {'.tif', '.tiff'}
        [~, info] = readTiffStack(source, 'HeaderOnly', true);
        mv = struct('type', 'tif', 'source', source, ...
            'height', info.height, 'width', info.width, 'frames', info.frames, ...
            'read', @(idx) readTiffStack(source, 'Frames', idx, 'Info', info, 'Class', 'single'));

    otherwise
        error('openMovie:unsupported', ...
            'Unsupported movie format "%s" (expected .his, .tif or .tiff).', ext);
end
end
