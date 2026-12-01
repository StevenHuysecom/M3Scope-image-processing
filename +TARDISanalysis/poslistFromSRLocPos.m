% -------------------------------------------------------------------------
% TARDISanalysis.poslistFromSRLocPos
% Convert an SRLocPos localisation set into the TARDIS poslist format.
%
% Usage:
%   [poslist, srcInfo] = TARDISanalysis.poslistFromSRLocPos(input, pixelSize_nm)
%
% Inputs
%   input          One of:
%                    - path to an SRLocPos.mat file
%                    - path to a folder that contains SRLocPos.mat
%                    - the locPos cell array itself
%                    - an already-built N-by-3/4 numeric poslist (passed through)
%   pixelSize_nm   Camera pixel size in nanometres (default 100)
%
% Output
%   poslist        N-by-3 matrix [frame, x(m), y(m)], sorted by frame
%   srcInfo        struct with .file, .nFrames, .nLocalisations, .pixelSize_nm
%
% Notes
%   locPos is expected to be a cell array with one entry per frame, each
%   entry a table/struct with .row and .col fields in pixel units (the
%   SRLocPos convention). Empty frames are skipped.
% -------------------------------------------------------------------------
function [poslist] = poslistFromSRLocPos(input, pixelSize_nm)

    
    nFrames = numel(unique(input.t));
    blocks = cell(nFrames, 1);
    for i = 1:nFrames
        rowVals = double(input.row(input.t == i));
        colVals = double(input.col(input.t == i));
        zVals = double(input.z(input.t == i));
        nLoc = numel(rowVals);
        blocks{i} = [ones(nLoc, 1) * i, rowVals * 1e-9, colVals * 1e-9, zVals * 1e-9];
    end
    
    poslist = vertcat(blocks{:});
    if isempty(poslist)
        error('TARDISanalysis:poslistFromSRLocPos:empty', ...
            'No localisations found in the supplied SRLocPos data.');
    end
    
    poslist = sortrows(poslist, 1);
end
