function writeTiffStack(filename, stack)
%WRITETIFFSTACK  Save an H x W x T array as a 32-bit float multi-page TIFF.
%
%   WRITETIFFSTACK(FILE, STACK) writes a stack that Fiji/ImageJ and
%   READTIFFSTACK both read back, with NaNs preserved.  Use it to produce
%   the automatic equivalent of your calibratedPlane1.tif:
%
%       [~, ~, ~, masked] = segmentCytosol(hisFile, modelFile);
%       writeTiffStack(fullfile(outDir, 'calibratedPlane1.tif'), masked);
%
%   Part of the CytosolSegNet toolbox.

stack = single(stack);
[H, W, T] = size(stack);

estimatedBytes = H * W * T * 4;
if estimatedBytes > 3.5e9
    mode = 'w8';   % BigTIFF
else
    mode = 'w';
end

t = Tiff(filename, mode);
closer = onCleanup(@() close(t)); %#ok<NASGU>

tagstruct.ImageLength         = H;
tagstruct.ImageWidth          = W;
tagstruct.Photometric         = Tiff.Photometric.MinIsBlack;
tagstruct.BitsPerSample       = 32;
tagstruct.SampleFormat        = Tiff.SampleFormat.IEEEFP;
tagstruct.SamplesPerPixel     = 1;
tagstruct.RowsPerStrip        = 32;
tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tagstruct.Compression         = Tiff.Compression.None;
tagstruct.Software            = 'CytosolSegNet';

for k = 1:T
    if k > 1
        t.writeDirectory();
    end
    t.setTag(tagstruct);
    t.write(stack(:, :, k));
end
end
