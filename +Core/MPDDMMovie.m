classdef MPDDMMovie < Core.MPMovie
    %MPDDMMOVIE Differential dynamic microscopy (DDM) on multiplane movies.
    %
    %   Typical whole-field pipeline:
    %       obj.getFullFrames;               % load movie once, bleaching correction
    %       obj.mainDDM('NumBins', 150);     % D(q, dt) surface -> obj.DDMOutput
    %       obj.fitDDMAnomalous;             % K, alpha (fBm)   -> obj.FitResults / obj.MSDResults
    %
    %   The fBm fit engine is included in this file (local functions at the end,
    %   no extra files needed). It is also exposed as static methods for use
    %   outside the class, e.g. in DDMGroundTruthReferences.m:
    %       R = Core.MPDDMMovie.ddmAnomalousFit(Dm, q, t, opts);
    %       [qMean, Qs, Ws] = Core.MPDDMMovie.ddmBinQDistribution([H W], pxSize_nm, NumBins);
    %   fitDDMSurface (Brownian only) is kept for comparison; fitDDM,
    %   fitDDMNoOptim and getParams are legacy and kept at the end of the file.
    
    properties
        AllFrames
        FullFrames      % whole movie, loaded once (single precision)
        CellMask        % logical segmentation mask (nonzero pixels of frame 1)
        BleachCurve     % [nFrames x nPlanes] global bleaching correction factors
        ROIisValid      % set by getFrameParts: did the last ROI pass the checks
        ROIValidFrac    % fraction of the last ROI that was cytoplasm
        DDMOutput
        FitResults
        MSDResults
        IntResults
        SizeResults
        ddmCache
    end
    
    methods
        function obj = MPDDMMovie(raw,cal,info)
            
            obj  = obj@Core.MPMovie(raw,cal,info);
        end
        
        function getFullFrames(obj)
            % Loads the whole movie once into obj.FullFrames (single precision)
            % and applies ONE global bleaching curve derived from the full
            % frames. ROI cropping is then done from memory by getFrameParts.

            if strcmp(obj.info.frame2Load, 'all')
                FramesToLoad = 1:obj.raw.movInfo.maxFrame;
            else
                FramesToLoad = obj.info.frame2Load;
            end
            MaxFrame = numel(FramesToLoad);
            nPlanes  = obj.calibrated{1,1}.nPlanes;

            % --- probe one frame to get the image size, then preallocate once
            ProbePath = obj.calibrated{1,1}.filePath.(append('plane','1'));
            ProbePath(1) = obj.raw.fullPath(1);
            Probe = single(Load.Movie.tif.getFrame(ProbePath, FramesToLoad(1)));
            [Ny, Nx] = size(Probe);

            obj.FullFrames  = zeros(Ny, Nx, MaxFrame, nPlanes, 'single');
            obj.BleachCurve = ones(MaxFrame, nPlanes);
            obj.CellMask    = Probe ~= 0;

            for c = 1:nPlanes
                FilePath = obj.calibrated{1,1}.filePath.(append('plane', num2str(c)));
                FilePath(1) = obj.raw.fullPath(1);

                h = waitbar(0, 'initializing');
                MeanTrace = zeros(MaxFrame,1);

                % ---- pass 1: load raw, record per-frame mean over mask pixels
                for n = 1:MaxFrame
                    Frame = single(Load.Movie.tif.getFrame(FilePath, FramesToLoad(n)));
                    obj.FullFrames(:,:,n,c) = Frame;
                    MeanTrace(n) = mean(Frame(obj.CellMask));
                    waitbar(n/MaxFrame, h, append('Loading frame ', num2str(n), ...
                        '/', num2str(MaxFrame), ' plane ', num2str(c)));
                end

                % ---- pass 2: one global bleaching curve for the whole movie
                if strcmp(obj.info.ddmParam.CorrectBleaching, 'on')
                    obj.BleachCurve(:,c) = MeanTrace(1) ./ MeanTrace;
                    for n = 1:MaxFrame
                        obj.FullFrames(:,:,n,c) = ...
                            obj.FullFrames(:,:,n,c) * obj.BleachCurve(n,c);
                    end
                end
                close(h)
            end

            % --- intensity / size bookkeeping (computed once, not per frame)
            LastFrame = obj.FullFrames(:,:,end,1);
            FrameList = double(LastFrame(obj.CellMask));
            obj.IntResults.MeanInt = mean(FrameList);
            obj.IntResults.VarInt  = var(FrameList);
            obj.SizeResults = numel(FrameList).*(obj.info.PxSize*10^(-3)).^2;

            % keep the non-scanning path working exactly as before
            obj.AllFrames = obj.FullFrames;
        end

        function [Idx] = getROI(obj)
            if strcmp(obj.info.frame2Load, 'all')
                FramesToLoad = 1:obj.raw.movInfo.maxFrame;
            else
                FramesToLoad = obj.info.frame2Load;
            end

            frame = FramesToLoad(1);
            Frame = double(Load.Movie.tif.getFrame(obj.calibrated{1, 1}.filePath.(append('plane', num2str(1))), frame));

            Idx = find(Frame ~= 0);
        end

        function getFrameParts(obj, Px)
            % Crop an ROISize x ROISize window around pixel Px out of the
            % already-loaded movie. Sets obj.ROIisValid = false and returns
            % without touching obj.AllFrames if the window runs off the image
            % or is less than MinValidFrac cytoplasm.

            MinValidFrac = 0.9;

            if isempty(obj.FullFrames)
                obj.getFullFrames;   % load once, on demand
            end

            [Ny, Nx, ~, ~] = size(obj.FullFrames);
            ROISize = obj.info.ddmParam.ROISize;
            [PxRow, PxCol] = ind2sub([Ny Nx], Px);

            rowMin = PxRow - round(ROISize/2);
            rowMax = PxRow + round(ROISize/2);
            colMin = PxCol - round(ROISize/2);
            colMax = PxCol + round(ROISize/2);

            % --- reject windows that run off the image. A clamped, zero-padded
            %     ROI is exactly the aperture artefact we are trying to avoid.
            if rowMin < 1 || rowMax > Ny || colMin < 1 || colMax > Nx
                obj.ROIisValid   = false;
                obj.ROIValidFrac = 0;
                return
            end

            % --- reject windows that are mostly background
            SubMask = obj.CellMask(rowMin:rowMax, colMin:colMax);
            obj.ROIValidFrac = nnz(SubMask) / numel(SubMask);
            if obj.ROIValidFrac < MinValidFrac
                obj.ROIisValid = false;
                return
            end
            obj.ROIisValid = true;

            % --- crop from memory: no disk access, no per-ROI bleaching
            obj.AllFrames = obj.FullFrames(rowMin:rowMax, colMin:colMax, :, :);

            % --- CRITICAL: ddmCache is keyed on plane index only, so without
            %     this every ROI silently reuses the first ROI's DDM.
            obj.ddmCache = [];
        end

        function mainDDM(obj,varargin)
            for c = 1:obj.calibrated{1,1}.nPlanes   % was: for c = nPlanes (last plane only)
                DDMOutputfile = append(obj.raw.movInfo.Path, filesep, 'calibrated1', filesep, ...
                                       'DDMOutput', num2str(c), '.mat');
               
                if ~exist(DDMOutputfile)
                    run = 1;
                else
                    if strcmp(obj.info.runMethod, 'run')
                        run = 1;
                        delete(DDMOutputfile);
                    else
                        if strcmp(obj.info.ddmParam.Scanning, 'on')
                            run = 1;
                        else
                            run = 0;
                        end
                    end
                end

                if run == 1
                    Padsize = zeros(1,3);
                    CriticalAngle = 0;
                    FrameSize = size(obj.AllFrames);
                    NumBinsIn = varargin{2};
                    if ~isempty(NumBinsIn)
                        NumBins = NumBinsIn;
                    else
                        NumBins = round(FrameSize(1)./4);
                    end
                    nFrames = FrameSize(3);
                    FrameSize(3) = 1;
                    ExpTime = obj.info.ddmParam.ExpTime; 
                    DDMOutput = [];
                    AnisotropyOutput = [];

                    f = waitbar(0, 'initializing');
                    for dt=1:nFrames-1
                        AvgFFT = zeros(FrameSize(1),FrameSize(2),FrameSize(3));
                        [AvgFFT] = obj.CalculateDelta2(AvgFFT,FrameSize,dt, c); 
                        
                        [RadiallyAveragedDDMSignal, AnisotropyValues]=  obj.AverageRadialy3D(AvgFFT,FrameSize, CriticalAngle, NumBins);
                        DDMOutput(:,1) =[NaN ; RadiallyAveragedDDMSignal(:,1)];
                        DDMOutput(:,end+1) = [dt ; RadiallyAveragedDDMSignal(:,2)];
    
                        if strcmp(obj.info.ddmParam.AngularAnisotropy, 'on')
                            AnisotropyOutput(:,1) = [NaN ; RadiallyAveragedDDMSignal(:,1)];
                            AnisotropyOutput(:,end+1) = [dt ; RadiallyAveragedDDMSignal(:,2)]; 
                        end

                        if size(varargin, 2) > 2 && strcmp(varargin{3}, 'Px')
                             waitbar(dt./nFrames,f,append('Calculating AvgFFT frame by frame - Timelag ', num2str(dt),...
                                ' out of ', num2str(nFrames-1), newline, 'Pixel ', num2str(varargin{4}), ' out of ', num2str(varargin{6})));
                        else
                            waitbar(dt./nFrames,f,append('Calculating AvgFFT frame by frame - Timelag ', num2str(dt),...
                                ' out of ', num2str(nFrames-1)));
                        end
                    end
                    close all
                    close(f)
                    OldOutput = DDMOutput;
                    DDMOutput =  obj.ConvertOutput(DDMOutput, ExpTime);
                    if strcmp(obj.info.ddmParam.AngularAnisotropy, 'on')
                        AnisotropyOutput = obj.ConvertOutput(AnisotropyOutput, ExpTime);
                    end
                    obj.DDMOutput{c,1} = DDMOutput;

                    if strcmp(obj.info.ddmParam.Scanning, 'off')
                        filename = append(obj.calibrated{1, 1}.mainPath, filesep, 'DDMOutput', num2str(c), '.mat');
                        save(filename, 'DDMOutput')
                        if strcmp(obj.info.ddmParam.AngularAnisotropy, 'on')
                            filename = append(obj.calibrated{1, 1}.mainPath, filesep, 'AnisotropyOutput', num2str(c), '.mat');
                            save(filename, 'AnisotropyOutput')
                        end
                    end
                else
                    disp('Found DDMOuput file - loading it');
                    DDMOutput = load(DDMOutputfile);
                    DDMOutput = DDMOutput.DDMOutput;
                    obj.DDMOutput{c,1} = DDMOutput;
                    disp('Found DDMOuput file - Done');
                end
            end
        end

        % =================================================================
        %  FITTING: anomalous (fBm) surface fit - use this one
        % =================================================================

        function fitDDMAnomalous(obj, varargin)
        %FITDDMANOMALOUS Global fBm fit of the D(q,dt) surface: K and alpha.
        %
        %   obj.fitDDMAnomalous
        %   obj.fitDDMAnomalous('Save', false, 'Verbose', false)
        %
        %   Model: D(q,dt) = A(q) [F(q,0) - F(q,dt)] + B(q), with
        %   F = exposure-averaged exp(-q^2 K dt^alpha). K [um^2/s^alpha] and alpha
        %   are global; A(q), B(q) are solved linearly. See ddmAnomalousFitCore
        %   at the end of this file.
        %
        %   Writes obj.FitResults / obj.MSDResults with the same field names as
        %   fitDDMSurface, so retrieveDDMMovies keeps working:
        %     MSDResults{c}.Diff  = K  (equals D in um^2/s when alpha = 1)
        %     MSDResults{c}.alpha = alpha
        %     MSDResults{c}.n     = Stokes-Einstein viscosity from K (only
        %                           physically meaningful when alpha ~ 1)
        %
        %   Q BINS: AverageRadialy3D labels every bin with its RIGHT edge
        %   (binCenters = edges(2:end)). With 150 bins on a 224x512 frame the
        %   bin width is ~0.36 um^-1, so q is overestimated by ~0.18 um^-1:
        %   18% at q = 1 um^-1, i.e. 35% in q^2 and in K. With QBinModel = true
        %   the fit uses the mean |q| of each bin and averages the model over
        %   the q values in the bin, including the Hann-window leakage
        %   (ddmBinQDistributionCore).
        %
        %   FINE BINNING (default): if the full DDM cube of mainDDM is still in
        %   obj.ddmCache, it is re-binned into one ring per grid step of the
        %   longest image side instead of using the NumBins bins of DDMOutput.
        %   Set ddmParam.FineBinning = false to use DDMOutput as before.
        %
        %   REFERENCE LAG: K (Diff) is D at 1 s. For simulations with TAU_REF
        %   ~= 1 s set ddmParam.TauRef = TAU_REF; MSDResults{c}.D_ref is then
        %   directly comparable with the simulation D_0.
        %   BLUR MODEL: ddmParam.BlurModel = 'fbm' (real data, default) or
        %   'bridge' (DiffusionSimulationDense movies: sub-frame motion is a
        %   straight line + Brownian bridge between frame positions).

            doSave = true; verbose = true;
            for k = 1:2:numel(varargin)
                switch lower(varargin{k})
                    case 'save',    doSave  = varargin{k+1};
                    case 'verbose', verbose = varargin{k+1};
                end
            end
            kB    = 1.380649e-23;
            Rm    = obj.info.ddmParam.ParticleSize/2 * 1e-9;
            tempK = obj.info.ddmParam.Temp;
            switch obj.info.Dimension
                case '1D', msdFactor = 2;
                case '2D', msdFactor = 4;
                case '3D', msdFactor = 6;
                otherwise, error('Unknown dim, dim needs to be provided as 1D 2D or 3D')
            end

            frameTime = obj.info.ddmParam.ExpTime;
            opts = struct();
            opts.frameTime    = frameTime;
            opts.exposure     = obj.ddmParamOr('Exposure', frameTime);
            opts.NA           = obj.ddmParamOr('NA', 1.2);
            opts.lambda_nm    = obj.ddmParamOr('Lambda', 593);
            opts.pxSize_nm    = obj.info.PxSize;
            % q range is chosen automatically; Qmin/Qmax are only enforced when
            % ddmParam.QRangeMode = 'user'
            opts.qRangeMode   = obj.ddmParamOr('QRangeMode', 'auto');
            opts.qMin         = obj.ddmParamOr('Qmin', 0);
            opts.qMax         = obj.ddmParamOr('Qmax', Inf);
            opts.minDynamic   = obj.ddmParamOr('MinDynamic', 0.05);
            opts.qLowBins     = obj.ddmParamOr('QLowBins', 6);
            opts.qHiFrac      = obj.ddmParamOr('QHiFrac', 0.9);
            opts.maxLagFrac   = obj.ddmParamOr('MaxLagFrac', 0.25);
            opts.minContrast  = obj.ddmParamOr('MinContrast', 0.10);
            opts.minR2        = obj.ddmParamOr('MinR2', 0.80);
            opts.tauMinFrames = obj.ddmParamOr('TauMinFrames', 1);
            opts.tauMaxFrac   = obj.ddmParamOr('TauMaxFrac', 0.5);
            opts.fixNoiseFloor= obj.ddmParamOr('FixNoiseFloor', true);
            opts.alphaLimits  = obj.ddmParamOr('AlphaLimits', [0.1 1.9]);
            opts.verbose      = verbose;
            if ~isempty(obj.AllFrames)
                opts.frameSize = [size(obj.AllFrames, 1), size(obj.AllFrames, 2)];
            else
                opts.frameSize = obj.ddmParamOr('FrameSize', [NaN NaN]);
            end
            qBinModel = obj.ddmParamOr('QBinModel', true);
            fineBinning = obj.ddmParamOr('FineBinning', true);  % re-bin obj.ddmCache.DDM if available
            opts.nNodes = obj.ddmParamOr('BlurNodes', 15);
            % 'fbm' for real data, 'bridge' for DiffusionSimulationDense movies
            opts.blurModel = obj.ddmParamOr('BlurModel', 'fbm');
            % reference lag [s] for D_ref = K*TauRef^(alpha-1) (= TAU_REF of the simulation)
            opts.tauRef = obj.ddmParamOr('TauRef', 1);
            nQS = obj.ddmParamOr('QSamples', 7);

            nPlanes = size(obj.DDMOutput, 1);
            Results = cell(1, nPlanes);
            for c = 1:nPlanes
                Tbl = obj.DDMOutput{c,1};
                if isempty(Tbl)
                    Results{1,c} = obj.emptyMSDResult();
                    obj.FitResults{c,1} = obj.emptyFitResult();
                    continue
                end
                nq = height(Tbl);
                q  = double(Tbl.QVector(:));
                t  = double(Tbl.Time{1,1}(:)).';
                Dm = zeros(nq, numel(t));
                for i = 1:nq
                    Dm(i,:) = double(Tbl.DDMSignalValue{i,1});
                end

                % ---- FINE RE-BINNING of the full DDM cube (if still in memory).
                %      mainDDM bins are ~0.36 um^-1 wide (150 bins); fast tracers
                %      only show dynamics in the first 1-2 of those bins. The
                %      cube allows one ring per grid step (~0.15 um^-1 here).
                cube = [];
                if fineBinning && isstruct(obj.ddmCache) && isfield(obj.ddmCache, 'DDM') && ...
                        isfield(obj.ddmCache, 'c') && obj.ddmCache.c == c && ...
                        all(isfinite(opts.frameSize)) && ...
                        size(obj.ddmCache.DDM, 1) == opts.frameSize(1) && ...
                        size(obj.ddmCache.DDM, 2) == opts.frameSize(2)
                    cube = obj.ddmCache.DDM;
                end
                if ~isempty(cube)
                    [q, opts.qSamples, opts.qWeights, binIdx] = ...
                        ddmBinQDistributionCore(opts.frameSize, obj.info.PxSize, 0, false, nQS);
                    [Dm, t] = ddmRadialAverageCore(cube, binIdx, frameTime);
                    ok = all(isfinite(Dm), 2);
                    Dm = Dm(ok, :); q = q(ok);
                    opts.qSamples = opts.qSamples(ok, :); opts.qWeights = opts.qWeights(ok, :);
                    if verbose
                        fprintf('fitDDMAnomalous: re-binned the DDM cube into %d rings (dq = %.3f um^-1).\n', ...
                            numel(q), median(diff(q)));
                    end
                elseif qBinModel && all(isfinite(opts.frameSize))
                    [qMean, opts.qSamples, opts.qWeights] = ...
                        ddmBinQDistributionCore(opts.frameSize, obj.info.PxSize, nq, false, nQS);
                    q = qMean;
                elseif nq > 1
                    q = q - median(diff(q)) / 2;     % at least use bin centres
                end

                F = ddmAnomalousFitCore(Dm, q, t, opts);

                if ~F.success
                    Results{1,c} = obj.emptyMSDResult();
                    obj.FitResults{c,1} = obj.emptyFitResult();
                    continue
                end

                FR = struct();
                FR.ParamA        = F.A(F.sel);
                FR.ParamB        = F.B(F.sel);
                FR.MSD           = msdFactor * F.K * t.^F.alpha;
                FR.tau           = t;
                FR.MSDstddev     = F.cost;
                FR.MSDExit       = 1;
                FR.MSDmethod     = 'AnomalousSurface';
                FR.q_perq        = F.q(F.sel);
                FR.tau_perq      = F.tau_q(F.sel);
                FR.D_perq        = 1 ./ (F.q(F.sel).^2 .* F.tauFree(F.sel).^F.alpha);  % K per q (should be flat)
                FR.contrast_perq = F.contrast(F.sel);
                FR.r2_perq       = F.r2(F.sel);
                FR.qLo           = F.qLo;
                FR.qHi           = F.qHi;
                FR.nUsedBins     = F.nBins;
                FR.capUsed       = opts.maxLagFrac;
                FR.tmaxUsed      = F.tmax;
                FR.expFree       = F.expFree;
                FR.r2Pow         = F.r2Pow;
                FR.nCandidates   = 1;
                FR.surface       = F;
                obj.FitResults{c,1} = FR;

                Rr = struct();
                Rr.Diff        = F.K;
                Rr.alpha       = F.alpha;
                Rr.n           = kB*tempK / (6*pi*Rm * F.K*1e-12) * 1e3;
                Rr.expFree     = F.expFree;
                Rr.expExpected = F.expExpected;
                Rr.r2Pow       = F.surfaceR2;      % global surface R^2
                Rr.qLo         = F.qLo;
                Rr.qHi         = F.qHi;
                Rr.nBins       = F.nBins;
                Rr.cap         = opts.maxLagFrac;
                Rr.K_se        = F.K_se;
                Rr.alpha_se    = F.alpha_se;
                Rr.alphaMSD    = F.alphaMSD;
                Rr.KMSD        = F.KMSD;
                Rr.D_tau0      = F.D_tau0;       % apparent D at the decay time tau0 (stable)
                Rr.tau0        = F.tau0;
                Rr.D_frame     = F.D_frame;      % apparent D at one frame
                Rr.tauRef      = F.tauRef;
                Rr.D_ref       = F.D_ref;        % D at TauRef (compare with simulation D_0)
                Rr.D_ref_se    = F.D_ref_se;
                Rr.blurModel   = opts.blurModel;
                Results{1,c} = Rr;

                if doSave
                    MSD_final = FR.MSD;
                    save(obj.ddmFilePath(append('MSD_', num2str(c), '.mat')), 'MSD_final');
                end
            end
            obj.MSDResults = Results;
            if doSave
                save(obj.ddmFilePath('MSDResults.mat'), 'Results');
            end
        end


        % =================================================================
        %  FITTING: Brownian surface fit (kept for comparison)
        % =================================================================

        function fitDDMSurface(obj, varargin)
        %FITDDMSURFACE Extract D, alpha and viscosity from the D(q,dt) surface.
        %
        %   obj.fitDDMSurface
        %   obj.fitDDMSurface('Save', false, 'Verbose', false)   % scanning loop
        %
        %   Single replacement for fitDDM + fitDDMNoOptim + getParams.
        %   Call it directly after mainDDM. It reads obj.DDMOutput and
        %   writes obj.FitResults and obj.MSDResults in the SAME format the
        %   old chain produced, so retrieveDDMMovies and everything
        %   downstream keep working.
        %
        %   WHAT IT DOES DIFFERENTLY, AND WHY
        %
        %   1. NO OPTIMISER. For a fixed tau the model
        %          D(q,dt) = A(q)*[1 - exp(-(dt/tau)^alpha)] + B(q)
        %      is LINEAR in A and B, so A and B follow from one backslash.
        %      tau is scanned on a log grid of 400 values and the best is
        %      kept. This is a global search: it cannot land in a local
        %      minimum, needs no starting guess, and never returns the
        %      "tau pinned at the end of the time axis" result that
        %      fminsearch gave whenever the plateau was not reached.
        %
        %   2. A CAPPED LAG WINDOW, CHOSEN PER MOVIE. Past roughly a
        %      quarter of the movie there are few frame pairs left, and in
        %      live cells a second much slower process (cell motion, slow
        %      deformation, residual drift) takes over and drags D(q,dt)
        %      upward again. Fitting through that inflates A and pushes tau
        %      toward the movie length. But a FIXED cap is no good either:
        %      it biases each movie by a different amount depending on how
        %      fast its tracers are, and since speed correlates with cell
        %      size and brightness, those leak straight into the answer.
        %      So the cap is scanned, and the window kept is the one whose
        %      FREE Gamma(q) exponent comes out at the physical value of 2.
        %      Slope and intercept of a power law are independent, so
        %      selecting the window on the slope and reading D off the
        %      intercept is not circular.
        %
        %   3. BINS THAT CARRY NO DYNAMICS ARE EXCLUDED, NOT FITTED. A flat
        %      D(q,dt) -- the signal already decorrelated before the first
        %      frame -- yields a perfectly confident, perfectly meaningless
        %      tau from any crossing- or optimiser-based estimator. A bin
        %      is used only if it has contrast, fits well, and has its tau
        %      strictly inside the observable window.
        %
        %   4. Gamma = D q^2 IS IMPOSED, NOT AVERAGED OVER. D comes from
        %      the intercept of log(1/tau) against log(q) at fixed slope 2,
        %      i.e. one D from all usable bins simultaneously. The old
        %      fallback averaged per-q D estimates, which weights the
        %      noisiest bins equally with the best.
        %
        %   NOTE ON THE OLD ABSOLUTE SCALE. fitDDMNoOptim set
        %   MSD_final = D*t, and getParams then fitted '0.5*a*x' to it,
        %   giving a = 2*D and reporting that as the diffusion
        %   coefficient. Every viscosity from that chain is therefore a
        %   factor 2 too LOW, on top of the q-mislabelling in the old
        %   CalculateDelta2. This function computes eta directly from
        %   Stokes-Einstein and has no such factor.
        %
        %   PARAMETERS -- all optional, read from obj.info.ddmParam, with
        %   the defaults below if the field is absent:
        %       Alpha        1        1 = Brownian; only change with cause
        %       CapGrid      0.08..0.38   lag windows to scan
        %       MinContrast  0.15     A/(A+B) below this = no dynamics
        %       MinR2        0.90     per-q curve fit quality
        %       MinPowR2     0.95     Gamma(q) power-law quality
        %       MaxExpDev    0.35     reject if no window gives |exp-2| < this
        %   and, as before: Qmin, Qmax, ROISize, ParticleSize [nm],
        %   Temp [K], Scanning, plus obj.info.PxSize [nm] and
        %   obj.info.Dimension.

            % ------------------------------------------------ options
            doSave  = true;
            verbose = true;
            for k = 1:2:numel(varargin)
                switch lower(varargin{k})
                    case 'save',    doSave  = varargin{k+1};
                    case 'verbose', verbose = varargin{k+1};
                end
            end

            kB = 1.380649e-23;

            alphaFix  = obj.ddmParamOr('Alpha',       1);
            capGrid   = obj.ddmParamOr('CapGrid',     [0.08 0.10 0.12 0.14 0.16 ...
                                                       0.18 0.20 0.23 0.26 0.30 0.34 0.38]);
            minContr  = obj.ddmParamOr('MinContrast', 0.15);
            minR2     = obj.ddmParamOr('MinR2',       0.90);
            minPowR2  = obj.ddmParamOr('MinPowR2',    0.95);
            maxExpDev = obj.ddmParamOr('MaxExpDev',   0.35);

            Rm    = obj.info.ddmParam.ParticleSize/2 * 1e-9;   % [m]
            tempK = obj.info.ddmParam.Temp;                    % [K]

            switch obj.info.Dimension
                case '1D', msdFactor = 2;
                case '2D', msdFactor = 4;
                case '3D', msdFactor = 6;
                otherwise, error('Unknown dim, dim needs to be provided as 1D 2D or 3D')
            end

            nPlanes = size(obj.DDMOutput, 1);
            Results = cell(1, nPlanes);

            for c = 1:nPlanes

                % ------------------------------ unpack the surface
                Tbl = obj.DDMOutput{c,1};
                if isempty(Tbl)
                    Results{1,c} = obj.emptyMSDResult();
                    obj.FitResults{c,1} = obj.emptyFitResult();
                    continue
                end

                nq = height(Tbl);                       % all bins: the old
                                                        % "height-1" silently
                                                        % discarded the top q bin
                q  = double(Tbl.QVector(:));
                t  = double(Tbl.Time{1,1}(:)).';        % 1 x nt
                Dm = zeros(nq, numel(t));
                for i = 1:nq
                    Dm(i,:) = double(Tbl.DDMSignalValue{i,1});
                end

                % ------------------------------ usable q range
                px_um = obj.info.PxSize * 1e-3;
                if strcmp(obj.info.ddmParam.Scanning, 'on')
                    % lowest q an L-pixel ROI can support, and the true
                    % Nyquist limit (pi/px, not 2*pi/px), capped by Qmax
                    L_px = obj.info.ddmParam.ROISize + 1;
                    q1 = 2*pi / (L_px * px_um);
                    q2 =  pi / px_um;
                else
                    q1 = 3;
                    q2 = 10;
                end

                % ================================================
                %  scan the lag window; keep the one that gives q^2
                % ================================================
                best = []; bestDev = inf; nCand = 0;

                for cap = capGrid
                    opts = struct('alpha', alphaFix, 'maxLagFrac', cap, ...
                                  'minContrast', minContr, 'minR2', minR2);
                    F = obj.ddmFitSurface(Dm, q, t, opts);

                    u = F.usable & F.q >= q1 & F.q <= q2;
                    if sum(u) < 3, continue; end

                    lq = log(F.q(u));
                    lg = log(1 ./ F.tau(u));
                    p  = polyfit(lq, lg, 1);
                    rr = 1 - var(lg - polyval(p, lq)) / var(lg);
                    if ~isfinite(rr) || rr < minPowR2, continue; end

                    nCand = nCand + 1;
                    dev = abs(p(1) - 2);
                    if dev < bestDev
                        bestDev = dev;
                        % D from the intercept at FIXED slope 2, i.e. one D
                        % explaining every usable bin at once
                        res       = lg - 2*lq;
                        best.D    = exp(mean(res));
                        best.sd   = std(res);          % scatter about Gamma = D q^2
                        best.exp  = p(1);
                        best.r2   = rr;
                        best.cap  = cap;
                        best.u    = u;
                        best.F    = F;
                        best.tmax = F.Properties.UserData.tUsed(end);
                    end
                end

                % ================================================
                %  results
                % ================================================
                if isempty(best) || bestDev > maxExpDev
                    if verbose
                        if nCand == 0
                            warning('MPDDMMovie:noUsableBins', ...
                                ['plane %d: no lag window produced 3 usable q bins ' ...
                                 'in %.2f - %.2f um^-1.'], c, q1, q2);
                        else
                            warning('MPDDMMovie:noQ2Window', ...
                                ['plane %d: %d candidate windows, but the closest free ' ...
                                 'Gamma exponent was %.2f (want 2 +/- %.2f).'], ...
                                 c, nCand, best.exp, maxExpDev);
                        end
                    end
                    Results{1,c} = obj.emptyMSDResult();
                    obj.FitResults{c,1} = obj.emptyFitResult();
                    obj.FitResults{c,1}.nCandidates = nCand;
                    continue
                end

                F = best.F;  u = best.u;
                Dc  = best.D;                                   % [um^2/s]
                eta = kB*tempK / (6*pi*Rm * Dc*1e-12) * 1e3;    % [cP]

                % Anomalous exponent, self-consistently: MSD ~ t^alpha gives
                % Gamma ~ q^(2/alpha), so alpha = 2/exponent. Brownian data
                % return the measured exponent ~2 and therefore alpha ~1.
                alphaOut = 2 / best.exp;

                % ---- FitResults: same field names as the old fitDDM
                FR = struct();
                FR.ParamA    = F.A(u);
                FR.ParamB    = F.B(u);
                FR.MSD       = msdFactor * Dc * t;
                FR.tau       = t;
                FR.MSDstddev = best.sd;      % scatter of log(1/tau) about D*q^2
                                             % small = good; replaces fminsearch fval
                FR.MSDExit   = 1;
                FR.MSDmethod = 'SurfaceFit_adaptive';
                % ---- and the diagnostics the old chain never gave you
                FR.q_perq       = F.q(u);
                FR.tau_perq     = F.tau(u);
                FR.D_perq       = 1 ./ (F.tau(u) .* F.q(u).^2);
                FR.contrast_perq= F.contrast(u);
                FR.r2_perq      = F.r2(u);
                FR.qLo          = min(F.q(u));
                FR.qHi          = max(F.q(u));
                FR.nUsedBins    = sum(u);
                FR.capUsed      = best.cap;
                FR.tmaxUsed     = best.tmax;
                FR.expFree      = best.exp;
                FR.r2Pow        = best.r2;
                FR.nCandidates  = nCand;
                FR.surface      = F;         % every bin, used or not
                obj.FitResults{c,1} = FR;

                % ---- MSDResults: same three fields retrieveDDMMovies reads
                R = struct();
                R.Diff    = Dc;
                R.alpha   = alphaOut;
                R.n       = eta;
                R.expFree = best.exp;
                R.r2Pow   = best.r2;
                R.qLo     = FR.qLo;
                R.qHi     = FR.qHi;
                R.nBins   = FR.nUsedBins;
                R.cap     = best.cap;
                Results{1,c} = R;

                if verbose
                    fprintf(['plane %d: D = %.4f um^2/s, eta = %.2f cP, alpha = %.3f | ' ...
                             'exp %.2f (R^2 %.3f), %d bins %.2f-%.2f um^-1, ' ...
                             'window %.2f (%.2f s)\n'], ...
                             c, Dc, eta, alphaOut, best.exp, best.r2, ...
                             FR.nUsedBins, FR.qLo, FR.qHi, best.cap, best.tmax);
                end

                if doSave
                    MSD_final = FR.MSD;
                    save(obj.ddmFilePath(append('MSD_', num2str(c), '.mat')), 'MSD_final');
                end
            end

            obj.MSDResults = Results;
            if doSave
                save(obj.ddmFilePath('MSDResults.mat'), 'Results');
            end
        end


        function F = ddmFitSurface(obj, D, q, t, opts) %#ok<INUSL>
        %DDMFITSURFACE Per-q fit of A, B and tau by a global tau scan.
        %
        %   Model:  D(q,dt) = A(q)*[1 - exp(-(dt/tau)^alpha)] + B(q)
        %
        %   With tau fixed the model is linear in A and B, so every trial
        %   tau costs ONE backslash for ALL q bins at once -- which is what
        %   makes the 12-window scan in fitDDMSurface affordable.
        %
        %   Returns a table with q, A, B, tau, contrast, r2, usable.

            q = q(:);  t = t(:);
            nq = numel(q);

            % ---- cap the lag range
            nUse = max(10, round(opts.maxLagFrac * numel(t)));
            nUse = min(nUse, numel(t));
            tc = t(1:nUse);
            Dc = D(:, 1:nUse);

            % ---- fit on log-spaced lags: linear spacing massively
            %      over-weights the tail, where the plateau lives
            li = unique(round(logspace(0, log10(nUse), 60)));
            tf = tc(li);

            taus = logspace(log10(tc(1)/4), log10(tc(end)*4), 400);
            one  = ones(numel(tf), 1);

            Ds   = Dc(:, li).';                     % nLag x nq
            good = all(isfinite(Ds), 1);

            sse = inf(1, nq);  Av = zeros(1, nq);
            Bv  = zeros(1, nq); tv = zeros(1, nq);
            for j = 1:numel(taus)
                X   = [1 - exp(-(tf(:)./taus(j)).^opts.alpha), one];
                AB  = X \ Ds;                       % 2 x nq
                e   = sum((X*AB - Ds).^2, 1);       % 1 x nq
                bet = (e < sse) & (AB(1,:) > 0) & good;
                sse(bet) = e(bet);
                Av(bet)  = AB(1,bet);
                Bv(bet)  = AB(2,bet);
                tv(bet)  = taus(j);
            end

            sst = sum((Ds - mean(Ds,1)).^2, 1);
            A   = Av(:);  B = Bv(:);  tau = tv(:);
            r2  = (1 - sse ./ max(sst, realmin)).';
            A(~good) = NaN; B(~good) = NaN; tau(~good) = NaN; r2(~good) = NaN;

            contrast = A ./ max(A + B, eps);

            % The lower tau bound is 1.5 frames, not 2: on the validated
            % movie q = 6.70 has tau = 1.6 frames and is a GOOD bin
            % (R^2 0.967, within 3% of the Brownian prediction). The bin
            % that must go there is q = 8.02, whose tau is nearly identical
            % but whose contrast has collapsed. Contrast is the
            % discriminator at high q, not tau.
            usable = isfinite(tau) & contrast > opts.minContrast & ...
                     r2 > opts.minR2 & tau > 1.5*tc(1) & ...
                     tau < tc(end)/1.5 & q > 0;

            F = table(q, A, B, tau, contrast, r2, usable);
            F.Properties.UserData = struct('tUsed', tc, 'nLagUsed', nUse, ...
                                           'nLagTotal', numel(t), 'opts', opts);
        end


        function v = ddmParamOr(obj, name, default)
        %DDMPARAMOR Read obj.info.ddmParam.(name), or fall back to a default.
        %   Lets the new fit run on an old ddmParam struct unchanged.
            if isfield(obj.info.ddmParam, name) && ~isempty(obj.info.ddmParam.(name))
                v = obj.info.ddmParam.(name);
            else
                v = default;
            end
        end


        function p = ddmFilePath(obj, name)
        %DDMFILEPATH Where the per-movie outputs go. One place, not three.
            p = fullfile(obj.raw.movInfo.Path, 'calibrated1', name);
        end


        function R = emptyMSDResult(obj) %#ok<MANU>
        %EMPTYMSDRESULT A failed fit must be NaN, never a plausible number.
            R = struct('Diff', NaN, 'alpha', NaN, 'n', NaN, 'expFree', NaN, ...
                       'r2Pow', NaN, 'qLo', NaN, 'qHi', NaN, 'nBins', 0, 'cap', NaN, ...
                       'expExpected', NaN, 'K_se', NaN, 'alpha_se', NaN, ...
                       'alphaMSD', NaN, 'KMSD', NaN, 'D_tau0', NaN, 'tau0', NaN, ...
                       'D_frame', NaN, 'tauRef', NaN, 'D_ref', NaN, 'D_ref_se', NaN, 'blurModel', '');
        end


        function FR = emptyFitResult(obj) %#ok<MANU>
            FR = struct('ParamA', [], 'ParamB', [], 'MSD', [], 'tau', [], ...
                        'MSDstddev', NaN, 'MSDExit', 0, ...
                        'MSDmethod', 'SurfaceFit_adaptive_FAILED', ...
                        'q_perq', [], 'tau_perq', [], 'D_perq', [], ...
                        'contrast_perq', [], 'r2_perq', [], ...
                        'qLo', NaN, 'qHi', NaN, 'nUsedBins', 0, ...
                        'capUsed', NaN, 'tmaxUsed', NaN, 'expFree', NaN, ...
                        'r2Pow', NaN, 'nCandidates', 0, 'surface', []);
        end

      
        function [AverageDDMValueAtR, anisotropy_values] = AverageRadialy3D(obj, AvgFFT, FrameSize, critangle, NumBins)

            [RadialValueInQSpace, ValidRange] = obj.Get3DGrid(FrameSize, critangle);
            AvgFFT = gather(AvgFFT);
        
            if ~isequal(size(AvgFFT), size(RadialValueInQSpace))
                error('Differential image and reference frame q vector do not have same dimensions')
            end
        
            qvals = RadialValueInQSpace(ValidRange);
            qvals = qvals(qvals > 0);
            MinQ = min(qvals);
            MaxQ = max(qvals);
            edges = linspace(MinQ, MaxQ, NumBins + 1);
            binCenters = edges(2:end);  % use right edge as R, consistent with original
        
            % Assign each valid pixel to a bin (0 = out of range or invalid)
            binIdx = zeros(size(RadialValueInQSpace));
            binIdx(ValidRange) = discretize(RadialValueInQSpace(ValidRange), edges);
        
            AverageDDMValueAtR = nan(NumBins, 2);
            doAnisotropy = strcmp(obj.info.ddmParam.AngularAnisotropy, 'on');
            if doAnisotropy
                anisotropy_values = nan(NumBins, 2);
            else
                anisotropy_values = [];
            end
        
            for b = 1:NumBins
                mask = binIdx == b;
                if ~any(mask(:)), continue; end
        
                vals = AvgFFT(mask);
                AverageDDMValueAtR(b,:) = [binCenters(b), mean(vals, 'omitnan')];
        
                if doAnisotropy
                    RadiusQSpace = zeros(size(AvgFFT));
                    RadiusQSpace(mask) = AvgFFT(mask);
                    AngularResults = obj.angularIntensityProfile(RadiusQSpace);
                    I_max = max(AngularResults.intensity);
                    I_min = min(AngularResults.intensity);
                    anisotropy_values(b,:) = [binCenters(b), (I_max - I_min) / (I_max + I_min)];
                end
            end
        end
        function result = angularIntensityProfile(obj, A)
           
            nbins = 360; % default: 1° angular resolution
            [nrows, ncols] = size(A);
            cx = (ncols + 1)/2;
            cy = (nrows + 1)/2;
            [x, y] = meshgrid(1:ncols, 1:nrows);
            vals = A(:);
            x = x(:);
            y = y(:);

            theta = atan2(y - cy, x - cx);  % radians [-pi, pi]
            theta = mod(theta, 2*pi);       % convert to [0, 2π)

            nonzero = vals ~= 0;
            theta = theta(nonzero);
            vals = vals(nonzero);

            edges = linspace(0, 2*pi, nbins+1);
            [~, ~, bin] = histcounts(theta, edges);

            angular_mean = accumarray(bin, vals, [nbins, 1], @mean, NaN);

            theta_centers = (edges(1:end-1) + edges(2:end)) / 2;

            valid = ~isnan(angular_mean);
            theta_centers = theta_centers(valid);
            angular_mean = angular_mean(valid);

            result.theta = theta_centers;
            result.angle_deg = rad2deg(theta_centers);
            result.intensity = angular_mean;         
        end


         function  [RadialValueInQSpace,ValidIndeces]=Get3DGrid(obj,sizes,critangle)

            z = 0;
            for i = 1:2
                if rem(sizes(i), 2) == 0
                    x{i} = 2*pi*(-round(sizes(i)/2):1:round(sizes(i)/2)-1)./((obj.info.PxSize*10^(-3)).*sizes(i));
                elseif rem(size(i), 2) == 1
                    x{i} = 2*pi*(-round(sizes(i)/2)+1:1:round(sizes(i)/2)-1)./((obj.info.PxSize*10^(-3)).*sizes(i));
                end
            end

            [qx, qy, qz] = meshgrid(x{2}, x{1}, z);
            RadialValueInQSpace = sqrt(qx.^2 + qy.^2 + qz.^2);
            ValidIndeces =  qz./sqrt(qy.^2 + qx.^2 + qz.^2)<abs(cosd(critangle));
        end

         function [AvgFFT] =  CalculateDelta(obj,AvgFFT,FrameSize,dt,c)
            % DiffFrames = {};
            counts = 0;
            nFrames = size(obj.AllFrames, 3);
            for t=1:nFrames-dt
                FrameDelta = obj.AllFrames(:,:,t+dt,c)-obj.AllFrames(:,:,t,c);  
                % DiffFrames{1, end+1} = fftshift(fft2(FrameDelta-mean(FrameDelta,'all')));
                % DiffFrames{2, end} = FrameDelta-mean(FrameDelta,'all');
                FrameDelta = abs( fftshift(fftn(FrameDelta-mean(FrameDelta,'all'),[FrameSize(1),FrameSize(2),FrameSize(3)]))).^2;                  
                AvgFFT = AvgFFT + FrameDelta;  
                counts = counts + 1;
            end
            AvgFFT = AvgFFT./counts;
         end 

         function [AvgFFT] = CalculateDelta2(obj, AvgFFT, FrameSize, dt, c)
            % Two fixes relative to the previous version:
            %
            %  (1) fftshift. Get3DGrid builds the |q| map in CENTRED order
            %      (-N/2 ... N/2-1), which is what fftshift produces. The old
            %      CalculateDelta did fftshift(fftn(...)); CalculateDelta2
            %      dropped it, so the DC bin sat at index (1,1) while the |q|
            %      map expected it at the centre. Every q bin was therefore
            %      mislabelled -- which is why Gamma(q) has no power law.
            %
            %  (2) Linear, not circular, autocorrelation. real(ifft(|Ft|^2))
            %      on an nT-point transform is CIRCULAR: it is symmetric, so
            %      R(nT-tau) = R(tau) and the second half of every D(q,dt)
            %      curve is a mirror of the first half. Zero-padding to 2*nT
            %      gives the linear estimate, and each lag is normalised by
            %      its own number of frame pairs (nT - tau) rather than nT.
            %
            %  (3) Apodisation of the CELL EDGE instead of the frame edge, and
            %      a mask built from ALL frames instead of frame 1. See the
            %      comments in the body. If you change MASK_TAPER_PX here you
            %      must leave the 'hann' flag of ddmBinQDistributionCore false:
            %      that flag models the leakage of a *frame-wide* Hann window,
            %      which no longer exists.

            % --- tunables -------------------------------------------------
            MASK_ERODE_PX = 1;   % px trimmed off the all-frame mask (0 = off)
            MASK_TAPER_PX = 6;   % raised-cosine width on the mask edge (0 = off)
            % --------------------------------------------------------------

            if isempty(obj.ddmCache) || obj.ddmCache.c ~= c

                frames = single(obj.AllFrames(:,:,:,c));
                [~, ~, nT] = size(frames);

                % ---- valid mask: pixels inside the cell for the WHOLE movie.
                %      There is no drift correction upstream, so a mask taken
                %      from frame 1 alone lets boundary pixels flicker between
                %      cell and background over the length of the movie. That
                %      flicker is a large, slow, spatially correlated signal
                %      sitting exactly on the aperture: it inflates A at low q
                %      and drags tau long. The all-frame intersection removes
                %      it, at the cost of a little cell area.
                valid = all(frames ~= 0, 3);
                if MASK_ERODE_PX > 0
                    valid = ddmErodeMask4(valid, MASK_ERODE_PX);
                end

                if ~any(valid(:))
                    error('MPDDMMovie:emptyMask', ...
                        ['CalculateDelta2: the all-frame mask is empty for ' ...
                         'plane %d. The cell drifted off its own segmentation.'], c);
                end

                a0 = sum(sum(frames(:,:,1) ~= 0));
                a1 = sum(valid(:));
                if a0 > 0 && a1 < 0.9*a0
                    warning('MPDDMMovie:maskShrink', ...
                        ['CalculateDelta2: plane %d keeps %d of %d pixels ' ...
                         '(%.0f%%) after the all-frame intersection -- ' ...
                         'this movie drifted.'], c, a1, a0, 100*a1/a0);
                end

                % mean over VALID pixels only, then re-zero the background
                validS = single(valid);
                nv     = max(sum(validS(:)), 1);
                mu     = sum(sum(frames .* validS, 1), 2) ./ nv;

                % ---- apodisation of the CELL OUTLINE, not of the frame border.
                %      The previous version applied a frame-wide 2D Hann. On
                %      masked data the frame border is already zero, so that
                %      window tapered nothing while destroying 50-90% of the
                %      signal power by an amount that depended on where the
                %      cell sat in the field of view -- a per-movie confounder.
                %      A raised cosine over the outermost MASK_TAPER_PX pixels
                %      of the mask apodises the aperture that actually exists.
                if MASK_TAPER_PX > 0
                    apod = ddmMaskTaper(valid, MASK_TAPER_PX);
                else
                    apod = validS;
                end
                frames = (frames - mu) .* apod;

                F = fft2(frames, FrameSize(1), FrameSize(2));
                clear frames
                My = size(F,1); Mx = size(F,2);

                DDM  = zeros(My, Mx, nT, 'single');
                lagN = reshape(single(nT - (0:nT-1)), 1, 1, nT);   % nT - tau

                % chunk over rows so the 2*nT temporal FFT stays in memory
                rowsPerChunk = max(1, floor(2e7 / (Mx * nT)));
                for r0 = 1:rowsPerChunk:My
                    r1 = min(r0 + rowsPerChunk - 1, My);
                    Fc = F(r0:r1, :, :);

                    P    = abs(Fc).^2;
                    cumP = cumsum(P, 3);
                    tot  = cumP(:,:,end);

                    % linear autocorrelation via zero-padded temporal FFT
                    Ft = fft(Fc, 2*nT, 3);
                    cc = real(ifft(abs(Ft).^2, [], 3));
                    cc = cc(:,:,1:nT);                  % lags 0 .. nT-1

                    z  = zeros(size(tot), 'single');
                    S1 = tot - cat(3, z, cumP(:,:,1:nT-1));      % sum |F(t+tau)|^2
                    S2 = cat(3, tot, flip(cumP(:,:,1:nT-1), 3)); % sum |F(t)|^2

                    DDM(r0:r1,:,:) = (S1 + S2 - 2*cc) ./ lagN;
                end
                clear F

                % centre the q axis to match Get3DGrid
                DDM = fftshift(fftshift(DDM, 1), 2);

                obj.ddmCache.DDM   = DDM;
                obj.ddmCache.c     = c;
                obj.ddmCache.valid = valid;   % mask actually used (all-frame)
            end

            AvgFFT = AvgFFT + obj.ddmCache.DDM(:,:, dt+1);
         end

         function DDMOutput = ConvertOutput(obj, DDMOutList,ExpTime)
            DDMOutput = table(0,{[]},{[]},'VariableNames',{'QVector','Time','DDMSignalValue'});
            warning('off','all')
            for i=2:size(DDMOutList,1)
                DDMOutput.QVector(i-1) = DDMOutList(i,1);
                DDMOutput.Time(i-1) = {DDMOutList(1,2:end)*ExpTime};
                DDMOutput.DDMSignalValue(i-1) ={DDMOutList(i,2:end)};
    
            end
            warning('on','all')
         end


        % =================================================================
        %  LEGACY (superseded by fitDDMAnomalous / fitDDMSurface).
        %  Kept only so that older scripts calling them do not break.
        % =================================================================

        function fitDDM(obj)
            for c = 1:size(obj.DDMOutput, 1)
        
                nRows = size(obj.DDMOutput{c,1}, 1) - 1;
                D  = zeros(nRows, length(obj.DDMOutput{c,1}.DDMSignalValue{1,1}));
                q  = zeros(1, nRows);
                A0 = zeros(nRows, 1);
                B0 = zeros(nRows, 1);
        
                for i = 1:nRows
                    D(i,:) = obj.DDMOutput{c,1}.DDMSignalValue{i,1};
                    q(i)   = obj.DDMOutput{c,1}.QVector(i);
                    B0(i)  = D(i, 1);
                    smoothD = smooth(D(i,:));
                    dec_idx = find(diff(smoothD) < 0, 1, 'first');
                    if ~isempty(dec_idx) && dec_idx > 1
                        A0(i) = D(i, dec_idx) - B0(i);
                    else
                        A0(i) = D(i, end) - B0(i);
                    end
                    A0(i) = max(A0(i), 1e-10);
                end
        
                t = obj.DDMOutput{c,1}.Time{1,1};
        
                px_um = obj.info.PxSize * 1e-3;
                if strcmp(obj.info.ddmParam.Scanning, 'on')
                    % lowest q an L-pixel ROI can support, and the true Nyquist
                    % limit (pi/px, not 2*pi/px) capped by the user's Qmax
                    L_px  = obj.info.ddmParam.ROISize + 1;
                    q1 = 2*pi / (L_px * px_um);
                    q2 = pi / px_um;
                else
                    q1 = 3;
                    q2 = 10;
                end
        
                q_idx = (q >= q1) & (q <= q2);
                q_sel = q(q_idx)';
                D_sel = D(q_idx, :);
                params0 = [A0(q_idx); B0(q_idx)];
        
                % --- Primary pipeline: optimization-based MSD (Edera 2017) ---
                options = optimset('MaxIter', 10000, 'TolFun', 1e-4, 'Display', 'iter');
                [params_opt, fval, exitflag] = fminsearch(@cost_function, params0, options);
        
                n_q = length(q_sel);
                A_opt = params_opt(1:n_q);
                B_opt = params_opt(n_q+1:end);
        
                obj.FitResults{c,1}.ParamA    = A_opt;
                obj.FitResults{c,1}.ParamB    = B_opt;
                obj.FitResults{c,1}.MSDstddev = fval;
                obj.FitResults{c,1}.MSDExit   = exitflag;
        
                [~, MSD_primary] = cost_function(params_opt);
        
                % --- Check if primary MSD is usable ---
                % Criteria: first 5 points must exist (non-NaN) and be monotonically increasing
                use_fallback = false;
                first5 = MSD_primary(1:min(5, end));
                if all(isnan(first5))
                    use_fallback = true;
                elseif any(isnan(first5)) || any(diff(first5) <= 0)
                    use_fallback = true;
                end
        
                if ~use_fallback
                    MSD_final = MSD_primary;
                    obj.FitResults{c,1}.MSDmethod = 'Edera2017';
                else
                    % --- Fallback pipeline: per-q exponential fit (Cerbino 2008) ---
                    % Model per q: D(q,t) = A(q)*(1 - exp(-t/tau(q))) + B(q)
                    % D_coeff(q) = 1 / (tau(q) * q^2)
                    % MSD(t) per q: 4 * D_coeff(q) * t
                    % Final MSD: mean over q-vectors
        
                    % --- Fallback pipeline: per-q exponential fit (Cerbino 2008) ---
                    MSD_perq = NaN(n_q, length(t));
                    D_coeffs = NaN(n_q, 1);
                    
                    for i = 1:n_q
                        isf_i = D_sel(i, :);   % [1 x n_t]
                    
                        % Better A, B initial guesses from the ISF shape directly
                        B_init = min(isf_i);                    % baseline ~ minimum of ISF
                        A_init = max(isf_i) - B_init;          % amplitude ~ range of ISF
                        A_init = max(A_init, 1e-10);
                    
                        % Better tau initialization: find where ISF reaches 50% of plateau
                        % rather than 63%, more robust when plateau is not fully reached
                        half_plateau = B_init + 0.5 * A_init;
                        cross_idx = find(isf_i >= half_plateau, 1, 'first');
                        if ~isempty(cross_idx) && cross_idx > 1
                            % Interpolate for smoother estimate
                            tau_init = interp1(isf_i(cross_idx-1:cross_idx), ...
                                               t(cross_idx-1:cross_idx), half_plateau);
                        elseif ~isempty(cross_idx)
                            tau_init = t(cross_idx);
                        else
                            % ISF never reaches half plateau: use last time point
                            tau_init = t(end);
                        end
                        tau_init = max(tau_init, t(1));
                    
                        p0 = [A_init, B_init, tau_init];
                    
                        % Jointly optimize A, B, tau
                        fit_err = @(p) sum((isf_i - ...
                            (abs(p(1)) .* (1 - exp(-t ./ abs(p(3)))) + p(2))).^2);
                    
                        try
                            p_opt = fminsearch(fit_err, p0, ...
                                optimset('MaxIter', 5000, 'TolFun', 1e-10, 'Display', 'off'));
                            A_fit   = abs(p_opt(1));
                            B_fit   = p_opt(2);
                            tau_fit = abs(p_opt(3));
                    
                            % Sanity check: tau must be within the measured time range
                            if tau_fit < t(1) || tau_fit > t(end)*10
                                tau_fit = tau_init;
                            end
                        catch
                            A_fit   = A_init;
                            B_fit   = B_init;
                            tau_fit = tau_init;
                        end
                    
                        % D_coeff in units consistent with q (µm⁻¹) and t (s) → µm²/s
                        D_coeffs(i)    = 1 / (tau_fit * q_sel(i)^2);
                        MSD_perq(i, :) = 4 * D_coeffs(i) * t;
                    end
                    
                    % Report per-q diffusion for diagnostics
                    obj.FitResults{c,1}.D_perq   = D_coeffs;
                    obj.FitResults{c,1}.q_perq   = q_sel;
                    
                    % Exclude outlier q-vectors (D more than 2 std from median)
                    D_median = median(D_coeffs, 'omitnan');
                    D_std    = std(D_coeffs, 'omitnan');
                    good_q   = abs(D_coeffs - D_median) < 2 * D_std;
                    
                    if any(good_q)
                        MSD_final = mean(MSD_perq(good_q, :), 1);
                    else
                        MSD_final = mean(MSD_perq, 1);
                    end

                    obj.FitResults{c,1}.MSDmethod = 'Cerbino2008_fallback';
                end
        
                obj.FitResults{c,1}.MSD = MSD_final;
                obj.FitResults{c,1}.tau = (1:length(MSD_final)) * obj.info.ddmParam.ExpTime;
        
                % Trim trailing NaNs (only relevant for primary pipeline)
                firstNaN = find(isnan(obj.FitResults{c,1}.MSD), 1, 'first');
                if ~isempty(firstNaN)
                    obj.FitResults{c,1}.MSD = obj.FitResults{c,1}.MSD(1:firstNaN-1);
                    obj.FitResults{c,1}.tau = obj.FitResults{c,1}.tau(1:firstNaN-1);
                end
        
                Filename = fullfile(obj.calibrated{1,1}.mainPath, ['MSD_' num2str(c) '.mat']);
                MSD_final = obj.FitResults{c,1}.MSD;
                save(Filename, 'MSD_final');
        
            end  % end cell loop
        
        
            % =========================================================
            function [sigma2, MSD_avg] = cost_function(params)
            % Implements Edera et al. (2017) Appendix A optimization procedure.
            % q_sel, D_sel, t are captured from the enclosing scope.
        
                n_q = length(q_sel);
                A = params(1:n_q);
                B = params(n_q+1:end);
        
                ratio  = (D_sel - B) ./ A;
                valid  = (ratio > 0) & (ratio < 1);
                q2_mat = repmat(q_sel.^2, 1, length(t));
        
                MSD_tq = NaN(n_q, length(t));
                MSD_tq(valid) = (-4 ./ q2_mat(valid)) .* log(1 - ratio(valid));
        
                threshold = repmat(4 ./ q_sel.^2, 1, length(t));
                J_t = (MSD_tq < threshold) & ~isnan(MSD_tq);
                N_t = sum(J_t, 1);
        
                MSD_avg = NaN(1, length(t));
                for j = 1:length(t)
                    if N_t(j) > 0
                        MSD_avg(j) = mean(MSD_tq(J_t(:,j), j));
                    end
                end
        
                sigma2_t = NaN(1, length(t));
                for j = 1:length(t)
                    if N_t(j) > 1 && MSD_avg(j) > 0
                        msd_q = MSD_tq(J_t(:,j), j);
                        if all(msd_q > 0)
                            log_ratios  = log(msd_q ./ MSD_avg(j));
                            sigma2_t(j) = sum(log_ratios.^2) / (N_t(j) - 1);
                        end
                    end
                end
        
                sigma2 = nansum(sigma2_t);
            end  % end cost_function
        
        end  % end fitDDM

        function fitDDMNoOptim(obj)
            for c = 1:size(obj.DDMOutput, 1)
                for i = 1:size(obj.DDMOutput{c,1},1)-1
                    D(i,:) = obj.DDMOutput{c,1}.DDMSignalValue{i,1};
                    q(i) = obj.DDMOutput{c,1}.QVector(i);
                    try
                        A0(i,1) = D(i, find(diff(smooth(D(i,:))) < 0, 1, 'first'));
                    catch
                        A0(i,1) = D(i, end);
                    end
                    B0(i,1) = D(i,1);
                end
                t = obj.DDMOutput{c,1}.Time{1,1} ;

                px_um = obj.info.PxSize * 1e-3;
                if strcmp(obj.info.ddmParam.Scanning, 'on')
                    % lowest q an L-pixel ROI can support, and the true Nyquist
                    % limit (pi/px, not 2*pi/px) capped by the user's Qmax
                    L_px  = obj.info.ddmParam.ROISize + 1;
                    q1 = 2*pi / (L_px * px_um);
                    q2 = pi / px_um;
                else
                    q1 = 3;
                    q2 = 10;
                end
    
                q_idx = (q >= q1) & (q <= q2);
                q_sel = q(q_idx);
                D_sel = D(q_idx, :);
                A_sel = A0(q_idx);
                B_sel = B0(q_idx);
                q_sel = q(q_idx);

               for i = 1:size(D_sel, 1)
                   ISF = D_sel(i,:);
                   %model = append(num2str(A_sel(i)-B_sel(i)), '*(1-exp(-x*a*(', num2str(q_sel(i)), '^2)))+', num2str(B_sel(i)));
                   model = append('a*(1-exp(-x*b*(', num2str(q_sel(i)), '^2)))+c');
                   f = fit(t', ISF', model);
                   param = coeffvalues(f);
                   A_opt(i,1) = param(1);
                   B_opt(i,1) = param(3);
                   Diffusion(i,1) = param(2);
               end
                
                obj.FitResults{c,1}.ParamA = A_opt;
                obj.FitResults{c,1}.ParamB = B_opt;

                MSD_final = nanmean(rmoutliers(Diffusion))*t;
    
                obj.FitResults{c,1}.MSD = MSD_final;
                obj.FitResults{c,1}.tau = [1:size(MSD_final, 2)]*obj.info.ddmParam.ExpTime;
                obj.FitResults{c,1}.MSDstddev = NaN;
                obj.FitResults{c,1}.MSDExit = NaN;
    
                Filename = append(obj.calibrated{1, 1}.mainPath, filesep, 'MSD_', num2str(c), '.mat');
                Filename(1) = obj.raw.fullPath(1);
                Filename = append(obj.raw.movInfo.Path, filesep, 'calibrated1', filesep, 'MSD_', num2str(c), '.mat');
                save(Filename, 'MSD_final');

                ValidPart = find(isnan(obj.FitResults{c,1}.MSD), 1, 'first');
                if ~isempty(ValidPart)
                    obj.FitResults{c,1}.MSD = obj.FitResults{c,1}.MSD(1:ValidPart-1);
                else
                    % obj.FitResults{c,1}.MSD = obj.FitResults{c,1}.MSD(1:(size(obj.FitResults{c,1}.MSD,2)/2));
                end
            end
        end

        function getParams(obj)
             for c = 1:size(obj.FitResults,1)
                 Results{1,c}.Diff = MSD.getDiffCoeff(obj.FitResults{c,1}.MSD, obj.FitResults{c,1}.tau,...
                     obj.info.ddmParam.FitRDiff, obj.info.Dimension);

                 switch obj.info.Dimension
                    case '1D'
                        equation = '2*a*x+b';
                    case '2D'
                        equation = '4*a*x+b';
                    case '3D'
                        equation = '6*a*x+b';
                    otherwise
                        error('Unknown dim, dim needs to be provided as 1D 2D or 3D')
                 end

                 assert(min(size(obj.FitResults{c,1}.MSD))==1,'MSD needs to be provided as a vector')

                 tofit = obj.FitResults{c,1}.MSD(1:obj.info.ddmParam.FitRDiff);
                 tau   = obj.FitResults{c,1}.tau(1:obj.info.ddmParam.FitRDiff);

                 % NOTE: 'equation' is built above but the fit below hardcodes
                 % '0.5*a*x'. Against a 2D MSD (= 4*D*t) that makes a = 8*D.
                 % Verify against a known-viscosity standard before trusting
                 % absolute numbers -- see the separate note.
                 [f, gov] = fit(tau(:), tofit(:), '0.5*a*x');

                 g = coeffvalues(f);
                 D = g(1);
                 Results{1,c}.Diff = D;
                 try
                    Results{1,c}.alpha = MSD.getDiffTypeAlpha2(obj.FitResults{c,1}.MSD',...
                        obj.info.ddmParam.ExpTime, sqrt(Results{1,c}.Diff)*obj.info.ddmParam.ExpTime);
                 catch
                     Results{1,c}.alpha = NaN;
                 end
                 Results{1,c}.n = MSD.getViscosity(Results{1,c}.Diff,...
                     obj.info.ddmParam.ParticleSize*10^(-3), obj.info.ddmParam.Temp);
             end

             obj.MSDResults = Results;
             Filename = append(obj.raw.movInfo.Path, filesep, 'calibrated1', filesep, 'MSDResults.mat');
             save(Filename, "Results");
         end
    end

    methods (Static)
        function R = ddmAnomalousFit(Dm, q, t, opts)
        %DDMANOMALOUSFIT Global fBm fit of a DDM surface D(q,dt) -> K, alpha.
        %   R = Core.MPDDMMovie.ddmAnomalousFit(Dm, q, t, opts)
        %   See ddmAnomalousFitCore (end of this file) for model and options.
            if nargin < 4, opts = struct(); end
            R = ddmAnomalousFitCore(Dm, q, t, opts);
        end

        function [qMean, Qs, Ws, binIdx] = ddmBinQDistribution(frameSize, pxSize_nm, numBins, hann, M)
        %DDMBINQDISTRIBUTION q content of the radial bins of mainDDM.
        %   [qMean, Qs, Ws] = Core.MPDDMMovie.ddmBinQDistribution([H W], pxSize_nm, NumBins, hann, M)
        %   See ddmBinQDistributionCore (end of this file).
            if nargin < 4, hann = []; end
            if nargin < 5, M = []; end
            [qMean, Qs, Ws, binIdx] = ddmBinQDistributionCore(frameSize, pxSize_nm, numBins, hann, M);
        end

        function [Dm, t] = ddmRadialAverage(cube, binIdx, frameTime)
        %DDMRADIALAVERAGE Radial average of a fftshifted DDM cube (Ny x Nx x nT).
        %   [Dm, t] = Core.MPDDMMovie.ddmRadialAverage(obj.ddmCache.DDM, binIdx, ExpTime)
            [Dm, t] = ddmRadialAverageCore(cube, binIdx, frameTime);
        end
    end
end


% ==========================================================================
%  LOCAL FUNCTIONS: fBm DDM fit engine (used by fitDDMAnomalous and by the
%  static methods ddmAnomalousFit / ddmBinQDistribution)
% ==========================================================================

function R = ddmAnomalousFitCore(Dm, q, t, opts)
%DDMANOMALOUSFITCORE Global fBm fit of a DDM structure function D(q, dt).
%
%   R = ddmAnomalousFitCore(Dm, q, t, opts)
%
%   Dm   : nq x nt DDM signal D(q, dt)  (e.g. from MPDDMMovie.mainDDM)
%   q    : nq x 1 wave vectors [um^-1] (bin CENTRES - see MPDDMMovie note)
%   t    : 1 x nt lag times [s] (uniform or already log-spaced)
%   opts : struct, all fields optional (defaults below)
%
%   MODEL (Gaussian displacements, fBm):
%       ISF   f(q, s)   = exp(-q^2 K |s|^alpha)          MSD_2D = 4 K t^alpha
%       blur  F(q, dt)  = <f(q, dt + u)>_u , u ~ triangle on [-Te, Te]
%                         (exact for a camera integrating over exposure Te)
%       DDM   D(q, dt)  = A(q) [F(q,0) - F(q,dt)] + B(q)
%   Two GLOBAL parameters (K [um^2/s^alpha], alpha) are shared by all q bins;
%   A(q) and B(q) are linear and solved in closed form for every trial
%   (K, alpha). A coarse grid over (tau0, alpha) followed by a simplex refine
%   gives the global optimum without starting guesses. Parametrisation:
%   K = 1 / (q0^2 tau0^alpha), q0 = geometric mean of the fitted q bins
%   (tau0 and alpha are nearly uncorrelated, K and alpha are not).
%
%   Q-RANGE (no guessing):
%     1. physical limits:  q >= QLowBins * 2*pi/(px*max(H,W))  (DC / window leakage;
%                          the leakage itself is modelled via qSamples)
%                          q <= QHiFrac * 4*pi*NA/lambda       (optical cutoff)
%     2. noise floor B from bins beyond the optical cutoff (pure camera noise)
%     3. pre-screen: only bins whose D(q,dt) still changes within the lag window
%     4. iterative dynamic selection: keep bins with contrast > MinContrast,
%        per-q R^2 > MinR2 and decay time tau_q inside the lag window
%        [TauMinFrames*frameTime, TauMaxFrac*tmax]; refit until stable. If fewer
%        than 3 bins survive, the criteria are relaxed in two steps.
%     User Qmin/Qmax are ignored unless opts.qRangeMode = 'user'.
%
%   QUALITY CONTROL (independent estimates, not used in the fit):
%     expFree  : free slope of log(1/tau_q) vs log q (per-q tau at fixed alpha);
%                should equal 2/alpha
%     alphaMSD : MSD route (Edera 2017), MSD_q(t) = -(4/q^2) ln(1-(D-B)/A_plateau),
%                pooled over q and fitted with 4 K t^alpha (lags >= 2 frames)
%     K_se, alpha_se : leave-one-q-bin-out jackknife standard errors
%   STABLE OUTPUTS: D_tau0 = K tau0^(alpha-1) and D_frame = K dt^(alpha-1), the
%     apparent D (MSD/4t) at lags inside the window. Test on ideal 2D Brownian
%     movies (300 frames): alpha scatters by ~+/-0.1 between realisations and K
%     (defined at 1 s) by ~+/-25%, while MSD inside the window is within ~5%.
%     With 900 frames alpha = 1.00 +/- 0.03.
%
%   Q-BIN CONTENT: a radial bin mixes a range of q (bin width + Hann-window
%   leakage). Pass opts.qSamples / opts.qWeights (from ddmBinQDistribution) and
%   the model averages the ISF over that range. Without it, bin mixing appears
%   as a stretched decay (alpha biased low).
%
%   REFERENCE LAG: K is D at t = 1 s. Simulations with TAU_REF ~= 1 s define
%     D_0 at TAU_REF, so compare D_ref = K tauRef^(alpha-1) (opts.tauRef = TAU_REF).
%
%   BLUR MODEL (opts.blurModel):
%     'fbm'    motion inside the exposure is the same fBm (real data)
%     'bridge' straight line + Brownian bridge between frame positions: the
%              sub-frame motion of DiffusionSimulationDense. Use this for those
%              simulations; with 'fbm' alpha is biased low by ~0.02-0.05 there.
%     'none'   no motion blur (alpha biased high on blurred data)
%
%   Works in MATLAB and Octave (no toolboxes).

    % ------------------------------------------------------------ options
    def = struct( ...
        'frameTime',   [], ...      % [s]  default: t(1)
        'exposure',    [], ...      % [s]  default: frameTime (continuous camera); 0 = no blur
        'NA',          1.2, ...
        'lambda_nm',   593, ...
        'pxSize_nm',   NaN, ...     % camera pixel in the sample [nm]
        'frameSize',   [NaN NaN], ...% [H W] of the analysed image [px]
        'qMin',        0, ...       % user bounds [um^-1], only used if qRangeMode = 'user'
        'qMax',        Inf, ...
        'qRangeMode',  'auto', ...  % 'auto': q range chosen from optics + data (Qmin/Qmax ignored)
        'minDynamic',  0.05, ...    % pre-screen: relative change of D(q,dt) over the lag window
        'qLowBins',    1.5, ...
        'qHiFrac',     0.9, ...
        'maxLagFrac',  0.25, ...    % fit lags up to this fraction of the longest lag
        'nLagFit',     60, ...      % log-spaced lags used in the fit
        'minContrast', 0.10, ...
        'minR2',       0.80, ...
        'tauMinFrames',1.0, ...
        'tauMaxFrac',  0.5, ...
        'fixNoiseFloor', true, ...  % B(q) = noise floor from bins beyond cutoff (if available)
        'alphaLimits', [0.1 1.9], ...
        'nNodes',      21, ...      % blur quadrature nodes
        'defocusS2',   0, ...       % out-of-focus (z-motion) decorrelation strength, 0 = off
        'blurModel',   'fbm', ...   % 'fbm' (continuous motion), 'bridge' (straight line + Brownian
        'tauRef',      1, ...       % reference lag [s] for D_ref = K tauRef^(alpha-1). Use the
        'qSamples',    [], ...      % nq x M q values contributing to each bin (ddmBinQDistribution)
        'qWeights',    [], ...      % nq x M weights (rows sum to 1)
        'jackknife',   true, ...
        'verbose',     true);
    if nargin < 4 || isempty(opts), opts = struct(); end
    fn = fieldnames(def);
    for i = 1:numel(fn)
        if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end
    end
    q = double(q(:)); t = double(t(:)).'; Dm = double(Dm);
    if isempty(opts.frameTime), opts.frameTime = t(1); end
    if isempty(opts.exposure),  opts.exposure  = opts.frameTime; end
    Te = opts.exposure; dt0 = opts.frameTime;
    if isempty(opts.qSamples)
        QS = q; QW = ones(size(q));
    else
        QS = double(opts.qSamples); QW = double(opts.qWeights);
        QW = bsxfun(@rdivide, QW, sum(QW, 2));
    end

    R = emptyResult();
    R.opts = opts;

    % ------------------------------------------------------------ lags
    tcap = max(10 * dt0, opts.maxLagFrac * t(end));
    inCap = find(t <= tcap + 1e-12);
    targets = logspace(log10(t(inCap(1))), log10(t(inCap(end))), opts.nLagFit);
    li = zeros(size(targets));
    for k = 1:numel(targets)
        [~, li(k)] = min(abs(log(t(inCap)) - log(targets(k))));
    end
    li = inCap(unique(li));
    tf = t(li);
    Y = Dm(:, li);
    finiteRow = all(isfinite(Y), 2) & q > 0;
    R.tFit = tf; R.tmax = tf(end);

    % ------------------------------------------------------------ physical q range
    qc = 4 * pi * opts.NA / (opts.lambda_nm * 1e-3);
    qLoPhys = 0;
    if all(isfinite(opts.frameSize)) && isfinite(opts.pxSize_nm)
        qLoPhys = opts.qLowBins * 2 * pi / (opts.pxSize_nm * 1e-3 * max(opts.frameSize));
    end
    qA = qLoPhys;
    qB = opts.qHiFrac * qc;
    if strcmpi(opts.qRangeMode, 'user')          % only then are Qmin/Qmax enforced
        qA = max(opts.qMin, qA);
        qB = min(opts.qMax, qB);
    end
    phys = finiteRow & q >= qA & q <= qB;
    R.qPhys = [qA qB]; R.qCutoff = qc;

    % ------------------------------------------------------------ noise floor
    Bnoise = NaN;
    noiseBins = finiteRow & q > 1.05 * qc;
    if opts.fixNoiseFloor && nnz(noiseBins) >= 3
        Bnoise = median(mean(Dm(noiseBins, :), 2, 'omitnan'));
    end
    fixB = isfinite(Bnoise);
    R.noiseFloor = Bnoise; R.fixedNoiseFloor = fixB;

    scale = max(Y, [], 2) - min(Y, [], 2);        % per-q normalisation of residuals
    scale(~(scale > 0)) = 1;

    if strcmpi(opts.blurModel, 'none'), Te = 0; end
    nodes = blurNodes(Te, opts.nNodes);
    nodes.s2 = opts.defocusS2;
    nodes.model = lower(opts.blurModel); nodes.dt = dt0; nodes.expFrac = min(Te / dt0, 1);
    aLim = opts.alphaLimits;
    toAlpha = @(p) aLim(1) + diff(aLim) ./ (1 + exp(-p));
    fromAlpha = @(a) -log(diff(aLim) ./ (a - aLim(1)) - 1);

    % ------------------------------------------------------------ pre-screen
    % keep only bins whose D(q,dt) still changes inside the lag window: bins that
    % decorrelated before the first frame (flat at the plateau) or never move
    % (flat at the noise floor) carry no dynamics and would only bias the start.
    nt = numel(tf);
    yStart = mean(Y(:, 1:min(2, nt)), 2);
    yEnd   = mean(Y(:, max(1, nt - round(0.2 * nt)):nt), 2);
    dyn = (yEnd - yStart) ./ max(abs(yEnd), realmin);
    sel0 = phys & dyn > opts.minDynamic;
    if nnz(sel0) < 3, sel0 = phys; end
    R.nPrescreen = nnz(sel0);

    % ------------------------------------------------------------ iterative selection
    % selection criteria, relaxed step by step if too few bins survive
    levels = [opts.minContrast,       opts.minR2,          opts.tauMinFrames,      opts.tauMaxFrac;
              0.5 * opts.minContrast, min(opts.minR2, 0.6), min(opts.tauMinFrames, 0.7), max(opts.tauMaxFrac, 0.8);
              0.2 * opts.minContrast, min(opts.minR2, 0.3), min(opts.tauMinFrames, 0.5), max(opts.tauMaxFrac, 1.0)];
    best = []; selFinal = [];
    tauGrid = logspace(log10(dt0/5), log10(5*tf(end)), 50);
    aGrid = linspace(aLim(1), aLim(2), 38); aGrid = aGrid(2:end-1);
    for lev = 1:size(levels, 1)
        sel = sel0;
        for iter = 1:6
            if nnz(sel) < 3, break; end
            q0 = exp(mean(log(q(sel))));
            cost = @(p) surfaceCost(p, QS(sel,:)/q0, QW(sel,:), tf, Y(sel,:), scale(sel), Bnoise, fixB, nodes, toAlpha);
            cbest = inf; pbest = [0 0];
            for ia = 1:numel(aGrid)
                pa = fromAlpha(aGrid(ia));
                for it = 1:numel(tauGrid)
                    c = cost([log(tauGrid(it)), pa]);
                    if c < cbest, cbest = c; pbest = [log(tauGrid(it)), pa]; end
                end
            end
            [pOpt, cOpt] = fminsearch(cost, pbest, optimset('Display', 'off', 'TolX', 1e-6, ...
                'TolFun', 1e-10, 'MaxIter', 2000, 'MaxFunEvals', 4000));
            tau0 = exp(pOpt(1)); alpha = toAlpha(pOpt(2));
            fitNow = struct('p', pOpt, 'cost', cOpt, 'q0', q0, 'tau0', tau0, 'alpha', alpha);

            % per-q diagnostics for ALL finite bins with the global parameters
            Dg = perQ(QS(finiteRow,:)/q0, QW(finiteRow,:), tf, Y(finiteRow,:), Bnoise, fixB, nodes, tau0, alpha);
            A = nan(size(q)); B = A; r2 = A; F0 = A;
            A(finiteRow) = Dg.A; B(finiteRow) = Dg.B; r2(finiteRow) = Dg.r2; F0(finiteRow) = Dg.F0;
            Aplat = A .* F0;
            contrast = Aplat ./ (Aplat + B);
            tauq = tau0 * (q0 ./ q).^(2 / alpha);
            newSel = phys & contrast > levels(lev,1) & r2 > levels(lev,2) & ...
                     tauq >= levels(lev,3) * dt0 & tauq <= levels(lev,4) * tf(end);

            if isequal(newSel, sel)                       % converged: fit was done on sel
                best = fitNow; selFinal = sel; break
            end
            if nnz(newSel) < 3                            % selection collapsed at this level
                break
            end
            sel = newSel;
            if iter == 6                                  % not converged: accept last fitted set
                best = fitNow; selFinal = sel;
            end
        end
        if ~isempty(selFinal) && nnz(selFinal) >= 3
            break
        end
    end
    R.selectionLevel = lev;

    if isempty(best) || nnz(selFinal) < 3
        R.diagnosis = decayDiagnosis(q, Y, phys, fixB, Bnoise, yEnd, dt0);
        if opts.verbose
            fprintf(['ddmAnomalousFit: no set of >= 3 q bins with resolvable dynamics in the ' ...
                     'q range %.2f-%.2f um^-1 (%d bins pre-screened), even with relaxed ' ...
                     'criteria. Check the frame time, pixel size and lag window.\n'], ...
                     qA, qB, R.nPrescreen);
            G = R.diagnosis;
            fprintf('  lowest bins: q [um^-1] | decorrelated at lag 1 | tau [frames] | apparent D = 1/(tau q^2) [um^2/s]\n');
            for k = 1:size(G, 1)
                fprintf('   %6.3f | %5.2f | %6.2f | %8.3g\n', G(k,1), G(k,2), G(k,3), G(k,4));
            end
            fprintf(['  -> if tau < 1 frame already at the lowest q, the tracers (or z-motion / blinking) ' ...
                     'decorrelate faster than the frame rate can resolve for this field of view.\n']);
        end
        return
    end
    sel = selFinal;
    % diagnostics for the accepted fit (A, B, r2, contrast, tau_q with best parameters)
    Dg = perQ(QS(finiteRow,:)/best.q0, QW(finiteRow,:), tf, Y(finiteRow,:), Bnoise, fixB, nodes, best.tau0, best.alpha);
    A = nan(size(q)); B = A; r2 = A; F0 = A;
    A(finiteRow) = Dg.A; B(finiteRow) = Dg.B; r2(finiteRow) = Dg.r2; F0(finiteRow) = Dg.F0;
    Aplat = A .* F0;
    contrast = Aplat ./ (Aplat + B);
    tauq = best.tau0 * (best.q0 ./ q).^(2 / best.alpha);
    if opts.verbose && lev > 1
        fprintf('ddmAnomalousFit: selection criteria relaxed to level %d to find usable q bins.\n', lev);
    end

    K = 1 / (best.q0^2 * best.tau0^best.alpha);
    R.success = true;
    R.K = K; R.alpha = best.alpha; R.tau0 = best.tau0; R.q0 = best.q0;
    R.sel = sel; R.qUsed = q(sel); R.nBins = nnz(sel);
    R.qLo = min(q(sel)); R.qHi = max(q(sel));
    R.q = q; R.A = A; R.B = B; R.r2 = r2; R.contrast = contrast; R.tau_q = tauq;
    R.cost = best.cost;
    res = surfaceResiduals(best.p, QS(sel,:)/best.q0, QW(sel,:), tf, Y(sel,:), Bnoise, fixB, nodes, toAlpha);
    R.surfaceR2 = 1 - sum(res(:).^2) / sum(sum((Y(sel,:) - mean(Y(sel,:), 2)).^2));
    R.alphaAtLimit = best.alpha < aLim(1) + 0.02 || best.alpha > aLim(2) - 0.02;
    % apparent D = MSD(t)/(4t) at time scales the data actually constrain.
    % K itself is D at t = 1 s, often far outside the lag window, so small
    % errors in alpha become large errors in K; these are much more stable.
    R.D_tau0  = K * best.tau0^(best.alpha - 1);     % at the decay time of bin q0
    R.D_frame = K * dt0^(best.alpha - 1);           % at one frame
    R.tauRef  = opts.tauRef;
    R.D_ref   = K * opts.tauRef^(best.alpha - 1);   % at the user reference lag (MSD = 4 D_ref tauRef at tauRef)

    % ------------------------------------------------------------ QC 1: free slope
    idx = find(sel);
    tauFree = nan(numel(idx), 1);
    for k = 1:numel(idx)
        tg = logspace(log10(tauq(idx(k))/20), log10(tauq(idx(k))*20), 120);
        cb = inf;
        for j = 1:numel(tg)
            g = perQ(QS(idx(k),:)/q(idx(k)), QW(idx(k),:), tf, Y(idx(k),:), Bnoise, fixB, nodes, tg(j), best.alpha);
            c = g.sse / scale(idx(k))^2;
            if c < cb, cb = c; tauFree(k) = tg(j); end
        end
    end
    lq = log(q(idx)); lg = log(1 ./ tauFree);
    pp = polyfit(lq, lg, 1);
    R.expFree = pp(1);
    R.expExpected = 2 / best.alpha;
    R.r2Pow = 1 - var(lg - polyval(pp, lq)) / max(var(lg), realmin);
    R.tauFree = nan(size(q)); R.tauFree(idx) = tauFree;

    % ------------------------------------------------------------ QC 2: MSD route
    lagOK = tf >= 2 * dt0 - 1e-12;
    logMSD = nan(numel(idx), numel(tf));
    for k = 1:numel(idx)
        x = (Y(idx(k), :) - B(idx(k))) / Aplat(idx(k));
        ok = x > 0.05 & x < 0.95 & lagOK;
        logMSD(k, ok) = log(-(4 / q(idx(k))^2) * log(1 - x(ok)));
    end
    nPer = sum(isfinite(logMSD), 1);
    use = nPer >= 2;
    R.msd_t = tf(use);
    R.msd = nan(1, nnz(use));
    for j = find(use)
        v = logMSD(:, j); R.msd(nnz(use(1:j))) = exp(mean(v(isfinite(v))));
    end
    if nnz(use) >= 3
        pm = polyfit(log(R.msd_t), log(R.msd), 1);
        R.alphaMSD = pm(1); R.KMSD = exp(pm(2)) / 4;
    end

    % ------------------------------------------------------------ jackknife
    if opts.jackknife && numel(idx) >= 4
        Kj = nan(numel(idx), 1); aj = Kj; Dj = Kj;
        for k = 1:numel(idx)
            s2 = sel; s2(idx(k)) = false;
            q0j = exp(mean(log(q(s2))));
            cj = @(p) surfaceCost(p, QS(s2,:)/q0j, QW(s2,:), tf, Y(s2,:), scale(s2), Bnoise, fixB, nodes, toAlpha);
            p0 = [log(best.tau0 * (best.q0/q0j)^(2/best.alpha)), best.p(2)];
            pj = fminsearch(cj, p0, optimset('Display', 'off', 'MaxIter', 400, 'MaxFunEvals', 800));
            aj(k) = toAlpha(pj(2)); Kj(k) = 1 / (q0j^2 * exp(pj(1))^aj(k));
            Dj(k) = Kj(k) * opts.tauRef^(aj(k) - 1);
        end
        n = numel(idx);
        R.K_se = sqrt((n-1)/n * sum((Kj - mean(Kj)).^2));
        R.alpha_se = sqrt((n-1)/n * sum((aj - mean(aj)).^2));
        R.D_ref_se = sqrt((n-1)/n * sum((Dj - mean(Dj)).^2));
    end

    if opts.verbose
        fprintf(['ddmAnomalousFit: K = %.4g +/- %.2g um^2/s^a, alpha = %.3f +/- %.3f, ' ...
                 'D(tau0 = %.3g s) = %.4g um^2/s, D(%.3g s) = %.4g um^2/s | %d bins %.2f-%.2f um^-1, lags <= %.3g s | ' ...
                 'QC: exp %.2f (expect %.2f), alpha_MSD %.2f, surface R^2 %.3f\n'], ...
                 R.K, R.K_se, R.alpha, R.alpha_se, R.tau0, R.D_tau0, R.tauRef, R.D_ref, R.nBins, R.qLo, R.qHi, ...
                 R.tmax, R.expFree, R.expExpected, R.alphaMSD, R.surfaceR2);
        if R.alphaAtLimit, fprintf('  WARNING: alpha at the limit of alphaLimits.\n'); end
    end
end


% ======================================================================
function G = decayDiagnosis(q, Y, phys, fixB, Bnoise, yEnd, dt0)
% Rough per-bin decay estimate from lag 1 relative to the late-lag plateau.
    idx = find(phys);
    idx = idx(1:min(6, numel(idx)));
    if fixB, fl = Bnoise; else, fl = 0; end
    frac = (Y(idx, 1) - fl) ./ max(yEnd(idx) - fl, realmin);
    frac = min(max(frac, 1e-3), 0.999);
    tau = -1 ./ log(1 - frac);                         % frames
    G = [q(idx), frac, tau, 1 ./ (tau * dt0 .* q(idx).^2)];
end


function nodes = blurNodes(Te, n)
    if Te <= 0
        nodes.u = 0; nodes.w = 1;
    else
        n = max(3, 2*floor(n/2) + 1);
        u = linspace(-Te, Te, n);
        w = 1 - abs(u) / Te;
        nodes.u = u; nodes.w = w / sum(w);
    end
end


function [F, F0] = blurredISF(qr, qw, tf, tau0, alpha, nodes)
% qr: nq x M (q/q0 samples), qw: nq x M weights, tf: 1 x nt. F: nq x nt, F0: nq x 1.
    if strcmp(nodes.model, 'bridge') && nodes.expFrac > 0
        [F, F0] = bridgeISF(qr, qw, tf, tau0, alpha, nodes);
        return
    end
    nq = size(qr, 1);
    F = zeros(nq, numel(tf));
    F0 = zeros(nq, 1);
    for m = 1:size(qr, 2)
        qq = qr(:, m).^2; wm = qw(:, m);
        for j = 1:numel(nodes.u)
            s = abs(tf + nodes.u(j)) / tau0;
            u = qq * (s.^alpha);                                   % q^2 K t^alpha
            u0 = qq * (abs(nodes.u(j)) / tau0)^alpha;
            if nodes.s2 > 0
                F = F + bsxfun(@times, nodes.w(j) * wm, exp(-u) ./ sqrt(1 + nodes.s2 * u));
                F0 = F0 + nodes.w(j) * wm .* exp(-u0) ./ sqrt(1 + nodes.s2 * u0);
            else
                F = F + bsxfun(@times, nodes.w(j) * wm, exp(-u));
                F0 = F0 + nodes.w(j) * wm .* exp(-u0);
            end
        end
    end
end


function [F, F0] = bridgeISF(qr, qw, tf, tau0, alpha, nodes)
% Exposure-averaged ISF when positions inside a frame follow the straight line
% between frame positions plus a Brownian bridge (DiffusionSimulationDense).
% Frame positions X_k are fBm: Var(X_a - X_b) = s^2 |a-b|^alpha (frame units).
    m = 7;
    uu = ((1:m) - 0.5) / m * nodes.expFrac;          % exposure sub-times (fraction of a frame)
    [U1, U2] = meshgrid(uu, uu); U1 = U1(:).'; U2 = U2(:).';   % 1 x P
    n = round(tf(:) / nodes.dt);                      % nt x 1 frame lags
    sf = @(d) abs(d).^alpha;
    % n >= 1: independent bridges. c = [-(1-u1), -u1, (1-u2), u2] at [0, 1, n, n+1]
    idx = {zeros(size(n)), ones(size(n)), n, n + 1};
    cc  = {-(1 - U1), -U1, (1 - U2), U2};
    G = zeros(numel(n), numel(U1));
    for i = 1:4
        for j = 1:4
            G = G - 0.5 * bsxfun(@times, cc{i} .* cc{j}, sf(idx{i} - idx{j}));
        end
    end
    G = G + (U1 .* (1 - U1) + U2 .* (1 - U2));
    G0 = abs(U2 - U1);                                % same frame: Brownian within the frame
    scl = (nodes.dt / tau0)^alpha;
    nq = size(qr, 1);
    F = zeros(nq, numel(n)); F0 = zeros(nq, 1);
    P = numel(U1);
    for k = 1:size(qr, 2)
        qq = qr(:, k).^2;
        E = reshape(exp(-bsxfun(@times, qq * scl, reshape(G, 1, numel(n), P))), nq, numel(n), P);
        F = F + bsxfun(@times, qw(:, k), mean(E, 3));
        F0 = F0 + qw(:, k) .* mean(exp(-qq * scl * G0), 2);
    end
end


function G = perQ(qr, qw, tf, Y, Bnoise, fixB, nodes, tau0, alpha)
    [F, F0] = blurredISF(qr, qw, tf, tau0, alpha, nodes);
    b = bsxfun(@minus, F0, F);
    if fixB
        Yb = Y - Bnoise;
        A = sum(b .* Yb, 2) ./ max(sum(b.^2, 2), realmin);
        A = max(A, 0);
        Bq = Bnoise * ones(size(A));
    else
        mb = mean(b, 2); my = mean(Y, 2);
        A = sum(bsxfun(@minus, b, mb) .* bsxfun(@minus, Y, my), 2) ./ ...
            max(sum(bsxfun(@minus, b, mb).^2, 2), realmin);
        A = max(A, 0);
        Bq = my - A .* mb;
    end
    res = Y - bsxfun(@times, A, b) - Bq;
    G.A = A; G.B = Bq; G.F0 = F0;
    G.sse = sum(res.^2, 2);
    G.r2 = 1 - G.sse ./ max(sum(bsxfun(@minus, Y, mean(Y, 2)).^2, 2), realmin);
    G.res = res;
end


function c = surfaceCost(p, qr, qw, tf, Y, scale, Bnoise, fixB, nodes, toAlpha)
    G = perQ(qr, qw, tf, Y, Bnoise, fixB, nodes, exp(p(1)), toAlpha(p(2)));
    c = sum(G.sse ./ scale.^2);
end


function res = surfaceResiduals(p, qr, qw, tf, Y, Bnoise, fixB, nodes, toAlpha)
    G = perQ(qr, qw, tf, Y, Bnoise, fixB, nodes, exp(p(1)), toAlpha(p(2)));
    res = G.res;
end


function R = emptyResult()
    R = struct('success', false, 'K', NaN, 'alpha', NaN, 'K_se', NaN, 'alpha_se', NaN, ...
        'tau0', NaN, 'q0', NaN, 'sel', [], 'qUsed', [], 'nBins', 0, 'qLo', NaN, 'qHi', NaN, ...
        'q', [], 'A', [], 'B', [], 'r2', [], 'contrast', [], 'tau_q', [], 'cost', NaN, ...
        'surfaceR2', NaN, 'alphaAtLimit', false, 'D_tau0', NaN, 'D_frame', NaN, 'tauRef', NaN, 'D_ref', NaN, 'D_ref_se', NaN, 'expFree', NaN, 'expExpected', NaN, ...
        'r2Pow', NaN, 'tauFree', [], 'msd_t', [], 'msd', [], 'alphaMSD', NaN, 'KMSD', NaN, ...
        'tFit', [], 'tmax', NaN, 'qPhys', [NaN NaN], 'qCutoff', NaN, 'noiseFloor', NaN, ...
        'fixedNoiseFloor', false, 'nPrescreen', 0, 'selectionLevel', NaN, 'diagnosis', [], 'opts', []);
end


function [qMean, Qs, Ws, binIdx] = ddmBinQDistributionCore(frameSize, pxSize_nm, numBins, hann, M)
%DDMBINQDISTRIBUTIONCORE Wave-vector content of every radial bin of MPDDMMovie.
%
%   [qMean, Qs, Ws] = ddmBinQDistributionCore([H W], pxSize_nm, NumBins, hann, M)
%
%   Reproduces the q grid of MPDDMMovie.Get3DGrid and the binning of
%   AverageRadialy3D (edges = linspace(min q, max q, NumBins+1)).
%
%   hann (default FALSE) adds the spectral leakage of a FRAME-WIDE 2D Hann
%   window (|W(k)|^2 weights 2/3 at 0 and 1/6 at +/-1 grid step, per axis).
%   CalculateDelta2 no longer applies such a window -- it apodises the cell
%   outline instead, which is local and does not broaden the q bins -- so this
%   must stay false. Setting it true without a frame-wide window makes the fit
%   expect more decay stretching than exists and biases alpha HIGH.
%
%   qMean : NumBins x 1  mean |q| of the pixels in each bin [um^-1]
%           (the class labels bins with their RIGHT edge instead)
%   Qs    : NumBins x M  representative |q| values (weighted quantiles of the
%           window-smeared q distribution in the bin)
%   Ws    : NumBins x M  weights (rows sum to 1)
%   binIdx: H x W bin index of every pixel of the (fftshifted) DDM image (0 = unused)
%
%   NumBins <= 0 or empty: FINE binning, one ring per grid step of the longest
%   image side (dq = 2*pi/(px*max(H,W)); bin k holds |q| in [(k-1/2), (k+1/2)]*dq).
%   Use this when rebinning the full DDM cube (ddmCache.DDM): it gives many more
%   bins at low q, where fast particles still show dynamics.
%
%   Pass Qs / Ws to ddmAnomalousFitCore (opts.qSamples / opts.qWeights): the model
%   then averages exp(-q^2 K t^alpha) over the q values that really contribute
%   to each bin, instead of assuming one q per bin. With 150 bins on 224 x 512
%   frames the bins are ~0.36 um^-1 wide, i.e. +/-35% in q^2 at q = 1 um^-1,
%   which otherwise shows up as an apparent alpha < 1.

    if nargin < 4 || isempty(hann), hann = false; end
    if nargin < 5 || isempty(M), M = 9; end
    px = pxSize_nm * 1e-3;
    ax = cell(1, 2);
    for i = 1:2
        s = frameSize(i);
        if rem(s, 2) == 0
            ax{i} = 2*pi*(-round(s/2):1:round(s/2)-1) ./ (px*s);
        else
            ax{i} = 2*pi*(-round(s/2)+1:1:round(s/2)-1) ./ (px*s);
        end
    end
    [QX, QY] = meshgrid(ax{2}, ax{1});
    Q = sqrt(QX.^2 + QY.^2);
    valid = Q > 0;
    b = zeros(size(Q));
    if isempty(numBins) || numBins <= 0
        dqf = 2*pi / (px * max(frameSize(1:2)));
        b(valid) = max(round(Q(valid) / dqf), 1);
        numBins = max(b(:));
        centres = (1:numBins).' * dqf;
    else
        edges = linspace(min(Q(valid)), max(Q(valid)), numBins + 1);
        bw = edges(2) - edges(1);
        b(valid) = min(max(floor((Q(valid) - edges(1)) / bw) + 1, 1), numBins);
        centres = (edges(1:end-1) + edges(2:end)).' / 2;
    end
    binIdx = b;

    dqx = 2*pi / (px * frameSize(2));
    dqy = 2*pi / (px * frameSize(1));
    if hann
        offs = [-1 0 1]; wo = [1/6 2/3 1/6];
    else
        offs = 0; wo = 1;
    end

    qMean = nan(numBins, 1);
    Qs = nan(numBins, M); Ws = ones(numBins, M) / M;
    lev = ((1:M) - 0.5) / M;
    for k = 1:numBins
        m = b == k;
        if ~any(m(:)), continue; end
        qx = QX(m); qy = QY(m);
        qMean(k) = mean(Q(m));
        vals = []; wts = [];
        for ix = 1:numel(offs)
            for iy = 1:numel(offs)
                vals = [vals; hypot(qx + offs(ix)*dqx, qy + offs(iy)*dqy)]; %#ok<AGROW>
                wts  = [wts; repmat(wo(ix)*wo(iy), numel(qx), 1)];      %#ok<AGROW>
            end
        end
        [vals, o] = sort(vals); wts = wts(o);
        cw = cumsum(wts) / sum(wts);
        for j = 1:M
            Qs(k, j) = vals(find(cw >= lev(j), 1, 'first'));
        end
    end
    % empty bins: fall back to the bin centre
    empty = isnan(qMean);
    qMean(empty) = centres(empty);
    Qs(empty, :) = repmat(qMean(empty), 1, M);
end


function [Dm, t] = ddmRadialAverageCore(cube, binIdx, frameTime)
%DDMRADIALAVERAGECORE Radial average of the full DDM cube.
%   cube   : Ny x Nx x nT, fftshifted, layer k+1 = lag k frames (obj.ddmCache.DDM)
%   binIdx : Ny x Nx bin index per pixel (0 = unused), from ddmBinQDistributionCore
%   Dm     : nBins x (nT-1), lags 1 .. nT-1;  t = (1:nT-1) * frameTime
    [ny, nx, nT] = size(cube);
    use = binIdx(:) > 0;
    idx = binIdx(use);
    nB = max(idx);
    cnt = accumarray(idx, 1, [nB 1]);
    M = sparse(idx, 1:numel(idx), 1, nB, numel(idx));
    Dm = nan(nB, nT - 1);
    chunk = 50;
    for L0 = 1:chunk:nT-1
        L1 = min(L0 + chunk - 1, nT - 1);
        blk = reshape(double(cube(:, :, L0+1:L1+1)), ny*nx, []);
        Dm(:, L0:L1) = (M * blk(use, :)) ./ cnt;
    end
    Dm(cnt == 0, :) = NaN;
    t = (1:nT-1) * frameTime;
end

% ==========================================================================
%  MASK HELPERS for CalculateDelta2 (no Image Processing Toolbox required)
% ==========================================================================

function m = ddmErodeMask4(m, n)
%DDMERODEMASK4 n-fold 4-connected erosion; outside the frame counts as background.
    for k = 1:n
        p = false(size(m) + 2);
        p(2:end-1, 2:end-1) = m;
        m = p(2:end-1, 2:end-1) & p(1:end-2, 2:end-1) & p(3:end, 2:end-1) & ...
            p(2:end-1, 1:end-2) & p(2:end-1, 3:end);
    end
end

function d = ddmMaskDist(mask, w)
%DDMMASKDIST City-block distance to the nearest background pixel, capped at w+1.
%   Background = 0, outermost ring of the mask = 1, and so on. Built by repeated
%   erosion so that no toolbox is needed; w is small (a few px), so this is cheap.
    d = single(mask);
    m = mask;
    for k = 1:w
        m = ddmErodeMask4(m, 1);
        d = d + single(m);
    end
end

function a = ddmMaskTaper(mask, w)
%DDMMASKTAPER Raised-cosine apodisation of the mask edge.
%   a = 0 outside the mask, rises as 0.5 - 0.5*cos(pi*d/w) over the outermost
%   w pixels, and is 1 in the interior. This apodises the aperture that really
%   exists on segmented data (the cell outline), unlike a frame-wide window.
    if w <= 0
        a = single(mask);
        return
    end
    d = min(ddmMaskDist(mask, w), single(w));
    a = 0.5 - 0.5*cos(pi * d / single(w));
    a(~mask) = 0;
    a = single(a);
end
