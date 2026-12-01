classdef DDMExperiment < handle
    %DDMEXPERIMENT Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        path
        ext
        DDMMovies
        info
        cal2D
    end
    
    methods
        function obj = DDMExperiment(folder2Data,cal2D,info,infoChannel)
            obj.path = folder2Data.path;
            obj.ext  = folder2Data.ext;
            obj.info = info;
            if ~isempty(infoChannel)
                obj.info = cell2struct([struct2cell(info); struct2cell(infoChannel)], ...
                         [fieldnames(info); fieldnames(infoChannel)], 1);
            end
            obj.cal2D = cal2D;
        end
       
        function set.path(obj, path)
            assert(ischar(path), 'Path should be given as a string');
            assert(isfolder(path), 'The path given is not a folder, ZCalibration expect a folder. In the folder it is expected to find separate folder for each zCalMovie.')
            
            folderContent = dir(path);
            %Get how many folder are in the main folder
            idx = sum(cellfun(@sum,{folderContent.isdir}));
            %Matlab always store ., .. as folder for relative path so we
            %want to find more than 2 folder in folderContent.
            assert(sum(idx)>2, 'No folder was found in the path given. Expected to find separate folder for each zCalMovie.');
            
            obj.path = path;
            
        end

        function set.cal2D(obj,cal2D)
            if isempty(cal2D)
                obj.cal2D = [];
            elseif isstruct(cal2D)
                obj.cal2D = cal2D;
            else
                assert(ischar(cal2D), 'Path should be given as a string');
                assert(isfolder(cal2D), 'The path given is not a folder, ZCalibration expect a folder. In the folder it is expected to find separate folder for each zCalMovie.')

                [file2Analyze] = Core.Movie.getFileInPath(cal2D,'2DCal.mat');

                if strcmp(obj.info.Dimension, '2D')
                    obj.info.runCal = false;
                end

                if isempty(file2Analyze)
                    if strcmp(obj.info.Dimension, '2D')
                        obj.info.runCal = true;
                        obj.cal2D = cal2D;
                    else
                        error('No 2D calibration file found in the given folder');
                    end
                else
                    if strcmp(obj.info.Dimension, '2D')
                        obj.cal2D = cal2D;
                    else
                        fileName = [file2Analyze.folder filesep file2Analyze.name];
                        cal = load(fileName);
                        field = fieldnames(cal);
                        cal = cal.(field{1});
                        assert(and(isstruct(cal), and(isfield(cal,'camConfig'),isfield(cal,'file'))),...
                            '2D calibration is supposed to be a struct with 4 fields');
                        obj.cal2D = cal;
                    end

                end
            end
        end

        %  =====================================================================
%  REPLACES  retrieveDDMMovies  IN  DDMExperiment.m
%  Paste over the whole existing method.
%  =====================================================================

         function retrieveDDMMovies(obj, q) %#ok<INUSD>
        %RETRIEVEDDMMOVIES Run DDM on every movie and collect K and alpha.
        %
        %   Whole-field pipeline per movie:
        %       getFullFrames -> mainDDM('NumBins', NumBins) -> fitDDMAnomalous
        %
        %   fitDDMAnomalous fits D(q,dt) = A(q)[F(q,0) - F(q,dt)] + B(q) with the
        %   exposure-averaged fBm ISF exp(-q^2 K t^alpha): K [um^2/s^alpha] and
        %   alpha are global, the q range is chosen from the optics and the data.
        %   Needs ddmAnomalousFit.m and ddmBinQDistribution.m on the path.
        %
        %   Output table columns
        %     K, K_se           generalized diffusion coefficient (= D at t = 1 s), jackknife SE
        %     alpha, alpha_se   anomalous exponent, jackknife SE
        %     D_tau0, tau0      apparent D = MSD/(4t) at the decay time tau0 of the
        %                       central q bin. Measured inside the lag window, so much
        %                       less sensitive to alpha errors than K: compare this first.
        %     D_frame           apparent D at one frame
        %     alpha_MSD         QC: alpha from the MSD route (Edera 2017); should agree
        %     Gamma exponent    QC: free slope of log(1/tau_q) vs log q ...
        %     Expected exponent ... which should equal 2/alpha
        %     Surface R2, q bins used, qLo, qHi, Lag window
        %     Viscosity         Stokes-Einstein from K; only meaningful if alpha ~ 1
        %
        %   Optional obj/movie ddmParam fields: NumBins [150] plus the fields listed
        %   in fitDDMAnomalous (NA, Lambda, Exposure, MaxLagFrac, ...).
 
            fieldsN = fieldnames(obj.DDMMovies);
            nfields = numel(fieldsN);
 
            Cell = {};
            [K, K_se, AnExp, AnExp_se, D_tau0, Tau0, D_frame, AlphaMSD, Viscosity, ...
             ExpFree, ExpExpected, SurfR2, NBins, QLo, QHi, LagWindow] = deal([]);
            nFail = 0;
 
            for i = 1:nfields
                try
                    disp(['Retrieving data from DDM file ' num2str(i) ' / ' num2str(nfields) ' ...']);
                    currentTrackMov = obj.DDMMovies.(fieldsN{i});
                    numBins = currentTrackMov.ddmParamOr('NumBins', 150);
 
                    if strcmp(currentTrackMov.info.ddmParam.Scanning, 'off')
                        % ---------------- whole field of view
                        currentTrackMov.getFullFrames;
                        currentTrackMov.mainDDM('NumBins', numBins);
                        currentTrackMov.fitDDMAnomalous;
                        disp(['DDM analysis completed for file ' num2str(i) ' / ' num2str(nfields) ' ...']);
 
                    elseif strcmp(currentTrackMov.info.ddmParam.Scanning, 'on')
                        % ---------------- per-ROI scanning map (not validated for fBm;
                        %                  small ROIs have too few usable q bins)
                        PxIdx = currentTrackMov.getROI;
                        currentTrackMov.getFullFrames;
                        H   = currentTrackMov.calibrated{1,1}.Height;
                        W   = currentTrackMov.calibrated{1,1}.Width;
                        nPl = currentTrackMov.calibrated{1,1}.nPlanes;
                        ViscosityMap = cell(nPl, 1); DiffusionMap = ViscosityMap; AnExpMap = ViscosityMap;
                        for z = 1:nPl
                            ViscosityMap{z,1} = nan(H, W);
                            DiffusionMap{z,1} = nan(H, W);
                            AnExpMap{z,1}     = nan(H, W);
                        end
                        ValidFracMap = nan(H, W);
                        FitErrMap    = nan(H, W);
                        ExpFreeMap   = nan(H, W);
                        NBinsMap     = nan(H, W);
                        nPx = numel(PxIdx); k = 0; nBadROI = 0; nBadFit = 0;
                        for CurrentPx = PxIdx'
                            k = k + 1;
                            currentTrackMov.getFrameParts(CurrentPx);
                            ValidFracMap(CurrentPx) = currentTrackMov.ROIValidFrac;
                            if ~currentTrackMov.ROIisValid
                                nBadROI = nBadROI + 1;
                                continue
                            end
                            currentTrackMov.ddmCache = [];
                            currentTrackMov.mainDDM('NumBins', 30, 'Px', k, 'MaxPx', nPx);
                            currentTrackMov.fitDDMAnomalous('Save', false, 'Verbose', false);
                            for j = 1:size(currentTrackMov.MSDResults, 2)
                                ViscosityMap{j,1}(CurrentPx) = currentTrackMov.MSDResults{1,j}.n;
                                AnExpMap{j,1}(CurrentPx)     = currentTrackMov.MSDResults{1,j}.alpha;
                                DiffusionMap{j,1}(CurrentPx) = currentTrackMov.MSDResults{1,j}.Diff;
                            end
                            FitErrMap(CurrentPx)  = currentTrackMov.FitResults{1,1}.MSDstddev;
                            ExpFreeMap(CurrentPx) = currentTrackMov.FitResults{1,1}.expFree;
                            NBinsMap(CurrentPx)   = currentTrackMov.FitResults{1,1}.nUsedBins;
                            if ~isfinite(currentTrackMov.MSDResults{1,1}.Diff)
                                nBadFit = nBadFit + 1;
                            end
                        end
                        % movie-level summary from the map (average K, then convert)
                        Kbar = mean(DiffusionMap{1,1}(:), 'omitnan');
                        kB   = 1.380649e-23;
                        Rm   = currentTrackMov.info.ddmParam.ParticleSize/2 * 1e-9;
                        Tk   = currentTrackMov.info.ddmParam.Temp;
                        M0 = currentTrackMov.emptyMSDResult();
                        M0.Diff    = Kbar;
                        M0.alpha   = mean(AnExpMap{1,1}(:), 'omitnan');
                        M0.n       = kB*Tk / (6*pi*Rm * Kbar*1e-12) * 1e3;
                        M0.expFree = mean(ExpFreeMap(:), 'omitnan');
                        M0.expExpected = 2 / M0.alpha;
                        M0.nBins   = mean(NBinsMap(:), 'omitnan');
                        currentTrackMov.MSDResults{1,1} = M0;
                        nFitted = nnz(isfinite(DiffusionMap{1,1}));
                        fprintf(['  scanning: %d ROI, %d rejected (edge/background), ' ...
                                 '%d fitted, %d failed\n'], nPx, nBadROI, nFitted, nBadFit);
                        if nFitted < 0.3*nPx
                            warning('DDMExperiment:sparseMap', ...
                                'Only %d of %d ROI produced a fit. Use larger ROIs.', nFitted, nPx);
                        end
                        base = append(currentTrackMov.calibrated{1,1}.mainPath, filesep);
                        save(append(base,'ViscosityMap.mat'), 'ViscosityMap');
                        save(append(base,'AnExpMap.mat'),     'AnExpMap');
                        save(append(base,'DiffusionMap.mat'), 'DiffusionMap');
                        save(append(base,'ValidFracMap.mat'), 'ValidFracMap');
                        save(append(base,'FitErrMap.mat'),    'FitErrMap');
                        save(append(base,'ExpFreeMap.mat'),   'ExpFreeMap');
                        save(append(base,'NBinsMap.mat'),     'NBinsMap');
                        disp(['DDM analysis completed for file ' num2str(i) ' / ' num2str(nfields) ' ...']);
                    end
 
                    % ---------------- collect (plane 1)
                    M = currentTrackMov.MSDResults{1,1};
                    Cell{end+1, 1} = currentTrackMov.raw.movInfo.Path; %#ok<AGROW>
                    K           = [K;           M.Diff];        %#ok<AGROW>
                    K_se        = [K_se;        M.K_se];        %#ok<AGROW>
                    AnExp       = [AnExp;       M.alpha];       %#ok<AGROW>
                    AnExp_se    = [AnExp_se;    M.alpha_se];    %#ok<AGROW>
                    D_tau0      = [D_tau0;      M.D_tau0];      %#ok<AGROW>
                    Tau0        = [Tau0;        M.tau0];        %#ok<AGROW>
                    D_frame     = [D_frame;     M.D_frame];     %#ok<AGROW>
                    AlphaMSD    = [AlphaMSD;    M.alphaMSD];    %#ok<AGROW>
                    Viscosity   = [Viscosity;   M.n];           %#ok<AGROW>
                    ExpFree     = [ExpFree;     M.expFree];     %#ok<AGROW>
                    ExpExpected = [ExpExpected; M.expExpected]; %#ok<AGROW>
                    SurfR2      = [SurfR2;      M.r2Pow];       %#ok<AGROW>
                    NBins       = [NBins;       M.nBins];       %#ok<AGROW>
                    QLo         = [QLo;         M.qLo];         %#ok<AGROW>
                    QHi         = [QHi;         M.qHi];         %#ok<AGROW>
                    LagWindow   = [LagWindow;   M.cap];         %#ok<AGROW>
 
                catch ME
                    nFail = nFail + 1;
                    disp(append('Failed DDM movie ', num2str(i), ' / ', ...
                                num2str(nfields), ' : ', ME.message));
                    disp(append('    at ', ME.stack(1).name, ' line ', ...
                                num2str(ME.stack(1).line)));
                end
            end
 
            DDMResults = table(Cell, K, K_se, AnExp, AnExp_se, D_tau0, Tau0, D_frame, ...
                               AlphaMSD, Viscosity, ExpFree, ExpExpected, SurfR2, NBins, ...
                               QLo, QHi, LagWindow, ...
                'VariableNames', {'Sample', 'K (µm^2/s^alpha)', 'K SE', 'Anom. exp', ...
                                  'Anom. exp SE', 'D at tau0 (µm^2/s)', 'tau0 (s)', ...
                                  'D at 1 frame (µm^2/s)', 'Anom. exp (MSD route)', ...
                                  'Viscosity (cP, alpha~1 only)', 'Gamma exponent', ...
                                  'Expected exponent (2/alpha)', 'Surface R2', 'q bins used', ...
                                  'qLo (µm^-1)', 'qHi (µm^-1)', 'Lag window'});
            Filename = append(obj.path, filesep, 'DDMResults.mat');
            save(Filename, 'DDMResults')
 
            % ---------------- summary
            ok = isfinite(K) & isfinite(AnExp);
            fprintf('\n=== retrieveDDMMovies: %d movies, %d failed, %d without a fit ===\n', ...
                    nfields, nFail, nnz(~ok));
            if any(ok)
                fprintf('alpha      : median %.3f, range %.3f - %.3f\n', ...
                        median(AnExp(ok)), min(AnExp(ok)), max(AnExp(ok)));
                fprintf('K          : median %.4g um^2/s^alpha, range %.4g - %.4g\n', ...
                        median(K(ok)), min(K(ok)), max(K(ok)));
                fprintf('D at tau0  : median %.4g um^2/s, range %.4g - %.4g\n', ...
                        median(D_tau0(ok)), min(D_tau0(ok)), max(D_tau0(ok)));
 
                % QC 1: q-scaling consistent with the fitted alpha
                dExp = abs(ExpFree(ok) - ExpExpected(ok));
                fprintf('Gamma exponent - 2/alpha : median |diff| %.2f (want < 0.15)\n', median(dExp, 'omitnan'));
                if median(dExp, 'omitnan') > 0.15
                    warning('DDMExperiment:badExponent', ...
                        ['Free Gamma(q) exponent differs from 2/alpha by %.2f (median). The ' ...
                         'fBm model does not describe the q-dependence: check the q range, ' ...
                         'NumBins and the lag window before using these values.'], ...
                         median(dExp, 'omitnan'));
                end
                % QC 2: independent MSD-route alpha
                dA = abs(AlphaMSD(ok) - AnExp(ok));
                fprintf('alpha - alpha(MSD route) : median |diff| %.2f (want < 0.1)\n', median(dA, 'omitnan'));
                if median(dA, 'omitnan') > 0.1
                    warning('DDMExperiment:alphaMismatch', ...
                        ['Surface-fit alpha and MSD-route alpha differ by %.2f (median). ' ...
                         'Treat alpha with caution (short movies, few q bins or motion blur).'], ...
                         median(dA, 'omitnan'));
                end
                % QC 3: alpha precision
                fprintf('alpha SE   : median %.3f (jackknife; tends to underestimate)\n', ...
                        median(AnExp_se(ok), 'omitnan'));
            end
            fprintf('saved -> %s\n', Filename);
        end
    end
end

