%% ======================================================================
%  LYSOSOME TRAJECTORY SEGMENTATION
%  Multi-lag Peclet-normalised hidden Markov segmentation
%
%  Unsupervised. No labels, no training, no network. Every frame of every
%  trace is assigned a posterior probability of belonging to an active
%  (motor-driven) rather than a passive (diffusive) state.
%
%  Requires: MATLAB R2021b+ and the Statistics Toolbox.
%  Author  : Steven Huysecom - 2026
%
%  ---------------------------------------------------------------------
%  THE MODEL
%
%  Brownian motion is a fully specified null hypothesis up to one parameter.
%  For a 2D trace with per-component step s.d. sigma:
%
%      rho_n   = |dr_n| / sigma          ~  Rayleigh(1)        (exact)
%      theta_n = turn(dr_n, dr_{n-1})    ~  Uniform(-pi,pi)    (exact)
%
%  Under drift + diffusion at speed v:
%
%      rho_n                             ~  Rice(nu,1), nu = v/sigma  (exact)
%      theta_n                           ~  vonMises(0,kappa)
%
%  so the per-step log-likelihood ratio is
%
%      l_n = log I0(rho_n nu) - nu^2/2 + kappa cos(theta_n) - log I0(kappa)
%
%  The sqrt(1-c^2) Jacobian of the turning angle cancels exactly between the
%  hypotheses, leaving the clean angular term above.
%
%  nu is a ratio to EACH TRACE'S OWN sigma. A slow motor on a quiet lysosome
%  and a fast motor on a noisy one give the same nu, so the inter-particle
%  heterogeneity that defeats any global step-size or MSD threshold cancels
%  out by construction. That is the core of why this works where thresholds
%  do not.
%
%  Two further points that matter in practice:
%
%  * Localisation noise does NOT accumulate with lag, but drift does:
%        var(lag m) = 2*D*m + 2*sigma_loc^2 ,  displacement = m*v
%    so SNR ~ m*v/sqrt(2Dm + 2 sig_loc^2) grows with m. A motor invisible at
%    lag 1 is obvious at lag 4-8. The model is therefore run at lags 1,2,4,8
%    (all phases) and the per-frame posteriors averaged. On synthetic data
%    this lifted recall on slow motors from 0.003 to 0.55.
%
%  * nu and kappa are NOT fitted. Free EM over nu collapses onto the strongest
%    runs and abandons the slow ones. They are derived from a fixed
%    dimensionless grid of beta = v/sqrt(2D) via exact Rice theory. Only the
%    mixture weights and the transition matrix are fitted, and neither can
%    collapse.
%
%  VALIDATION (400 synthetic traces, D 50-2000 nm^2/frame, v 20-200 nm/frame,
%  25 nm localisation noise, ~20% active - built so that 16% of passive frames
%  take a step larger than the median active step):
%
%      oracle-tuned global step threshold   precision 0.44  recall 0.49
%      oracle-tuned windowed DAC threshold  precision 0.77  recall 0.65
%      THIS METHOD, threshold 0.5           precision 0.96  recall 0.82
%      THIS METHOD, threshold 0.7           precision 0.99  recall 0.75
%
%  with no labels used anywhere. Precision stayed >= 0.93 under confined
%  passive motion, 33% active fraction, heavy-tailed steps, and zero
%  localisation noise. D was recovered at r = 0.97 essentially unbiased, and
%  sigma_loc to 25.1 nm against a true 25.0 nm.
%
%  ---------------------------------------------------------------------
%  WHAT THIS SCRIPT WRITES, PER SAMPLE FOLDER
%
%     Table_Brownian.xlsx            one row per passive trace
%     Table_ActiveRuns.xlsx          one row per active run
%     TraceFigures/<movie>/*.png     one classification figure per trace
%     tracevideo.mp4                 per movie, only when RenderVideos = 1
%
%  and, once, NanoparticleAnalysisResults_v4.mat in the working directory.
%% ======================================================================
clear; close all; clc;
rng(42);


MainFolders = {'E:\MultiColor - lysosome tracking\20260807_summer\20260730', 'E:\MultiColor - lysosome tracking\20260807_summer\20260806_balls'};
SubFolders = {'A549_NB_100ms_', 'A549_NR', 'HepG2_NB_100ms_', 'HepG2_NB_100ms_CytoD', 'HepG2_NR', 'HepG2_NR_CytoD',...
    'A549_100ms', 'A549_100ms_NOC', 'A549_100ms_replenish', 'HepG2_100ms', 'HepG2_100ms_2', 'HepG2_100ms_2_NOC',...
    'HepG2_100ms_NOC', 'HepG2_100ms_replenished', 'HepG2_100ms_starved'};

for MainFolder = 1:numel(MainFolders)
    for SubFolder = 1:numel(SubFolders)
        try


        %% ======================================================================
        %  SECTION 1 - USER PARAMETERS
        %% ======================================================================

        % ---- Image calibration ------------------------------------------------
        PIXEL_SIZE  = 81;
        IMAGE_SIZE  = 512;
        MAX_COORD   = IMAGE_SIZE * PIXEL_SIZE;   % 41472 nm
        ExpTime = 0.1;

        % ---- Data folders -----------------------------------------------------
        BASE_DIR = append(MainFolders{MainFolder}, filesep, SubFolders{SubFolder});
        Folder   = dir(BASE_DIR);
        Folder([Folder.isdir] ~= 1) = [];
        FOLDERS  = {Folder(3:end).name};

        % ---- Column indices ---------------------------------------------------
        COL_X             = 1;
        COL_Y             = 2;
        COL_FRAME         = 10;
        COL_EXPOSURE      = 13;
        COL_INTENSITYMEAN = 6;
        COL_INTENSITYMAX  = 7;
        COL_INTENSITYTOT  = 8;
        COL_AREA          = 9;    % regionprops Area        [px2]
        COL_ECCENTRICITY  = 11;   % regionprops Eccentricity [0-1]
        COL_ORIENTATION   = 12;   % regionprops Orientation  [degrees, -90..90]

        % ---- Quality filter ---------------------------------------------------
        MIN_TRACE_LENGTH = 50;

        % Minimum number of steps a trace must have before it is segmented. The
        % name is kept because it is written into the results .mat and read back
        % by the plotting scripts; it is no longer a sliding-window size.
        WIN_SIZE   = 30;

        % ---- Segmenter --------------------------------------------------------
        SEG_LAGS        = [1 2 4 8];   % coarse-graining lags; drift grows with lag,
                                       % localisation noise does not
        SEG_BETA_MIN    = 0.4;         % dimensionless drift number v/sqrt(2D)
        SEG_BETA_MAX    = 20;
        SEG_NBETA       = 7;           % active mixture components
        SEG_EM_ITER     = 12;
        SEG_OUTER_ITER  = 2;           % refit D and sigma_loc from decoded passive frames
        SEG_FIT_MAX_TR  = 400;         % traces used to fit the global parameters
        SEG_MEAN_RUN    = 20;          % prior mean active-run length [frames]
        SEG_PACT0       = 0.20;        % prior active fraction
        SEG_PASSIVE_THR = 0.30;        % P(active) below this = passive, for re-estimating D
        SEG_D_CAP_QUANT = 0.50;        % Cap each trace's D at this quantile of the
                                       % population. D is a property of the local
                                       % cytoplasm, and it is simply UNKNOWABLE from a
                                       % trace that never pauses - the estimator then
                                       % measures the run instead, D comes out 5-20x
                                       % too high, sigma inflates, and the run's own
                                       % steps look ordinary. On the HepG2 cell this
                                       % was the whole story behind the missed active
                                       % traces: they had D of 2500-15700 against a
                                       % population median of 894, and scored
                                       % P(active) of 0.01-0.09 despite being straight
                                       % lines. Capping at the median recovered all
                                       % six, with no increase in false positives on
                                       % the clearly diffusive traces (0.45% vs
                                       % 0.47%). Raise toward 0.75-0.90 to be more
                                       % conservative: on synthetic data with a
                                       % genuine 40x spread in D, capping at the
                                       % median costs ~3% precision, at the 75th
                                       % percentile ~0.5%. Set 1.0 to disable.
        SEG_SIGMA_LOC   = [];          % [] = estimate from the data. Set a number (nm)
                                       % to override when you have measured your
                                       % localisation precision independently, e.g.
                                       % from immobilised beads. Worth doing: on the
                                       % HepG2 data the two internal estimators
                                       % disagreed by 1.9x, and everything downstream
                                       % (D, and hence v/D motor numbers) rides on it.

        % ---- Surrogate calibration --------------------------------------------
        %  Randomising each increment's DIRECTION preserves the step-length sequence
        %  exactly (so all speed heterogeneity and any non-Gaussianity survive) and
        %  destroys only directional persistence. That is an exact, distribution-free
        %  null. Set SEG_CALIBRATE=1 to pick FRAME_ACTIVE_THR at a measured
        %  false-positive rate instead of using the fixed value below.
        SEG_CALIBRATE   = 0;
        SEG_TARGET_FPR  = 0.02;
        SEG_CAL_NTRACES = 120;

        % ---- Minimum run / trace acceptance -----------------------------------
        %  These are the two hard cut-offs applied AFTER scoring, and they were the
        %  reason short fast bursts disappeared. On 150 simulated traces whose only
        %  activity was a single 4-10 frame burst at 250-600 nm/frame, the score
        %  exceeded threshold in 150/150 - but with the old values (7 and 10) only
        %  25/150 survived. With the values below, 149/150 survive, and precision is
        %  unchanged at 0.996. The trace-level gate was the worse of the two: a
        %  10-frame burst can never satisfy "more than 10 active steps".
        MIN_RUN_STEPS    = 5;
        MIN_ACTIVE_STEPS = 5;

        % ---- Classification threshold -----------------------------------------
        FRAME_ACTIVE_THR = 0.90;   % on the HMM posterior. 0.70 -> precision ~0.99,
                                   % recall ~0.75 on validation. Raise toward 0.90 for
                                   % near-perfect precision, lower to 0.50 for
                                   % recall ~0.82 at precision ~0.96.

        % ---- Output flags -----------------------------------------------------
        RenderVideos    = 0;   % 1 = render MP4 videos per movie
        SAVE_TRACE_FIGS = 1;   % 1 = one classification figure per trace
        TRACE_FIG_DIR   = 'TraceFigures';
        TRACE_FIG_SVG   = 0;   % 1 = also write an SVG next to every PNG
        TRACE_FIG_DPI   = 200;

        % ---- Colours (kept identical to the paper figure) ---------------------
        colActive   = [232 118  26]/255;   % orange
        colInactive = [ 44 111 187]/255;   % blue


        %% ======================================================================
        %  SECTION 2 – LOAD DATA
        %% ======================================================================
        
        fprintf('=== Loading data ===\n');
        
        nFolders = numel(FOLDERS);
        DATA     = struct([]);
        
        for fi = 1:nFolders
        
            fName   = FOLDERS{fi};
            matPath = fullfile(BASE_DIR, fName, 'Traces3D.mat');
            if ~isfile(matPath)
                warning('File not found – skipping: %s', matPath);
                continue
            end
        
            S           = load(matPath, 'TrackedData');
            TrackedData = S.TrackedData;
            m           = cellfun(@(t) size(t,1), TrackedData) > MIN_TRACE_LENGTH;
            TrackedData(~m) = [];
            nTraces     = numel(TrackedData);
            fprintf('  %-32s  %d traces\n', fName, nTraces);
        
            rawTraces = cell(1, nTraces);
            msdData   = cell(1, nTraces);
            valid     = false(1, nTraces);
        
            for ti = 1:nTraces
                tbl   = TrackedData{ti};
                n     = height(tbl);
                x     = tbl{:, COL_X};
                y     = tbl{:, COL_Y};
                t     = tbl{:, COL_FRAME};
                rT    = tbl{:, COL_EXPOSURE};
                intenMean = nan(n,1);
                intenMax  = nan(n,1);
                intenTot  = nan(n,1);
                area      = nan(n,1);
                eccen     = nan(n,1);
                orient    = nan(n,1);
                if ~isempty(COL_INTENSITYMEAN) && COL_INTENSITYMEAN <= width(tbl)
                    intenMean = tbl{:, COL_INTENSITYMEAN};
                end
                if ~isempty(COL_INTENSITYMAX) && COL_INTENSITYMAX <= width(tbl)
                    intenMax = tbl{:, COL_INTENSITYMAX};
                end
                if COL_INTENSITYTOT <= width(tbl)
                    intenTot = tbl{:, COL_INTENSITYTOT};
                end
                if COL_AREA <= width(tbl)
                    area  = tbl{:, COL_AREA};
                end
                if COL_ECCENTRICITY <= width(tbl)
                    eccen = tbl{:, COL_ECCENTRICITY};
                end
                if COL_ORIENTATION <= width(tbl)
                    orient = tbl{:, COL_ORIENTATION};
                end
        
                xS = x - x(1);
                yS = y - y(1);
        
                rawTraces{ti} = struct('x',xS,'y',yS,'t',t,'rT',rT, ...
                    'intensityMean',intenMean,'intensityMax',intenMax, ...
                    'intensityTot',intenTot,'area',area, ...
                    'eccentricity',eccen,'orientation',orient);
                msdData{ti}   = computeMSD(xS, yS);
                valid(ti)     = true;
            end
        
            DATA(fi).name      = fName;
            DATA(fi).nTraces   = nTraces;
            DATA(fi).valid     = valid;
            DATA(fi).rawTraces = rawTraces;
            DATA(fi).msdData   = msdData;
        end
        
        fprintf('Data loading complete.\n\n');
        

        %% ======================================================================
        %  SECTION 3 - FIT THE GLOBAL SEGMENTATION PARAMETERS
        %
        %  Fits, over the whole dataset at once:
        %     per trace : D and the active/passive posterior
        %     global    : sigma_loc, the active mixture weights, the transition matrix
        %  nu and kappa are derived from theory, never fitted (see the header).
        %% ======================================================================

        fprintf('=== Fitting global segmentation parameters ===\n');

        % ---- gather every valid trace into a flat list --------------------
        trX = {}; trY = {}; trKey = [];
        for fi = 1:nFolders
            if isempty(DATA(fi).name), continue; end
            for ti = 1:DATA(fi).nTraces
                if ~DATA(fi).valid(ti), continue; end
                if numel(DATA(fi).rawTraces{ti}.x) - 1 < max(SEG_LAGS)*3, continue; end
                trX{end+1} = DATA(fi).rawTraces{ti}.x(:); %#ok<SAGROW>
                trY{end+1} = DATA(fi).rawTraces{ti}.y(:); %#ok<SAGROW>
                trKey(end+1,:) = [fi ti];                 %#ok<SAGROW>
            end
        end
        nTr = numel(trX);
        fprintf('  %d traces enter the fit\n', nTr);
    
        if nTr < 5
            error('Too few usable traces (%d) for the unsupervised fit.', nTr);
        end
    
        % ---- subsample for fitting; global parameters need only a few hundred
        if nTr > SEG_FIT_MAX_TR
            fitIdx = randperm(nTr, SEG_FIT_MAX_TR);
        else
            fitIdx = 1:nTr;
        end
    
        segOpts = struct('lags',SEG_LAGS, ...
                         'beta',  logspace(log10(SEG_BETA_MIN), log10(SEG_BETA_MAX), SEG_NBETA), ...
                         'emIter',SEG_EM_ITER, ...
                         'meanRun',SEG_MEAN_RUN, ...
                         'pAct0', SEG_PACT0, ...
                         'passiveThr', SEG_PASSIVE_THR, ...
                         'sigmaLoc',  SEG_SIGMA_LOC, ...
                         'dCapQuant', SEG_D_CAP_QUANT, ...
                         'outerIter', SEG_OUTER_ITER);
    
        segParams = segFit(trX(fitIdx), trY(fitIdx), segOpts);
    
        fprintf('  sigma_loc (global)   : %.1f nm\n', segParams.sigLoc);
        fprintf('  median D             : %.1f nm^2/frame\n', median(segParams.D));
        fprintf('  active mixture wts   : %s\n', num2str(segParams.wActive,'%.2f  '));
        fprintf('  P(active) prior      : %.3f\n', sum(segParams.pi(2:end)));
    
        % sanity check: is D identifiable at all?
        s2lag1 = 2*median(segParams.D) + 2*segParams.sigLoc^2;
        if 2*segParams.sigLoc^2 > 0.7 * s2lag1
            warning(['Localisation noise contributes %.0f%% of the lag-1 variance. ' ...
                     'D is poorly identifiable for the slower particles and the ' ...
                     'motor numbers in Section 9 will be correspondingly soft.'], ...
                     100*2*segParams.sigLoc^2/s2lag1);
        end
    
        % ---- optional surrogate calibration of the threshold --------------
        if SEG_CALIBRATE == 1
            fprintf('  Calibrating threshold on rotational surrogates ...\n');
            FRAME_ACTIVE_THR = segCalibrate(trX, trY, segParams, ...
                                            SEG_TARGET_FPR, SEG_CAL_NTRACES);
            fprintf('  FRAME_ACTIVE_THR set to %.4f for a %.1f%% false-positive rate\n', ...
                    FRAME_ACTIVE_THR, 100*SEG_TARGET_FPR);
        end

        fprintf('Fit complete.\n\n');



        %% ======================================================================
        %  SECTION 4 - CLASSIFY ALL TRACES
        %     DATA(fi).frameScoreS5{ti}   per-step P(active) in [0,1]
        %     DATA(fi).isActStep{ti}      per-step logical
        %     DATA(fi).traceScores        mean score per trace
        %     DATA(fi).isActive           logical per trace
        %     DATA(fi).segD               per-trace D used by the segmenter
        %% ======================================================================

        fprintf('=== Classifying traces ===\n');

        WaitBar = waitbar(0,'Classifying...');

        for fi = 1:nFolders
            if isempty(DATA(fi).name), continue; end

            nT      = DATA(fi).nTraces;
            isAct   = false(1, nT);
            winFrac = nan(1, nT);
            segDvec = nan(1, nT);

            for ti = 1:nT
                waitbar(ti/nT, WaitBar, sprintf('Folder %d/%d - trace %d/%d', fi, nFolders, ti, nT));
                if ~DATA(fi).valid(ti), continue; end

                raw    = DATA(fi).rawTraces{ti};
                nSteps = numel(raw.x) - 1;
                if nSteps < WIN_SIZE, continue; end

                % per-step posterior straight from the HMM; segDecode re-estimates
                % D for this trace from the frames it first calls passive
                [sc, Dhat]    = segDecode(raw.x(:), raw.y(:), segParams);
                frameScore_s5 = sc(:)';
                segDvec(ti)   = Dhat;

                isActStep = frameScore_s5 > FRAME_ACTIVE_THR;
                isActStep = removeShortRuns(isActStep, MIN_RUN_STEPS);

                DATA(fi).frameScoreS5{ti} = frameScore_s5;
                DATA(fi).isActStep{ti}    = isActStep;

                isAct(ti)   = sum(isActStep) >= MIN_ACTIVE_STEPS;
                winFrac(ti) = mean(frameScore_s5);
            end

            DATA(fi).traceScores = winFrac;
            DATA(fi).isActive    = isAct;
            DATA(fi).segD        = segDvec;

            nActF  = sum(isAct & DATA(fi).valid);
            nValid = sum(DATA(fi).valid);
            fprintf('  %-32s  active: %3d / %3d  (%.1f %%)\n', ...
                DATA(fi).name, nActF, nValid, 100*nActF/max(nValid,1));
        end

        close(WaitBar);
        fprintf('\n');


        %% ======================================================================
        %  SECTION 5 – PER-FRAME ACTIVE LABELS
        %  Populates DATA(fi).traceStats{ti} with frameLabels and run statistics.
        %  Must run BEFORE Sections 6 and 7 for per-step colouring to work.
        %% ======================================================================
        
        fprintf('=== Per-frame segmentation ===\n');
        
        for fi = 1:nFolders
            if isempty(DATA(fi).name), continue; end
        
            nT     = DATA(fi).nTraces;
            tStats = cell(1, nT);
        
            for ti = 1:nT
                if ~DATA(fi).valid(ti) || ~DATA(fi).isActive(ti), continue; end
        
                raw    = DATA(fi).rawTraces{ti};
                nSteps = numel(raw.x) - 1;
                if nSteps < WIN_SIZE, continue; end
        
                if isfield(DATA(fi),'frameScoreS5') && numel(DATA(fi).frameScoreS5) >= ti && ...
                   ~isempty(DATA(fi).frameScoreS5{ti})
                    frameScore = DATA(fi).frameScoreS5{ti};
                else
                    frameScore = segDecode(raw.x(:), raw.y(:), segParams)';
                end
        
                isActFr = frameScore > FRAME_ACTIVE_THR;
                isActFr = removeShortRuns(isActFr, MIN_RUN_STEPS);
        
                dx = diff(raw.x(:));
                dy = diff(raw.y(:));
                intMean      = raw.intensityMean(:);
                intMax       = raw.intensityMax(:);
                intTot       = raw.intensityTot(:);
                areaVec      = raw.area(:);
                eccenVec     = raw.eccentricity(:);
                orientVec    = raw.orientation(:);
                stepSizes_nm = sqrt(dx.^2 + dy.^2);
        
                actRuns  = findRuns(isActFr(1:nSteps));
                nActRuns = size(actRuns, 1);
        
                runLengths_steps = zeros(nActRuns, 1);
                runLengths_um    = zeros(nActRuns, 1);
                runSpeeds_nm     = zeros(nActRuns, 1);
                runDAC           = zeros(nActRuns, 1);
                runIntensityMean = zeros(nActRuns, 1);
                runIntensityMax  = zeros(nActRuns, 1);
                runIntensityTot  = zeros(nActRuns, 1);
                runArea          = zeros(nActRuns, 1);
                runEccentricity  = zeros(nActRuns, 1);
                runOrientation   = zeros(nActRuns, 1);
        
                for r = 1:nActRuns
                    rs = actRuns(r,1);
                    re = actRuns(r,2);
                    runLengths_steps(r) = re - rs + 1;
                    runLengths_um(r)    = sum(stepSizes_nm(rs:re)) / 1000;
                    runSpeeds_nm(r)     = mean(stepSizes_nm(rs:re));
                    runIntensityMean(r) = median(intMean(rs:re), 'omitnan');
                    runIntensityMax(r)  = median(intMax(rs:re),  'omitnan');
                    runIntensityTot(r)  = median(intTot(rs:re),  'omitnan');
                    runArea(r)          = median(areaVec(rs:re),   'omitnan');
                    runEccentricity(r)  = median(eccenVec(rs:re),  'omitnan');
                    runOrientation(r)   = median(orientVec(rs:re), 'omitnan');
        
                    dxR = dx(rs:re);  dyR = dy(rs:re);
                    ssR = sqrt(dxR.^2 + dyR.^2) + 1e-15;
                    if numel(dxR) > 1
                        dots  = dxR(1:end-1).*dxR(2:end) + dyR(1:end-1).*dyR(2:end);
                        norms = ssR(1:end-1).*ssR(2:end) + 1e-15;
                        runDAC(r) = mean(max(-1, min(1, dots./norms)));
                    else
                        runDAC(r) = NaN;
                    end
                end
        
                stopsBetween_steps = [];
                if nActRuns >= 2
                    for r = 1:nActRuns-1
                        gapStart = actRuns(r,2)   + 1;
                        gapEnd   = actRuns(r+1,1) - 1;
                        if gapEnd >= gapStart
                            stopsBetween_steps(end+1) = gapEnd - gapStart + 1; %#ok<AGROW>
                        end
                    end
                end
                nPauses         = numel(stopsBetween_steps);
                meanPause_steps = 0;
                if nPauses > 0, meanPause_steps = mean(stopsBetween_steps); end
        
                s.folder             = DATA(fi).name;
                s.traceIdx           = ti;
                s.frameScore         = frameScore;
                s.frameLabels        = isActFr;
                s.pctTimeActive      = 100 * sum(isActFr) / nSteps;
                s.nActiveRuns        = nActRuns;
                s.runLengths_steps   = runLengths_steps;
                s.runLengths_um      = runLengths_um;
                s.runSpeeds_nm       = runSpeeds_nm;
                s.runDAC             = runDAC;
                s.nPauses            = nPauses;
                s.pauseLengths_steps = stopsBetween_steps(:);
                s.meanPause_steps    = meanPause_steps;
                s.valid              = true;
                s.intensityMean      = runIntensityMean;
                s.intensityMax       = runIntensityMax;
                s.intensityTot       = runIntensityTot;
                s.area               = runArea;
                s.eccentricity       = runEccentricity;
                s.orientation        = runOrientation;
        
                tStats{ti} = s;
            end
        
            DATA(fi).traceStats = tStats;
        end
        
        fprintf('Per-frame segmentation complete.\n\n');
        

        %% ======================================================================
        %  SECTION 6 - ONE CLASSIFICATION FIGURE PER TRACE
        %
        %  Written to  <BASE_DIR>/TraceFigures/<movie>/Trace_0001.png
        %  so every sample folder carries its own set. Left panel: the trajectory,
        %  coloured continuously by P(active) on the same blue-to-orange scale as
        %  the paper figure. Right panel: the posterior against frame number, with
        %  the decision threshold and the runs that survived MIN_RUN_STEPS.
        %% ======================================================================

        if SAVE_TRACE_FIGS == 1
            fprintf('=== Writing per-trace classification figures ===\n');

            cmapPA  = traceColormap(colInactive, colActive);
            figRoot = ensureDir(fullfile(BASE_DIR, TRACE_FIG_DIR));

            for fi = 1:nFolders
                if isempty(DATA(fi).name), continue; end
                outDir = ensureDir(fullfile(figRoot, DATA(fi).name));
                nWritten = 0;

                for ti = 1:DATA(fi).nTraces
                    if ~DATA(fi).valid(ti), continue; end
                    if numel(DATA(fi).frameScoreS5) < ti || ...
                       isempty(DATA(fi).frameScoreS5{ti}), continue; end

                    raw = DATA(fi).rawTraces{ti};
                    sc  = DATA(fi).frameScoreS5{ti}(:);
                    lab = logical(DATA(fi).isActStep{ti}(:));
                    nSteps = numel(sc);

                    Dstr = '';
                    if isfield(DATA(fi),'segD') && numel(DATA(fi).segD) >= ti && ...
                       isfinite(DATA(fi).segD(ti))
                        Dstr = sprintf('  |  D = %.0f nm^2/frame', DATA(fi).segD(ti));
                    end
                    if DATA(fi).isActive(ti), verdict = 'ACTIVE'; else, verdict = 'passive'; end

                    Fig = figure('Color','w','Visible','off', ...
                                 'Units','centimeters','Position',[2 2 20 8]);

                    % ---- left: trajectory coloured by P(active) ----------------
                    ax1 = subplot(1,2,1);
                    x = raw.x(:)';  y = raw.y(:)';
                    cdat = [sc; sc(end)]';
                    patch(ax1, 'XData',[x NaN], 'YData',[y NaN], 'CData',[cdat NaN], ...
                          'CDataMapping','scaled', 'FaceColor','none', ...
                          'EdgeColor','interp', 'LineWidth',1.4);
                    hold(ax1,'on');
                    plot(ax1, x(1),   y(1),   'o', 'MarkerSize',5, ...
                         'MarkerFaceColor',[0.25 0.25 0.25], 'MarkerEdgeColor','none');
                    plot(ax1, x(end), y(end), 's', 'MarkerSize',6, ...
                         'MarkerFaceColor','none', 'MarkerEdgeColor',[0.25 0.25 0.25]);
                    colormap(ax1, cmapPA);  clim(ax1,[0 1]);
                    cb = colorbar(ax1);  cb.Label.String = 'P(active)';  cb.Ticks = [0 0.5 1];
                    daspect(ax1,[1 1 1]);  box(ax1,'off');  set(ax1,'TickDir','out');
                    xlabel(ax1,'x (nm)');  ylabel(ax1,'y (nm)');
                    title(ax1, sprintf('%s  |  trace %d  |  %s%s', ...
                          DATA(fi).name, ti, verdict, Dstr), ...
                          'Interpreter','none','FontSize',9);

                    % ---- right: posterior against frame ------------------------
                    ax2 = subplot(1,2,2);  hold(ax2,'on');
                    runs = findRuns(lab);
                    for r = 1:size(runs,1)
                        xr = [runs(r,1)-0.5 runs(r,2)+0.5];
                        patch(ax2, [xr fliplr(xr)], [0 0 1 1], colActive, ...
                              'FaceAlpha',0.18, 'EdgeColor','none');
                    end
                    plot(ax2, 1:nSteps, sc, '-', 'Color',[0.15 0.15 0.15], 'LineWidth',1);
                    yline(ax2, FRAME_ACTIVE_THR, '--', 'Color',colActive, 'LineWidth',1.1);
                    text(ax2, nSteps, FRAME_ACTIVE_THR+0.03, ...
                         sprintf('threshold %.2f', FRAME_ACTIVE_THR), ...
                         'HorizontalAlignment','right', 'FontSize',8, 'Color',colActive);
                    ylim(ax2,[0 1]);  xlim(ax2,[1 max(nSteps,2)]);
                    box(ax2,'off');  set(ax2,'TickDir','out');
                    xlabel(ax2,'step');  ylabel(ax2,'P(active)');
                    title(ax2, sprintf('%.1f %% of steps active  |  %d run(s)', ...
                          100*mean(lab), size(runs,1)), 'FontSize',9);

                    base = fullfile(outDir, sprintf('Trace_%04d', ti));
                    saveTraceFig(Fig, base, TRACE_FIG_DPI, TRACE_FIG_SVG);
                    close(Fig);
                    nWritten = nWritten + 1;
                end

                fprintf('  %-32s  %d figures\n', DATA(fi).name, nWritten);
            end
            fprintf('Per-trace figures written to %s\n\n', figRoot);
        end


        %% ======================================================================
        %  SECTION 7 – RENDER TRACE VIDEOS
        %  Active segments orange, non-active blue.  No legend.
        %  Requires Section 7 to have run first.
        %% ======================================================================
        
        if RenderVideos == 1
            fprintf('=== Rendering trace videos ===\n');
        
            for fi = 1:nFolders
                if isempty(DATA(fi).name), continue; end
        
                fName   = DATA(fi).name;
                matPath = fullfile(BASE_DIR, fName, 'Traces3D.mat');
                tifPath = fullfile(BASE_DIR, fName, 'calibrated1', 'calibratedPlane1.tif');
        
                if ~isfile(tifPath)
                    warning('TIF not found – skipping video: %s', fName); continue
                end
        
                S2   = load(matPath,'TrackedData');
                TD2  = S2.TrackedData;
                keep = cellfun(@(t) size(t,1), TD2) > MIN_TRACE_LENGTH;
                TD2  = TD2(keep);
                nT   = DATA(fi).nTraces;
        
                if numel(TD2) ~= nT
                    warning('Trace count mismatch in %s – skipping.', fName); continue
                end
        
                track_px  = cell(nT,1);
                track_col = cell(nT,1);
        
                for ti = 1:nT
                    T             = TD2{ti};
                    frames        = T.t;
                    xp            = T.colM;
                    yp            = T.rowM;
                    [frames, ord] = sort(frames);
                    track_px{ti}  = [frames, xp(ord), yp(ord)];
        
                    nSt     = size(track_px{ti},1) - 1;
                    stepCol = repmat(colInactive, nSt, 1);
        
                    lbl = [];
                    if isfield(DATA(fi),'isActStep') && numel(DATA(fi).isActStep) >= ti && ...
                       ~isempty(DATA(fi).isActStep{ti})
                        lbl = logical(DATA(fi).isActStep{ti}(:));
                    elseif ~isempty(DATA(fi).traceStats) && ...
                           numel(DATA(fi).traceStats) >= ti && ...
                           ~isempty(DATA(fi).traceStats{ti}) && ...
                           isfield(DATA(fi).traceStats{ti},'frameLabels')
                        lbl = logical(DATA(fi).traceStats{ti}.frameLabels(:));
                    end
        
                    if ~isempty(lbl)
                        if numel(lbl) > nSt,     lbl = lbl(1:nSt);
                        elseif numel(lbl) < nSt, lbl = [lbl; false(nSt-numel(lbl),1)]; end
                        stepCol(lbl,:) = repmat(colActive, sum(lbl), 1);
                    end
        
                    track_col{ti} = stepCol;
                end
        
                tif_info     = imfinfo(tifPath);
                n_tif_frames = numel(tif_info);
                img_w        = tif_info(1).Width;
                img_h        = tif_info(1).Height;
        
                all_frames   = cell2mat(cellfun(@(t) t(:,1), track_px,'UniformOutput',false));
                f_start      = min(all_frames);
                f_end        = min(max(all_frames), f_start + n_tif_frames - 1);
                n_vid_frames = f_end - f_start + 1;
        
                fig = figure('Name',fName,'Color','k','Units','pixels', ...
                             'Position',[80 80 img_w img_h], ...
                             'MenuBar','none','ToolBar','none','Visible','off');
                ax_img = axes('Parent',fig,'Units','pixels','Position',[0 0 img_w img_h], ...
                              'Color','k','XColor','none','YColor','none');
                axis(ax_img,'image','off'); hold(ax_img,'on');
        
                img0  = imread(tifPath, 1);
                h_img = imagesc(ax_img, img0);
                colormap(ax_img, gray);
                clim(ax_img, [min(img0(:)), max(img0(:))]);
                axis(ax_img,'image','off'); hold(ax_img,'on');
        
                h_line_in = gobjects(nT,1);
                h_line_ac = gobjects(nT,1);
                h_dot     = gobjects(nT,1);
                for ti = 1:nT
                    h_line_in(ti) = plot(ax_img,NaN,NaN,'-','Color',[colInactive,0.85],'LineWidth',0.8);
                    h_line_ac(ti) = plot(ax_img,NaN,NaN,'-','Color',[colActive,  0.90],'LineWidth',1.2);
                    h_dot(ti)     = plot(ax_img,NaN,NaN,'o','MarkerSize',3,'LineWidth',0.5);
                end
        
                h_txt = text(ax_img, img_w*0.02, img_h*0.04, '', ...
                             'Color','w','FontSize',9,'FontWeight','bold', ...
                             'VerticalAlignment','top','Interpreter','none');
        
                vidPath           = fullfile(BASE_DIR, fName, 'tracevideo.mp4');
                vid_out           = VideoWriter(vidPath,'MPEG-4');
                vid_out.FrameRate = (1./ExpTime)*10;
                vid_out.Quality   = 92;
                open(vid_out);
        
                fprintf('  [%d/%d]  %-32s  rendering %d frames ...\n', ...
                    fi, nFolders, fName, n_vid_frames);
        
                for f = f_start:f_end
                    tif_idx = f - f_start + 1;
                    set(h_img,'CData', imread(tifPath, tif_idx));
        
                    for ti = 1:nT
                        td   = track_px{ti};
                        mask = td(:,1) <= f;
                        nVis = sum(mask);
        
                        if nVis < 1
                            set(h_line_in(ti),'XData',NaN,'YData',NaN);
                            set(h_line_ac(ti),'XData',NaN,'YData',NaN);
                            set(h_dot(ti),    'XData',NaN,'YData',NaN);
                        else
                            xVis = td(mask,2);
                            yVis = td(mask,3);
                            sc   = track_col{ti};
                            nSt  = min(nVis-1, size(sc,1));
        
                            isActStep = false(nSt,1);
                            if nSt > 0, isActStep = sc(1:nSt,1) > 0.5; end
        
                            xi = []; yi = [];
                            xa = []; ya = [];
                            for s = 1:nSt
                                if isActStep(s)
                                    xa = [xa; xVis(s); xVis(s+1); NaN]; %#ok<AGROW>
                                    ya = [ya; yVis(s); yVis(s+1); NaN]; %#ok<AGROW>
                                else
                                    xi = [xi; xVis(s); xVis(s+1); NaN]; %#ok<AGROW>
                                    yi = [yi; yVis(s); yVis(s+1); NaN]; %#ok<AGROW>
                                end
                            end
                            set(h_line_in(ti),'XData',xi,'YData',yi);
                            set(h_line_ac(ti),'XData',xa,'YData',ya);
        
                            if nSt >= 1 && isActStep(nSt)
                                dotCol = colActive;
                            else
                                dotCol = colInactive;
                            end
                            set(h_dot(ti),'XData',xVis(end),'YData',yVis(end), ...
                                'Color',dotCol,'MarkerFaceColor',dotCol);
                        end
                    end
        
                    set(h_txt,'String',sprintf('frame %d', f));
                    drawnow limitrate;
                    writeVideo(vid_out, getframe(fig));
                    if mod(tif_idx,50) == 0
                        fprintf('    ... %d / %d frames done\n', tif_idx, n_vid_frames);
                    end
                end
        
                close(vid_out); close(fig);
                fprintf('  Video saved  ->  %s\n', vidPath);
            end
            fprintf('\n');
        end
        %% ======================================================================
        %  SECTION 8 – MOTOR NUMBER ESTIMATION  (v/D, one state per run)
        %
        %  ASSUMPTION: each active run operates at a single motor-number state.
        %
        %  PASS 1 — Per lysosome: D. When the unsupervised segmenter has run, its D
        %           is used: it is fitted from the SLOPE of var(lag m) with the
        %           localisation-noise intercept pinned globally, so it is not
        %           inflated by localisation error the way mean(step^2)/4 is.
        %           Inflated D biases v/D low and compresses the motor-number ladder,
        %           so this materially changes the answer.
        %           Falls back to the old low-P(active) estimator otherwise.
        %  PASS 2 — Grid search for fundamental v1D such that all vD values snap
        %           to integer multiples (AIC penalises more motor states).
        %  PASS 3 — Assign integer motor number to every run.
        %% ======================================================================
        
        fprintf('=== Motor number estimation (v/D, single state per run) ===\n');
        
        MIN_NON_ACT_FRAMES   = 20;   % min frames with P(active)<0.1 for D estimate
        PACTIVE_BROWNIAN_THR = 0.1;  % P(active) threshold defining Brownian frames
        MAX_MOTORS           = 6;    % max motor states in grid search
        
        allVD = [];
        
        for fi = 1:nFolders
            if isempty(DATA(fi).name), continue; end
        
            for ti = 1:DATA(fi).nTraces
                if ~DATA(fi).valid(ti) || ~DATA(fi).isActive(ti), continue; end
                if isempty(DATA(fi).traceStats) || ...
                   numel(DATA(fi).traceStats) < ti || ...
                   isempty(DATA(fi).traceStats{ti}), continue; end
        
                s   = DATA(fi).traceStats{ti};
                raw = DATA(fi).rawTraces{ti};
        
                nSteps        = numel(raw.x) - 1;
                dx_raw        = diff(raw.x(:));
                dy_raw        = diff(raw.y(:));
                stepSizes_raw = sqrt(dx_raw.^2 + dy_raw.^2);
        
                D_i = NaN;
        
                % preferred: the segmenter's localisation-corrected D
                if isfield(DATA(fi),'segD') && numel(DATA(fi).segD) >= ti && ...
                   ~isnan(DATA(fi).segD(ti)) && DATA(fi).segD(ti) > 0
                    D_i = DATA(fi).segD(ti);
                else
                    frameScoreAll = s.frameScore(:)';
                    if numel(frameScoreAll) < nSteps
                        frameScoreAll(end+1:nSteps) = 1;
                    end
                    nonActIdx = find(frameScoreAll(1:nSteps) < PACTIVE_BROWNIAN_THR);
                    if numel(nonActIdx) >= MIN_NON_ACT_FRAMES
                        D_i = mean(stepSizes_raw(nonActIdx).^2) / 4;   % nm²/frame
                        if D_i <= 0, D_i = NaN; end
                    end
                end
        
                DATA(fi).traceStats{ti}.D_brownian     = D_i;
                DATA(fi).traceStats{ti}.runMotorNumber = nan(s.nActiveRuns, 1);
        
                if isnan(D_i), continue; end
        
                for r = 1:s.nActiveRuns
                    v_r = s.runSpeeds_nm(r);
                    if isnan(v_r) || v_r <= 0, continue; end
                    allVD(end+1,:) = [v_r/D_i, fi, ti, r]; %#ok<AGROW>
                end
            end
        end
        
        fprintf('  Active runs with vD: %d\n', size(allVD,1));
        
        if size(allVD,1) < 4
            warning('Too few runs (%d) for motor number analysis. Skipping.', size(allVD,1));
            v1D_fit = NaN;  bestN = 0;
            fprintf('Motor number estimation skipped.\n\n');
        
        else
            vDvals = allVD(:,1);
            vDmax  = quantile(vDvals, 0.99);
        
            fprintf('  vD range: [%.4g, %.4g]\n', min(vDvals), vDmax);
        
            nGrid    = 500;
            v1D_min  = max(min(vDvals)/MAX_MOTORS, vDmax/1000);
            v1D_vec  = linspace(v1D_min, vDmax, nGrid);
            ssr_grid  = zeros(nGrid,1);
            nMot_grid = zeros(nGrid,1);
        
            for gi = 1:nGrid
                v1D_c = v1D_vec(gi);
                nEst  = max(1, min(MAX_MOTORS, round(vDvals / v1D_c)));
                ssr_grid(gi)  = sum((vDvals - nEst*v1D_c).^2);
                nMot_grid(gi) = numel(unique(nEst));
            end
        
            n_obs    = numel(vDvals);
            aic_grid = n_obs * log(max(ssr_grid/n_obs, 1e-15)) + 2*(nMot_grid+1);
        
            [~, bestGi] = min(aic_grid);
            v1D_fit     = v1D_vec(bestGi);
            nAssigned   = max(1, min(MAX_MOTORS, round(vDvals / v1D_fit)));
            bestN       = max(nAssigned);
        
            fprintf('  Best v1D = %.4g  |  Motor states found: 1 to %d\n\n', v1D_fit, bestN);
        
            figure('Name','v/D motor number assignment','Color','w','Position',[80 80 750 400]);
            subplot(1,2,1); hold on;
            cmap_n = lines(bestN);
            for n = 1:bestN
                idx_n = nAssigned == n;
                scatter(find(idx_n), vDvals(idx_n), 50, cmap_n(n,:), 'filled');
                yline(n*v1D_fit,'--','Color',cmap_n(n,:),'LineWidth',1.5, ...
                      'Label',sprintf('n=%d (%.4g)',n,n*v1D_fit), ...
                      'LabelVerticalAlignment','bottom');
            end
            xlabel('Run index'); ylabel('v/D  [1/nm]');
            title(sprintf('v/D assignment  |  v_{1D}=%.4g', v1D_fit)); grid on;
        
            subplot(1,2,2);
            histogram(nAssigned, 0.5:1:bestN+0.5,'FaceColor',[0.4 0.6 0.9],'EdgeColor','w');
            xlabel('Motor number n'); ylabel('Count');
            title('Motor number distribution'); xticks(1:bestN); grid on;
        
            figure('Name','AIC grid – v1D','Color','w','Position',[100 100 500 300]);
            plot(v1D_vec, aic_grid, 'b-','LineWidth',1); hold on;
            plot(v1D_fit, aic_grid(bestGi),'r*','MarkerSize',12,'LineWidth',2);
            xlabel('v_{1D} [1/nm]'); ylabel('AIC');
            title(sprintf('Grid search  |  best v_{1D}=%.4g', v1D_fit)); grid on;
        
            for k = 1:size(allVD,1)
                fi_k = allVD(k,2);  ti_k = allVD(k,3);  r_k = allVD(k,4);
                DATA(fi_k).traceStats{ti_k}.runMotorNumber(r_k) = nAssigned(k);
            end
        
            for fi = 1:nFolders
                if isempty(DATA(fi).name), continue; end
                for ti = 1:DATA(fi).nTraces
                    if ~DATA(fi).valid(ti) || ~DATA(fi).isActive(ti), continue; end
                    if isempty(DATA(fi).traceStats) || ...
                       numel(DATA(fi).traceStats) < ti || ...
                       isempty(DATA(fi).traceStats{ti}), continue; end
                    D_i = DATA(fi).traceStats{ti}.D_brownian;
                    if isnan(D_i) || D_i <= 0, continue; end
                    nR = DATA(fi).traceStats{ti}.nActiveRuns;
                    for r = 1:nR
                        if ~isnan(DATA(fi).traceStats{ti}.runMotorNumber(r)), continue; end
                        v_r = DATA(fi).traceStats{ti}.runSpeeds_nm(r);
                        if isnan(v_r) || v_r <= 0, continue; end
                        nEst = max(1, min(bestN, round((v_r/D_i) / v1D_fit)));
                        DATA(fi).traceStats{ti}.runMotorNumber(r) = nEst;
                    end
                end
            end
        
            fprintf('Motor number assignment complete.\n\n');
        end
        
        %% ======================================================================
        %  SECTION 9 – ANALYSIS TABLES     (columns unchanged)
        %% ======================================================================
        
        fprintf('\n==================== ANALYSIS TABLES ====================\n');
        
        browRows = {};
        actRows  = {};
        
        for fi = 1:nFolders
            if isempty(DATA(fi).name), continue; end
        
            for ti = 1:DATA(fi).nTraces
                if ~DATA(fi).valid(ti), continue; end
        
                raw    = DATA(fi).rawTraces{ti};
                nSteps = numel(raw.x) - 1;
                xN = raw.x ./ MAX_COORD;
                yN = raw.y ./ MAX_COORD;
        
                if ~DATA(fi).isActive(ti)
        
                    msd  = computeMSD(xN, yN);
                    nLag = min(4, size(msd,1));
                    D_nm2    = NaN;
                    alpha_br = NaN;
                    intensityMean = median(raw.intensityMean, 'omitnan');
                    intensityMax  = median(raw.intensityMax,  'omitnan');
                    intensityTot  = median(raw.intensityTot,  'omitnan');
                    area_tr       = median(raw.area,          'omitnan');
                    eccen_tr      = median(raw.eccentricity,  'omitnan');
                    orient_tr     = median(raw.orientation,   'omitnan');
        
                    if nLag >= 2
                        msd_nm2 = msd(1:nLag, 2) .* MAX_COORD^2;
                        lags    = msd(1:nLag, 1);
                        p = polyfit(lags, msd_nm2, 1);
                        D_nm2 = p(1) / 4;
                        ok = msd_nm2 > 0;
                        if sum(ok) >= 2
                            pa = polyfit(log(lags(ok)), log(msd_nm2(ok)), 1);
                            alpha_br = pa(1);
                        end
                    end
        
                    % prefer the localisation-corrected D when it exists
                    if isfield(DATA(fi),'segD') && numel(DATA(fi).segD) >= ti && ...
                       ~isnan(DATA(fi).segD(ti)) && DATA(fi).segD(ti) > 0
                        D_nm2 = DATA(fi).segD(ti);
                    end
        
                    xcm   = mean(raw.x);  ycm = mean(raw.y);
                    Rg_nm = sqrt(mean((raw.x - xcm).^2 + (raw.y - ycm).^2));
        
                    dx = diff(raw.x(:));  dy = diff(raw.y(:));
                    meanStep_nm = mean(sqrt(dx.^2 + dy.^2));
        
                    browRows{end+1} = {DATA(fi).name, ti, nSteps, ...
                        D_nm2, alpha_br, Rg_nm, meanStep_nm, ...
                        intensityMean, intensityMax, intensityTot, ...
                        area_tr, eccen_tr, orient_tr}; %#ok<AGROW>
        
                else
                    if isempty(DATA(fi).traceStats) || ...
                       numel(DATA(fi).traceStats) < ti || ...
                       isempty(DATA(fi).traceStats{ti})
                        continue
                    end
                    s = DATA(fi).traceStats{ti};
        
                    for r = 1:s.nActiveRuns
                        if r <= s.nPauses
                            pauseAfter = s.pauseLengths_steps(r);
                        else
                            pauseAfter = NaN;
                        end
        
                        motorNumber = NaN;
                        vD_run      = NaN;
                        if isfield(s,'runMotorNumber') && numel(s.runMotorNumber) >= r
                            motorNumber = s.runMotorNumber(r);
                        end
                        if isfield(s,'D_brownian') && ~isnan(s.D_brownian) && s.D_brownian > 0
                            vD_run = s.runSpeeds_nm(r) / s.D_brownian;
                        end
        
                        actRows{end+1} = {DATA(fi).name, ti, r, ...
                            s.runLengths_steps(r), s.runLengths_um(r), ...
                            s.runSpeeds_nm(r), s.runDAC(r), ...
                            pauseAfter, s.nActiveRuns, s.pctTimeActive, ...
                            s.intensityMean(r), s.intensityMax(r), s.intensityTot(r), ...
                            s.area(r), s.eccentricity(r), s.orientation(r), ...
                            motorNumber, vD_run}; %#ok<AGROW>
                    end
                end
            end
        end
        
        if ~isempty(browRows)
            BrownTable = cell2table(vertcat(browRows{:}), 'VariableNames', ...
                {'Folder','TraceID','N_frames','DiffCoeff_nm2_per_frame', ...
                 'Alpha','Rg_nm','MeanStepSize_nm', ...
                 'Intensity_mean','Intensity_max','Intensity_tot', ...
                 'Area_px2','Eccentricity','Orientation_deg'});
            fprintf('\n--- TABLE A: Brownian / Non-Active Traces (%d traces) ---\n', height(BrownTable));
            disp(BrownTable);
            writetable(BrownTable, fullfile(BASE_DIR, 'Table_Brownian.xlsx'));
            fprintf('Saved -> Table_Brownian.xlsx\n');
        else
            fprintf('No Brownian traces found.\n');
            BrownTable = table();
        end
        
        if ~isempty(actRows)
            ActiveTable = cell2table(vertcat(actRows{:}), 'VariableNames', ...
                {'Folder','TraceID','RunIndex','RunLength_steps','RunLength_um', ...
                 'Speed_nm_per_frame','Directionality_DAC','PauseAfter_steps', ...
                 'N_ActiveRuns_in_trace','PctTimeActive', ...
                 'Intensity_mean','Intensity_max','Intensity_tot', ...
                 'Area_px2','Eccentricity','Orientation_deg', ...
                 'MotorNumber','vD_per_nm'});
            fprintf('\n--- TABLE B: Active Runs (%d runs in %d traces) ---\n', ...
                height(ActiveTable), numel(unique(ActiveTable.TraceID)));
            disp(ActiveTable);
            writetable(ActiveTable, fullfile(BASE_DIR, 'Table_ActiveRuns.xlsx'));
            fprintf('Saved -> Table_ActiveRuns.xlsx\n');
        else
            fprintf('No active runs found.\n');
            ActiveTable = table();
        end
        
        fprintf('\n==================== DONE ====================\n');
        
        % Written INTO the sample folder, not into the working directory. With a
        % relative path this save fired once per sample and overwrote itself, so
        % the surviving file held only the last sample that finished. SampleName
        % and MainFolderPath are stored with it, because nothing else in DATA or
        % in the two tables records which sample the rows came from: the movie
        % names ('cell', 'cell - kopie', ...) repeat in every sample folder.
        resultsPath = fullfile(BASE_DIR, 'NanoparticleAnalysisResults_v4.mat');
        SampleName      = SubFolders{SubFolder};   %#ok<NASGU>
        MainFolderPath  = MainFolders{MainFolder}; %#ok<NASGU>
        save(resultsPath,'DATA', ...
             'FRAME_ACTIVE_THR','WIN_SIZE','PIXEL_SIZE','IMAGE_SIZE', ...
             'BrownTable','ActiveTable','SampleName','MainFolderPath','-v7.3');
        fprintf('Saved -> %s\n', resultsPath);
        catch ME
            warning('%s | %s  ->  %s', MainFolders{MainFolder}, ...
                    SubFolders{SubFolder}, ME.message);
        end
    end
end


function p = segFit(trX, trY, opt)
%SEGFIT  Hierarchical fit of the switching diffusion/drift model.
%   Global : sigma_loc, active mixture weights, transition matrix (per lag)
%   Per trace : D
%   nu and kappa are derived from theory, never fitted.

    nTr = numel(trX);
    K   = numel(opt.beta);
    S   = K + 1;

    % ---- pass 0: sigma_loc pooled over the dataset, D per trace -------
    if isfield(opt,'sigmaLoc') && ~isempty(opt.sigmaLoc)
        sigLoc = opt.sigmaLoc;
        fprintf('  sigma_loc fixed by user to %.1f nm\n', sigLoc);
    else
        sigLoc = globalSigmaLoc(trX, trY, []);
    end
    D      = zeros(nTr,1);
    for k = 1:nTr
        D(k) = dFromLags(trX{k}, trY{k}, sigLoc, []);
    end
    [D, dCap] = capD(D, opt);

    p = struct('lags',opt.lags,'beta',opt.beta,'D',D,'sigLoc',sigLoc, ...
               'passiveThr',opt.passiveThr,'dCap',dCap, ...
               'A',[],'pi',[],'wActive',[]);

    for outer = 0:opt.outerIter

        % ---- EM on transitions + weights, independently per lag -------
        Acell  = cell(1,numel(opt.lags));
        picell = cell(1,numel(opt.lags));

        for li = 1:numel(opt.lags)
            m  = opt.lags(li);
            mr = max(opt.meanRun / m, 2.5);

            A = zeros(S,S);
            A(1,1)     = 1 - opt.pAct0/mr;
            A(1,2:end) = (opt.pAct0/mr)/K;
            for j = 2:S
                A(j,j) = 1 - 1/mr;
                A(j,1) = 1/mr;
            end
            pri = repmat(opt.pAct0/K, 1, S);  pri(1) = 1 - opt.pAct0;

            % emission cache (fixed across EM iterations)
            Lcache = cell(1,nTr);
            for k = 1:nTr
                [ss,c,vc] = obsAtLag(trX{k}, trY{k}, m, 0);
                if numel(ss) < 4, continue; end
                [nus, sigM] = nusFor(D(k), sigLoc, m, opt.beta);
                Lcache{k}   = emissionLogLik(ss, c, vc, sigM, nus);
            end

            for it = 1:opt.emIter
                logA = log(A + 1e-300);  logpi = log(pri + 1e-300);
                xis  = zeros(S,S);  g0 = zeros(1,S);  ntot = 0;
                for k = 1:nTr
                    if isempty(Lcache{k}), continue; end
                    [gam, xi] = fwdBwd(Lcache{k}, logA, logpi);
                    xis  = xis + xi;
                    g0   = g0 + sum(gam,1);
                    ntot = ntot + size(gam,1);
                end
                if ntot == 0, break; end
                A   = xis + 1e-3;
                A   = A ./ sum(A,2);
                pri = g0 / ntot;  pri = pri / sum(pri);
            end

            Acell{li} = A;  picell{li} = pri;
        end

        p.A       = Acell;
        p.pi      = picell{1};
        p.Aall    = Acell;
        p.piall   = picell;
        p.wActive = picell{1}(2:end) / max(sum(picell{1}(2:end)), 1e-12);

        if outer == opt.outerIter, break; end

        % ---- refit sigma_loc and D from decoded passive frames --------
        passives = cell(1,nTr);
        for k = 1:nTr
            sc = segDecode(trX{k}, trY{k}, p, D(k));
            passives{k} = sc(:) < opt.passiveThr;
        end
        if ~(isfield(opt,'sigmaLoc') && ~isempty(opt.sigmaLoc))
            sigLoc = globalSigmaLoc(trX, trY, passives);
        end
        for k = 1:nTr
            D(k) = dFromLags(trX{k}, trY{k}, sigLoc, passives{k});
        end
        % Apply the cap that was computed ONCE in pass 0. Recomputing the
        % quantile here would ratchet: each outer iteration would take the
        % quantile of an already-capped population and shrink the cap again.
        % With outerIter = 2 that collapsed the cap onto the dataset minimum
        % and destroyed precision (0.995 -> 0.49 on the synthetic benchmark).
        D = min(D, dCap);
        p.D = D;  p.sigLoc = sigLoc;  p.dCap = dCap;
    end

    p.D = D;  p.sigLoc = sigLoc;
end

function [score, Dhat] = segDecode(x, y, p, Dhat, nRefine)
%SEGDECODE  Per-frame P(active) for one trace.
%
%   Called WITHOUT a D (the normal case in Section 5), it self-refines:
%   estimate D -> decode -> take the frames it called passive -> re-estimate D
%   from those alone -> decode again. This matters, because the pass-0
%   estimator still has active frames in it. Measured on 200 traces fitted
%   from a 60-trace subsample: recall 0.714 -> 0.802 and the bias in D drops
%   from 1.88x to 1.17x. Two passes; the third adds almost nothing.
%
%   Called WITH a D, it decodes once with that value — which is what the
%   fitting loop in segFit does, since D is refined globally there.
    x = x(:);  y = y(:);
    if nargin < 5 || isempty(nRefine), nRefine = 2; end
    haveD = (nargin >= 4) && ~isempty(Dhat) && ~isnan(Dhat) && Dhat > 0;

    if isfield(p,'dCap') && ~isempty(p.dCap), dcap = p.dCap; else, dcap = Inf; end

    if ~haveD
        % The population cap MUST be applied here as well, not only inside
        % segFit. Section 5 calls segDecode WITHOUT a D, so without these two
        % min() calls every trace silently re-derives its own uncapped D at
        % classification time and the cap has no effect on the labels at all.
        % That was a real bug: trace 1 of the HepG2 cell went straight back to
        % D = 15745 nm^2/frame and scored P(active) = 0.05.
        Dhat = min(dFromLags(x, y, p.sigLoc, []), dcap);
        for it = 1:nRefine
            sc  = segDecodeOnce(x, y, p, Dhat);
            pas = sc < p.passiveThr;
            if sum(pas) >= 15
                D2 = min(dFromLags(x, y, p.sigLoc, pas), dcap);
                if isfinite(D2) && D2 > 0, Dhat = D2; end
            end
        end
    end
    score = segDecodeOnce(x, y, p, Dhat);
end

function score = segDecodeOnce(x, y, p, Dhat)
%SEGDECODEONCE  One decode at fixed D, averaged over lags and phases.
    x = x(:);  y = y(:);
    nSteps = numel(x) - 1;
    acc = zeros(nSteps,1);  cnt = zeros(nSteps,1);

    for li = 1:numel(p.lags)
        m     = p.lags(li);
        A     = p.Aall{li};
        pri   = p.piall{li};
        logA  = log(A + 1e-300);  logpi = log(pri + 1e-300);
        [nus, sigM] = nusFor(Dhat, p.sigLoc, m, p.beta);

        for ph = 0:(m-1)
            [ss,c,vc] = obsAtLag(x, y, m, ph);
            if numel(ss) < 4, continue; end
            gam = fwdBwd(emissionLogLik(ss, c, vc, sigM, nus), logA, logpi);
            pa  = sum(gam(:,2:end), 2);
            up  = repelem(pa, m);
            idx = (ph+1) : (ph+numel(up));
            ok  = idx <= nSteps;
            acc(idx(ok)) = acc(idx(ok)) + up(ok);
            cnt(idx(ok)) = cnt(idx(ok)) + 1;
        end
    end
    cnt(cnt == 0) = 1;
    score = acc ./ cnt;
end

function thr = segCalibrate(trX, trY, p, targetFPR, nUse)
%SEGCALIBRATE  Threshold at a measured false-positive rate, using rotational
%   surrogates. Randomising each increment's DIRECTION keeps the step-length
%   sequence exactly as observed — so every bit of speed heterogeneity and any
%   non-Gaussianity survives — and destroys only directional persistence.
%   That is an exact, distribution-free null for "no directed motion".
    nTr = numel(trX);
    sel = randperm(nTr, min(nUse, nTr));
    null = [];
    for k = sel
        dx = diff(trX{k}(:));  dy = diff(trY{k}(:));
        ss = sqrt(dx.^2 + dy.^2);
        th = rand(numel(ss),1) * 2*pi;
        xs = [0; cumsum(ss .* cos(th))];
        ys = [0; cumsum(ss .* sin(th))];
        null = [null; segDecode(xs, ys, p)]; %#ok<AGROW>
    end
    thr = quantile(null, 1 - targetFPR);
    thr = min(max(thr, 0.05), 0.999);
end

function [ss, c, vc] = obsAtLag(x, y, m, phase)
%OBSATLAG  Step lengths and cos(turning angle) of lag-m displacements.
    x = x(phase+1:end);  y = y(phase+1:end);
    nb = floor((numel(x)-1)/m);
    if nb < 2, ss = []; c = []; vc = []; return; end
    idx = (0:nb)*m + 1;
    bx  = x(idx);  by = y(idx);
    dx  = diff(bx);  dy = diff(by);
    ss  = sqrt(dx.^2 + dy.^2);
    n   = numel(ss);
    c   = zeros(n,1);  vc = false(n,1);
    if n > 1
        d       = dx(1:end-1).*dx(2:end) + dy(1:end-1).*dy(2:end);
        c(2:n)  = max(-1, min(1, d ./ (ss(1:end-1).*ss(2:end) + 1e-300)));
        vc(2:n) = (ss(1:end-1) > 0) & (ss(2:end) > 0);
    end
end

function sigLoc = globalSigmaLoc(trX, trY, passives)
%GLOBALSIGMALOC  Localisation noise, pooled over the dataset.
%   For free Brownian motion plus independent localisation noise,
%   E[dr_n . dr_{n+1}] = -2 sigma_loc^2, independent of D.
%
%   It is pooled because localisation precision is a property of the
%   microscope, not of an individual lysosome. Fitting it per trace lets a
%   confined trace trade D against sigma_loc, which collapses D and floods
%   the dataset with false positives.
%
%   A LOW quantile is taken rather than the mean: confinement adds its own
%   negative term to the same dot product, so caged traces over-estimate
%   sigma_loc. The least-confined traces give the cleanest read.
    vals = [];
    for k = 1:numel(trX)
        dx = diff(trX{k}(:));  dy = diff(trY{k}(:));
        if numel(dx) < 4, continue; end
        d = dx(1:end-1).*dx(2:end) + dy(1:end-1).*dy(2:end);
        if isempty(passives)
            ss = sqrt(dx.^2 + dy.^2);
            t  = quantile(ss, 0.70);
            ok = (ss(1:end-1) < t) & (ss(2:end) < t);
        else
            pk = passives{k}(:);
            if numel(pk) < numel(dx), pk(end+1:numel(dx)) = false; end
            ok = pk(1:end-1) & pk(2:end);
            ok = ok(1:numel(d));
        end
        if sum(ok) < 5, continue; end
        vals(end+1,1) = mean(d(ok)); %#ok<AGROW>
    end
    if isempty(vals), sigLoc = 0; return; end
    perTrace = sqrt(max(-vals/2, 0));
    sigLoc   = quantile(perTrace, 0.25);

    % Cross-check against the pooled (unweighted-mean) estimate. The two
    % differ only when the passive state is NOT free Brownian motion: under
    % confinement the restoring force adds its own negative term to the same
    % lag-1 dot product, so the pooled mean runs high while the low quantile
    % runs low. On the real HepG2 data they came out 17.3 nm and 32.5 nm - a
    % factor of 1.9 - which means D itself is only determined to about that
    % factor, and the v/D motor numbers in Section 9 inherit that.
    pooled = sqrt(max(-mean(vals)/2, 0));
    if pooled > 1.5*max(sigLoc, 1e-9)
        warning(['sigma_loc estimators disagree: %.1f nm (low quantile, ' ...
                 'assumes free diffusion) vs %.1f nm (pooled mean). The ' ...
                 'passive state is likely confined or noise-dominated, so D ' ...
                 'is uncertain by about this factor. Set SEG_SIGMA_LOC ' ...
                 'manually if you have measured it.'], sigLoc, pooled);
    end
end

function [D, capVal] = capD(D, opt)
%CAPD  Limit every trace's D to a population quantile.
%   A trace that never pauses carries no information about its own diffusion
%   coefficient; the estimator then measures the directed run instead. Since
%   D reflects the local cytoplasm, and no lysosome is 20x more mobile than
%   every other lysosome in the same cell, the population is the better prior.
    capVal = Inf;
    if ~isfield(opt,'dCapQuant') || isempty(opt.dCapQuant) || opt.dCapQuant >= 1
        return
    end
    good = D(isfinite(D) & D > 0);
    if numel(good) < 10, return; end
    capVal = quantile(good, opt.dCapQuant);
    D = min(D, capVal);
end

function D = dFromLags(x, y, sigLoc, passive)
%DFROMLAGS  D from the SLOPE of var(lag m) with the intercept pinned to the
%   global 2*sigma_loc^2, i.e. regression through the origin on
%   var(m) - 2 sigma_loc^2 = 2 D m.
%
%   Pinning the intercept is what removes the D <-> sigma_loc degeneracy.
%   Lags whose implied D has dropped below 70% of the lag-1 value are
%   discarded: that is a confinement plateau, not free diffusion.
    lags = [1 2 3 4 6 8];
    q    = 0.30;
    M = []; Yv = []; W = [];
    for m = lags
        if isempty(passive)
            ss = obsAtLag(x, y, m, 0);
            if numel(ss) < 6, continue; end
            Q  = quantile(ss.^2, q);
            if ~isfinite(Q) || Q <= 0, Q = mean(ss.^2) + 1e-300; end
            s2 = Q / (-2*log(1-q));
            w  = numel(ss);
        else
            ss = maskedStepsAtLag(x, y, m, passive);
            if numel(ss) < 8, continue; end
            s2 = mean(ss.^2) / 2;
            w  = numel(ss);
        end
        M(end+1,1)  = m;              %#ok<AGROW>
        Yv(end+1,1) = s2 - 2*sigLoc^2;%#ok<AGROW>
        W(end+1,1)  = w;              %#ok<AGROW>
    end
    if isempty(M), D = 1e-9; return; end

    Dm = Yv ./ (2*M);
    if numel(Dm) > 1 && Dm(1) > 0
        keep = Dm >= 0.70 * Dm(1);
        keep(1) = true;
        M = M(keep); Yv = Yv(keep); W = W(keep);
    end
    den = sum(W .* M.^2);
    if den <= 0, D = 1e-9; return; end
    D = max(sum(W .* M .* Yv) / (2*den), 1e-9);
end

function ss = maskedStepsAtLag(x, y, m, passive)
%MASKEDSTEPSATLAG  lag-m displacements whose whole span is passive.
    x = x(:); y = y(:);
    nst = numel(x) - 1;
    if nst < m, ss = []; return; end
    pk = logical(passive(:));
    if numel(pk) < nst, pk(end+1:nst) = false; end
    cs = [0; cumsum(double(pk(1:nst)))];
    i  = (1:(nst-m+1))';
    ok = (cs(i+m) - cs(i)) == m;
    i  = i(ok);
    if isempty(i), ss = []; return; end
    ss = sqrt((x(i+m)-x(i)).^2 + (y(i+m)-y(i)).^2);
end

function [nus, sigM] = nusFor(D, sigLoc, m, beta)
%NUSFOR  Drift-to-noise ratio of each mixture component at lag m.
%   v      = beta * sigma1,  sigma1 = sqrt(2D + 2 sigma_loc^2)
%   sigM   = sqrt(2 D m + 2 sigma_loc^2)     (noise does not accumulate)
%   nu     = m v / sigM                      (drift does)
%
%   The speed grid is anchored to sigma1 (the real lag-1 noise scale), NOT to
%   sqrt(2D) as in v5. When D dominates the two are identical, so nothing
%   changes for freely diffusing particles. They differ when localisation
%   noise dominates, and there the old form was degenerate: a lysosome that
%   is nearly immobile while paused gets D -> 0, so v = beta*sqrt(2D) -> 0
%   and EVERY active state collapses onto the passive one. Measured on real
%   HepG2 traces, those tracks returned P(active) pinned at ~0.25 no matter
%   how fast the run was - rho of 4.2 scored the same as rho of 1.2. Anchoring
%   to sigma1 keeps the grid finite and physical in that limit.
    sigM = sqrt(2*D*m + 2*sigLoc^2);
    sig1 = sqrt(2*D   + 2*sigLoc^2);
    v    = beta(:)' * sig1;
    nus  = m * v / max(sigM, 1e-300);
end

function L = emissionLogLik(ss, c, vc, sigM, nus)
%EMISSIONLOGLIK  (n, K+1) log-emissions.
%   Column 1  : passive, Rayleigh(1) in rho and uniform turning angle
%   Column j+1: active,  Rice(nu_j,1) in rho and vonMises(kappa_j) in angle
%
%   The rho*exp(-rho^2/2) factor is common to both hypotheses and is dropped,
%   which is why the passive column is identically zero. The sqrt(1-c^2)
%   Jacobian of the turning angle cancels the same way, leaving the clean
%   kappa*c - log I0(kappa) term.
    rho = ss(:) / max(sigM, 1e-300);
    K   = numel(nus);
    L   = zeros(numel(rho), K+1);
    kap = kappaFromRbar(meanCosDir(nus).^2);   % E[cos turn] = E[cos phi]^2
    for j = 1:K
        ang = zeros(numel(rho),1);
        ang(vc) = kap(j)*c(vc) - logI0(kap(j));
        L(:,j+1) = logI0(rho*nus(j)) - 0.5*nus(j)^2 + ang;
    end
end

function [gam, xi] = fwdBwd(L, logA, logpi)
%FWDBWD  Log-space forward-backward.
    [n, S] = size(L);
    la = zeros(n,S);
    la(1,:) = logpi + L(1,:);
    for t = 2:n
        mm = la(t-1,:)' + logA;         % S x S
        mx = max(mm, [], 1);
        la(t,:) = mx + log(sum(exp(mm - mx), 1)) + L(t,:);
    end
    lb = zeros(n,S);
    for t = n-1:-1:1
        mm = logA + L(t+1,:) + lb(t+1,:);
        mx = max(mm, [], 2);
        lb(t,:) = (mx + log(sum(exp(mm - mx), 2)))';
    end
    mxE = max(la(n,:));
    ll  = mxE + log(sum(exp(la(n,:) - mxE)));

    g   = la + lb - ll;
    g   = g - max(g, [], 2);
    gam = exp(g);
    gam = gam ./ sum(gam, 2);

    if nargout > 1
        xi = zeros(S,S);
        for t = 1:n-1
            xi = xi + exp(la(t,:)' + logA + L(t+1,:) + lb(t+1,:) - ll);
        end
    end
end

function v = logI0(z)
%LOGI0  log I0(z), overflow-safe via the scaled Bessel function.
    z = abs(z);
    v = log(max(besseli(0, z, 1), realmin)) + z;
end

function mc = meanCosDir(nu)
%MEANCOSDIR  E[cos(angle between a step and the drift)] for N((nu,0), I).
%   Exact: sqrt(2 pi)/4 * nu * exp(-z) * (I0(z) + I1(z)),  z = nu^2/4.
%   (Verified against 4e6-sample Monte Carlo to 5 decimal places.)
    z  = (nu(:)').^2 / 4;
    mc = min(sqrt(2*pi)/4 .* nu(:)' .* (besseli(0,z,1) + besseli(1,z,1)), 0.999999);
end

function k = kappaFromRbar(r)
%KAPPAFROMRBAR  Invert the von Mises mean resultant length (Fisher's approx).
    r = min(max(r, 1e-6), 0.999);
    k = zeros(size(r));
    lo = r < 0.53;
    md = ~lo & r < 0.85;
    hi = ~lo & ~md;
    k(lo) = 2*r(lo) + r(lo).^3 + 5*r(lo).^5/6;
    k(md) = -0.4 + 1.39*r(md) + 0.43./(1 - r(md));
    k(hi) = 1 ./ (r(hi).^3 - 4*r(hi).^2 + 3*r(hi) + 1e-12);
    k = min(max(k, 0.01), 60);
end


%% ======================================================================
%  HELPER FUNCTIONS
%% ======================================================================

function msd = computeMSD(x, y)
    N      = numel(x);
    maxLag = max(1, floor(N/4));
    msd    = zeros(maxLag,2);
    for lag = 1:maxLag
        dr2        = (x(lag+1:end)-x(1:end-lag)).^2 + ...
                     (y(lag+1:end)-y(1:end-lag)).^2;
        msd(lag,:) = [lag, mean(dr2)];
    end
end

% -----------------------------------------------------------------------

function runs = findRuns(mask)
    mask   = logical(mask(:));
    d      = diff([false; mask; false]);
    starts = find(d ==  1);
    ends   = find(d == -1) - 1;
    runs   = [starts, ends];
end

% -----------------------------------------------------------------------

function mask = removeShortRuns(mask, minLen)
    mask = logical(mask(:));
    d      = diff([0; mask; 0]);
    starts = find(d ==  1);
    ends   = find(d == -1) - 1;
    for k = 1:numel(starts)
        if (ends(k) - starts(k) + 1) < minLen
            mask(starts(k):ends(k)) = 0;
        end
    end
end

% -----------------------------------------------------------------------


%% ======================================================================
%  FIGURE HELPERS
%% ======================================================================

function cmap = traceColormap(colLow, colHigh)
%TRACECOLORMAP  blue -> light grey -> orange, as used in the paper figure.
    mid  = [0.86 0.86 0.86];
    t    = linspace(0,1,128)';
    cmap = [colLow + t.*(mid - colLow); mid + t.*(colHigh - mid)];
end


function d = ensureDir(d)
%ENSUREDIR  Create a folder and verify it can actually be written to.
%   exportgraphics reports "PNG library failed: Could not open file" when the
%   target is missing or read-only (OneDrive placeholders do this), which looks
%   like a plotting bug but is not.
    if ~isfolder(d)
        [ok, msg] = mkdir(d);
        if ~ok, error('Cannot create %s (%s)', d, msg); end
    end
    probe = fullfile(d, '.write_probe');
    fid = fopen(probe, 'w');
    if fid < 0, error('Folder is not writable: %s', d); end
    fclose(fid);  delete(probe);
end


function saveTraceFig(Fig, baseName, dpi, alsoSvg)
%SAVETRACEFIG  Write one figure as PNG, optionally also as SVG. Never fatal.
    drawnow;
    try
        exportgraphics(Fig, [baseName '.png'], 'Resolution', dpi, ...
                       'BackgroundColor', 'white');
    catch
        try
            print(Fig, '-dpng', sprintf('-r%d', dpi), [baseName '.png']);
        catch ME
            warning('Could not write %s.png: %s', baseName, ME.message);
        end
    end
    if alsoSvg == 1
        try
            print(Fig, '-dsvg', '-painters', [baseName '.svg']);
        catch ME
            warning('Could not write %s.svg: %s', baseName, ME.message);
        end
    end
end
