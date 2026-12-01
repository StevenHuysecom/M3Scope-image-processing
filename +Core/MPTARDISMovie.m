classdef MPTARDISMovie < Core.MPLocMovie
    %MPTARDISMOVIE Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        TARDISResults
    end
    
    methods
        function obj = MPTARDISMovie(raw, MPCal, info, SRCal, zCal, q)
             obj  = obj@Core.MPLocMovie(raw,MPCal,info,SRCal,zCal, q);
             
        end
        
        function results = runTARDISanalysis(obj)
            settings = TARDISanalysis.GenerateTARDISsettings();
 
            settings.frame_time       = obj.info.tardisParam.frametime;               
            settings.loc_unc          = obj.info.tardisParam.locUncertainty;          
            settings.populations      = obj.info.tardisParam.populations;             
            settings.AutoChoosePop    = obj.info.tardisParam.autoChoosePop;           
            settings.frame_dist_BG    = obj.info.tardisParam.frameDistBg;             
            settings.dt_arr           = obj.info.tardisParam.frameDistSign;           
            settings.performsecondfit = obj.info.tardisParam.performLMEFit;           
             
            % Keep the visibility flags consistent with debug, as TARDIS expects
            settings.vis      = settings.debug;
            settings.fitvisHO = settings.debug;
            settings.visualisationMLEIntFit = double(1);
             
            %% --- 3. Resolve the localisation data -----------------------------------             
            pixelSize_nm = obj.info.PxSize;
            LocList = obj.particles.SRList;
            FrameList = [];
            FrameList(:,1) = [1:obj.info.tardisParam.rollingWindow:LocList.t(end)-obj.info.tardisParam.rollingWindow]';
            FrameList(:,2) = [obj.info.tardisParam.rollingWindow:obj.info.tardisParam.rollingWindow:LocList.t(end)-1]';

            if obj.info.tardisParam.rollingWindow == 0
                FrameList = [1,LocList.t(end)];
            end

            h = waitbar(0, 'initializing');
            for i = 1:size(FrameList, 1)
                waitbar(i./size(FrameList, 1), h, 'Calculating diffusion by TARDIS')
                poslist = [];
                CurrPosList = [];
                CurrPosList = LocList(and(LocList.t >= FrameList(i,1), LocList.t <= FrameList(i,2)), :);
                CurrPosList.t = CurrPosList.t - (FrameList(i,1)-1);
                [poslist] = TARDISanalysis.poslistFromSRLocPos(CurrPosList, pixelSize_nm);
                 
                %% --- 4. Run TARDIS ------------------------------------------------------
                failed = false;
                failReason = '';
                try
                    logText = evalc([ ...
                        '[parameters, parametersCI, paramEsts, HOfitCI, tottime, time, bgarr, truthoffsetpartial, ' ...
                        'Visualisation_HO_outputCell, Visualisation_FF_outputCell, anaDDAvisInfoHO, anaDDAvisInfoFF, ' ...
                        'JDonlydata, SwiftParameters, MHTparameters] = ' ...
                        'TARDISanalysis.TARDIS(poslist, settings);']);
                    disp(logText);   % keep the normal console output
                    if contains(logText, 'CHANGED MLE FIT STARTING PARAMS')
                        failed = true;
                        failReason = 'Start parameters clamped to bounds - particles likely too slow (intra-particle signal at BG lags).';
                    end
                catch ME
                    failed = true;
                    failReason = ME.message;
                end
                if failed
                    warning('runTARDISanalysis:fitUnreliable', '%s', failReason);
                    [parameters, parametersCI, paramEsts, HOfitCI, tottime, time, bgarr, ...
                     truthoffsetpartial, Visualisation_HO_outputCell, Visualisation_FF_outputCell, ...
                     anaDDAvisInfoHO, anaDDAvisInfoFF, JDonlydata, SwiftParameters, MHTparameters] = deal(NaN);
                    stepDist = NaN(1, 50);
                else
                    %% --- 5. Collect the results ---------------------------------------------
                    HO = Visualisation_HO_outputCell;
                    FF = Visualisation_FF_outputCell;
                    edges   = linspace(0, 3*10^(-6), 51);   % 50 bins
                    centres = sqrt(edges(1:end-1) .* edges(2:end));  

                    r    = FF.FFparameters(end);
                    nSig = histcounts(FF.JDarrSignalCell{1}, edges);
                    nBG  = histcounts(HO.JDarrBG,            edges);

                    pSig = nSig ./ sum(nSig);
                    pInt = nBG  ./ sum(nBG);

                    pIntra = (pSig - r*pInt) ./ (1 - r);
                    stepDistribution = pIntra;
                    stepDistribution(stepDistribution < 0) = 0;
                    stepDistribution = stepDistribution./max(stepDistribution);
                end
                results.D_distribution(i,:)         = [FrameList(i,1),stepDistribution];
                if size(parameters, 2) == 4
                    results.D_um2s(i,1)             = parameters(1,1);
                    results.D_um2s(i,2)             = NaN;
                    results.D_um2s(i,3)             = NaN;
                elseif size(parameters, 2) == 6
                    results.D_um2s(i,1)             = parameters(1,1);
                    results.D_um2s(i,2)             = parameters(1,2);
                    results.D_um2s(i,3)             = parameters(1,23);
                end
                results.tottime(i,1)                = tottime;
                results.time(i,1)                   = time;
                results.failed(i,:)                 = failed; 

                if failed
                    break
                end
                %% --- 6. Optional figures ------------------------------------------------
                % if visualise
                %     TARDISanalysis.runVisualisations(results);
                % end
            end
            close(h)
            results.D_distribution_centres          = centres;
            obj.TARDISResults                       = results;
            FilePath = append(obj.raw.movInfo.Path, filesep, "TARDISResults.mat");
            save(FilePath, "results");

            Fig = figure();
            imagesc(results.D_distribution(:, 2:end));
            title('Normalized distribution of stepsizes TARDIS')
            ylabel('Frame')
            saveas(Fig, append(obj.raw.movInfo.Path, filesep, 'StepsizeDistributionTARDIS.png'))
            saveas(Fig, append(obj.raw.movInfo.Path, filesep, 'StepsizeDistributionTARDIS.svg'))
        end
    end
end

