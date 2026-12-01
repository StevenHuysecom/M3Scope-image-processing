classdef Microrheology < handle
    %CALCMSD Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        raw
        info
        Movies
    end
    
    methods
        function obj = Microrheology(raw, info)
            obj.raw  = raw;
            obj.info = info;
        end
        
        function setMovies(obj)
             MainFolder = dir(obj.raw.FilePath);
             disp('Unpacking movie folders')
             n = 0;
             for j = 3 : size(MainFolder,1)
                 if MainFolder(j).isdir == 1
                     try
                         n = n+1;
                         Path = append(MainFolder(j).folder, filesep, MainFolder(j).name);
                         if contains(obj.info.Experiment, 'Rotational')
                             Movie = MicrorheologyAnalysis.RotationalTracking(Path, obj.info);
                         else
                             Movie = MicrorheologyAnalysis.TranslationalTracking(Path, obj.info);
                         end
                         obj.Movies.(append("Movie", num2str(n))) = Movie;
                     catch
                     end
                 end
             end
        end

        function RunAnalysis(obj)
             Movies = fieldnames(obj.Movies);
             
             if strcmp(obj.info.Experiment, "Dual color tracking")
                 LoopMax = 2;
             else
                 LoopMax = 1;
             end

             for loop = 1:LoopMax
                 for j = 1 : size(Movies, 1)
                     try
                         CurrentMovie = obj.Movies.(Movies{j});
                         if strcmp(obj.info.Experiment, "Rotational Tracking")
                            CurrentMovie.LoadTraces(obj.info.FilenameRaw);
                            CurrentMovie.Analysis;
                         elseif strcmp(obj.info.Experiment, "Dual color tracking")
                            Radius = obj.info.(append("Radius", num2str(loop)));
                            FileName = append(obj.info.FilenameRaw, num2str(loop));
                            CurrentMovie.LoadTraces(FileName);
                            if strcmp(obj.info.StepsizeAnalysis, 'on')
                                CurrentMovie.CalculateStepsizes(loop);
                                CurrentMovie.FitDiffPopulations(loop);
                                if ~isnan(obj.info.CutTraces)
                                    [ResultsTrend, FitRes] = CurrentMovie.FitPopulationFractions(loop);
                                    Results{j,1} = FitRes;
                                    Results{j,2} = CurrentMovie.ResultsStepsize.Fit;
                                end
                            else
                                CurrentMovie.TracesAnalysis(Radius, loop);
                            end
                         else
                             Radius = obj.info.Radius1;
                             FileName = append(obj.info.FilenameRaw, "1");
                             CurrentMovie.LoadTraces(FileName);
                             if strcmp(obj.info.StepsizeAnalysis, 'on')
                                CurrentMovie.CalculateStepsizes(1);
                                CurrentMovie.FitDiffPopulations(1);
                                if ~isnan(obj.info.CutTraces)
                                    [ResultsTrend, FitRes] = CurrentMovie.FitPopulationFractions(1);
                                    Results{j,1} = FitRes;
                                    Results{j,2} = CurrentMovie.ResultsStepsize.Fit;
                                end
                             else
                                CurrentMovie.TracesAnalysis(Radius, 1);
                             end
                             CurrentMovie.PlotTrends;
                             if ~isnan(obj.info.CutTraces)
                                 CurrentMovie.PlotDistributions(1);
                             end
                         end  
                     catch
                         disp("fail");
                     end
                     close all
                 end
    
                 try
                     allTimes = [];
                     for i = 1:size(Results, 1)
                         allTimes = [allTimes; Results{i,1}(:,1)];
                     end
                     allTimes = unique(round(allTimes,1));  % sorted unique timepoints
    
                     nTimes = length(allTimes);
                     alignedMatrix = NaN(nTimes, 6);  % col 1 = time, cols 2-6 = samples
                     alignedMatrix(:,1) = allTimes;
                     BigTrend = [];
    
                     for i = 1:size(Results, 1)
                         t = round(Results{i,1}(:,1), 1);   % round timepoints to 1 decimal
                         d = Results{i,1}(:,2);             % diffusion values for this sample
                     
                         for k = 1:nTimes
                             binCenter = allTimes(k);
                             inBin = abs(t - binCenter) < 0.05;
                             if any(inBin)
                                 alignedMatrix(k, i+1) = mean(d(inBin));
                             end
                         end
                        BigTrend(i, 1:5) = table2array(Results{i,2}(1, 1:5));
                     end
                     DiffusionTrend = [alignedMatrix(:,1), mean(alignedMatrix(:,2:end), 2, 'omitnan')];
        
                     FitResultsCh = table(BigTrend(:,1), BigTrend(:,2), BigTrend(:,3), BigTrend(:,4), BigTrend(:,5), Results(:,1), 'VariableNames', {'Base','Height','slope1', 'slope2','Inflection point', 'Diffusion Trend'});
                     % FileNameSave = append(obj.raw.FilePath, filesep, 'FitResultsCh', num2str(loop), '.mat');
                     % save(FileNameSave, "FitResultsCh")
    
                     FinalResults.Fitting = FitResultsCh;
                     FinalResults.DiffTrend = DiffusionTrend;
        
                     save(append(obj.raw.FilePath, filesep, 'ResCalcMSD', num2str(loop), '.mat'), 'FinalResults');
                 catch
                     disp('Problem with putting data together from videos in one folder');
                 end
            end
        end
    end
end
