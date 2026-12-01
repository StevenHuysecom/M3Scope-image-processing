classdef MultiModalExperiment < handle
    %MULTIMODALEXPERIMENT 
    %Class made to combine multiple channels. Take the info, calibrate both
    %channels, create right objects for every channel and later on combine
    %info and process data when needed
    
    properties
        path
        ext
        MoviesCh1
        MoviesCh2
        cal2D
        info
        info1
        info2
        ZCal
        SRCal
        SRCal2
        traces3D
        traces3Dcommon
        MSD
    end
    
    methods
        function obj = MultiModalExperiment(folder2Data,cal2D,info, info1, info2,SRCalPath,zCalPath, varargin)
            obj.path = folder2Data.path;
            obj.ext  = folder2Data.ext;
            obj.info = info;
            obj.info1 = info1;
            obj.info2 = info2;
            obj.cal2D = cal2D;
            obj.ZCal = zCalPath;
            obj.SRCal = SRCalPath; 

            if strcmp(obj.info.Channel1, 'Translational Tracking')
                obj.MoviesCh1 = Core.TrackingExperimentRotational(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 1, obj.info1);
            elseif strcmp(obj.info.Channel1, 'Rotational Tracking')
                obj.MoviesCh1 = Core.TrackingExperimentRotational(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 1, obj.info1);
            elseif strcmp(obj.info.Channel1, 'Phase')
                obj.MoviesCh1 = Core.PhaseExperiment(folder2Data, obj.cal2D, obj.info, obj.info1);
            elseif strcmp(obj.info.Channel1, 'Segmentation')
                obj.MoviesCh1 = Core.SegmentExperiment(folder2Data, obj.cal2D, obj.info, obj.info1);
            elseif strcmp(obj.info.Channel1, 'DDM')
                obj.MoviesCh1 = Core.DDMExperiment(folder2Data, obj.cal2D, obj.info, obj.info1);
            elseif strcmp(obj.info.Channel1, 'TICS')
                obj.MoviesCh1 = Core.TICSExperiment(folder2Data, obj.cal2D, obj.info, obj.info1);
            elseif strcmp(obj.info.Channel1, 'TARDIS')
                obj.MoviesCh1 = Core.TARDISExperiment(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 1, obj.info1);
            end

            if obj.info.multiModal == 1
                if strcmp(obj.info.Channel2, 'Translational Tracking')
                    obj.MoviesCh2 = Core.TrackingExperimentRotational(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 2, obj.info2);
                elseif strcmp(obj.info.Channel2, 'Rotational Tracking')
                    obj.MoviesCh2 = Core.TrackingExperimentRotational(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 2, obj.info2);
                elseif strcmp(obj.info.Channel2, 'Phase')
                    obj.MoviesCh2 = Core.PhaseExperiment(folder2Data, obj.cal2D, obj.info, obj.info2);
                elseif strcmp(obj.info.Channel2, 'Segmentation')
                    obj.MoviesCh2 = Core.SegmentExperiment(folder2Data, obj.cal2D, obj.info, obj.info2);
                elseif strcmp(obj.info.Channel2, 'DDM')
                    obj.MoviesCh2 = Core.DDMExperiment(folder2Data, obj.cal2D, obj.info, obj.info2);
                elseif strcmp(obj.info.Channel2, 'TICS')
                    obj.MoviesCh1 = Core.TICSExperiment(folder2Data, obj.cal2D, obj.info, obj.info2);
                elseif strcmp(obj.info.Channel2, 'TARDIS')
                    obj.MoviesCh1 = Core.TARDISExperiment(folder2Data, obj.cal2D, obj.info, obj.SRCal.path, obj.ZCal.path, 2, obj.info2);
                end
            end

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

        function set.SRCal(obj,SRCal)
            if isempty(SRCal)
                obj.SRCal.cal = SRCal;
                obj.SRCal.path = SRCal;
            else
                assert(isfolder(SRCal), 'The given path is not a folder');
               
                for q = 1:2
                %Check Given path
                    [file2Analyze] = Core.Movie.getFileInPath(SRCal,append('SRCalibration', num2str(q), '.mat'));
    
                    if isempty(file2Analyze)
                        error('No SR calibration file found in the given folder');
                    else
                        fileName = [file2Analyze.folder filesep file2Analyze.name];
                        cal = load(fileName);
                        field = fieldnames(cal);
                        cal = cal.(field{1});
                        assert(and(isstruct(cal), and(isfield(cal,'trans'),isfield(cal,'rot'))),...
                            'SR calibration is supposed to be a struct with 2 fields');
    
                        if q == 1
                            obj.SRCal.cal = cal;
                            obj.SRCal.path = SRCal;
                        elseif q == 2
                            obj.SRCal2.cal = cal;
                            obj.SRCal2.path = SRCal;
                        end
                    end
                end
            end
            
        end

         function set.ZCal(obj,zCal)
            if isempty(zCal)
                obj.ZCal.cal = zCal;
                obj.ZCal.path = zCal;
            else
                assert(isfolder(zCal), 'The given path is not a folder');

                %Check Given path
                [file2Analyze] = Core.Movie.getFileInPath(zCal,'zCalibration.mat');

                if isempty(file2Analyze)
                    error('No z calibration file found in the given folder');
                else
                    fileName = [file2Analyze.folder filesep file2Analyze.name];
                    cal = load(fileName);
                    field = fieldnames(cal);
                    cal = cal.(field{1});
                    assert(isstruct(cal),'zCalibration is supposed to be in cells format');
                    assert(and(isfield(cal,'fitZParam'),isfield(cal,'calib')),...
                        'Something is wrong in the fields of your Z calibration');

                    obj.ZCal.cal = cal;
                    obj.ZCal.path = zCal;
                end
            end    
         end


         function RetrieveMovies(obj)
            %we get the zCalibration directory
            folder2Mov = dir(obj.path);
            folder2Mov = folder2Mov(cell2mat({folder2Mov.isdir}));
            %loop through the content of the directory

            %Load the movies for planes 1-8
            for i = 3:size(folder2Mov,1)
                %Check if the directory
                try
                    folderPath = [folder2Mov(i).folder filesep folder2Mov(i).name];
    
                    file2Analyze = Core.Movie.getFileInPath(folderPath,obj.ext);
                   
                    if ~isempty(file2Analyze)
                        
                        % obj.info.multiModal = 1;
                        count = 0;
                        count = count+1;
                        file.path = file2Analyze.folder;
                        file.ext  = obj.ext;
    
                        tmp = Core.MPMovie(file , obj.cal2D, obj.info);                  
                        if count == 1
                            tmp.giveInfo;
                        else
                            tmp.info = obj.trackMovies.(['mov' num2str(1)]).getInfo; 
                        end
                        if strcmp(obj.info.Dimension, '3D')
                            tmp.calibrate;
                        elseif strcmp(obj.info.Dimension, '2D')
                            tmp.calibrate2DMovie;
                        end
    
                        if strcmp(obj.info.Channel1, 'Rotational Tracking')
                            Movie1 = Core.MPTrackingMovieRotational(file , obj.MoviesCh1.cal2D, obj.MoviesCh1.info, obj.MoviesCh1.SRCal.path, obj.MoviesCh1.ZCal.path, 1);
                            Movie1.calibrated = tmp.calibrated{1,1};    
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.trackMovies.(['mov' num2str(1)]).getInfo; 
                            end
                            obj.MoviesCh1.trackMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'Translational Tracking')
                            Movie1 = Core.MPTrackingMovieRotational(file , obj.MoviesCh1.cal2D, obj.MoviesCh1.info, obj.MoviesCh1.SRCal.path, obj.MoviesCh1.ZCal.path, 1);
                            Movie1.calibrated = tmp.calibrated{1,1};    
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.trackMovies.(['mov' num2str(1)]).getInfo; 
                            end
                            obj.MoviesCh1.trackMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'Phase')
                            Movie1 = Core.MPPhaseMovie(file , obj.MoviesCh1.cal2D, obj.MoviesCh1.info);
                            Movie1.calibrated = tmp.calibrated{1,1};    
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.PhaseMovies.(['mov' num2str(1)]).getInfo; 
                            end
                            obj.MoviesCh1.PhaseMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'Segmentation')
                            Movie1 = Core.MPSegmentMovie(file , obj.MoviesCh1.cal2D, obj.MoviesCh1.info);
                            Movie1.calibrated = tmp.calibrated{1,1};    
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.SegmentMovies.(['mov' num2str(1)]).getInfo; 
                            end
                            obj.MoviesCh1.SegmentMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'DDM')
                            Movie1 = Core.MPDDMMovie(file, obj.MoviesCh1.cal2D, obj.MoviesCh1.info);
                            Movie1.calibrated = tmp.calibrated{1,1};
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.DDMMovies.(['mov', num2str(1)]).getInfo;
                            end
                            obj.MoviesCh1.DDMMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'TICS')
                            Movie1 = Core.MPTICSMovie(file, obj.MoviesCh1.cal2D, obj.MoviesCh1.info);
                            Movie1.calibrated = tmp.calibrated{1,1};
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.TICSMovies.(['mov', num2str(1)]).getInfo;
                            end
                            obj.MoviesCh1.TICSMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie1;
                        elseif strcmp(obj.info.Channel1, 'TARDIS')
                            Movie1 = Core.MPTARDISMovie(file , obj.MoviesCh1.cal2D, obj.MoviesCh1.info, obj.MoviesCh1.SRCal.path, obj.MoviesCh1.ZCal.path, 1);
                            Movie1.calibrated = tmp.calibrated{1,1};
                            if count == 1
                                Movie1.giveInfo;
                            else
                                Movie1.info = obj.MoviesCh1.TARDISMovies.(['mov', num2str(1)]).getInfo;
                            end
                            obj.MoviesCh1.TARDISMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie1;
                        end
    
                        if obj.info.multiModal == 1
                            if strcmp(obj.info.Channel2, 'Rotational Tracking')
                                Movie2 = Core.MPTrackingMovieRotational(file , obj.MoviesCh2.cal2D, obj.MoviesCh2.info, obj.MoviesCh2.SRCal.path, obj.MoviesCh2.ZCal.path, 1);
                                Movie2.calibrated = tmp.calibrated{1,2};
                                if count == 1
                                    Movie2.giveInfo;
                                else
                                    Movie2.info = obj.MoviesCh1.trackMovies.(['mov' num2str(1)]).getInfo; 
                                end
                                obj.MoviesCh2.trackMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'Translational Tracking')
                                Movie2 = Core.MPTrackingMovieRotational(file , obj.MoviesCh2.cal2D, obj.MoviesCh2.info, obj.MoviesCh2.SRCal.path, obj.MoviesCh2.ZCal.path, 1);
                                Movie2.calibrated = tmp.calibrated{1,2};    
                                if count == 1
                                    Movie2.giveInfo;
                                else
                                    Movie2.info = obj.MoviesCh2.trackMovies.(['mov' num2str(1)]).getInfo; 
                                end
                                obj.MoviesCh2.trackMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'Phase')
                                Movie2 = Core.MPPhaseMovie(file , obj.MoviesCh2.cal2D, obj.MoviesCh2.info);
                                Movie2.calibrated = tmp.calibrated{1,2};    
                                if count == 1
                                    Movie2.giveInfo;
                                else
                                    Movie2.info = obj.MoviesCh2.PhaseMovies.(['mov' num2str(1)]).getInfo; 
                                end
                                obj.MoviesCh2.PhaseMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'Segmentation')
                                Movie2 = Core.MPSegmentMovie(file , obj.MoviesCh2.cal2D, obj.MoviesCh2.info);
                                Movie2.calibrated = tmp.calibrated{1,2};    
                                if count == 1
                                    Movie2.giveInfo;
                                else
                                    Movie2.info = obj.MoviesCh2.SegmentMovies.(['mov' num2str(1)]).getInfo; 
                                end
                                obj.MoviesCh2.SegmentMovies.(['mov' num2str(((i-2)*2)-1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'DDM')
                                Movie2 = Core.MPDDMMovie(file, obj.MoviesCh2.cal2D, obj.MoviesCh2.info);
                                Movie2.calibrated = tmp.calibrated{1,2};
                                if count == 1
                                    Movie1.giveInfo;
                                else
                                    Movie1.info = obj.MoviesCh2.DDMMovies.(['mov', num2str(1)]).getInfo;
                                end
                                obj.MoviesCh2.DDMMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'TICS')
                                Movie2 = Core.MPTICSMovie(file, obj.MoviesCh2.cal2D, obj.MoviesCh2.info);
                                Movie2.calibrated = tmp.calibrated{1,2};
                                if count == 1
                                    Movie1.giveInfo;
                                else
                                    Movie1.info = obj.MoviesCh2.TICSMovies.(['mov', num2str(1)]).getInfo;
                                end
                                obj.MoviesCh2.TICSMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie2;
                            elseif strcmp(obj.info.Channel2, 'TARDIS')
                                Movie2 = Core.MPTARDISMovie(file , obj.MoviesCh2.cal2D, obj.MoviesCh2.info, obj.MoviesCh2.SRCal.path, obj.MoviesCh2.ZCal.path, 1);
                                Movie2.calibrated = tmp.calibrated{1,2};
                                if count == 1
                                    Movie1.giveInfo;
                                else
                                    Movie1.info = obj.MoviesCh2.TARDISMovies.(['mov', num2str(1)]).getInfo;
                                end
                                obj.MoviesCh2.TARDISMovies.(['mov', num2str(((i-2)*2) -1)]) = Movie2;
                            end
                        end
    
                    else
                        
                        warning([folder2Mov(i).folder filesep folder2Mov(i).name ' did not contain any ' obj.ext ' file and is therefore ignored']);
                        
                    end
                catch
                    disp(append('Could not load movie ', [folder2Mov(i).folder filesep folder2Mov(i).name]));
                end                
            end   

            if ~strcmp(obj.info.drawROI, 'off')
               
                f = waitbar(0, "initializing");
                for i = 3:size(folder2Mov,1)
                    waitbar(i./size(folder2Mov,1), f, append("Calculating ROI - movie ", num2str(i-2), ' out of ', num2str(size(folder2Mov,1)-2)));
                    try
                        % if exist(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'ROI.mat'))
                        %     disp('ROI already applied - if you want to redo, please remove calibration folders and run again')
                        %     LoadMask = load(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'ROI.mat'));
                        %     FieldNamesMask = fieldnames(LoadMask);
                        %     mask{i,1} = LoadMask.(FieldNamesMask{1});
                        % else
                        if strcmp(obj.info.drawROI, 'SegmentCytoPlasm')
                            Folder1 = dir(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'calibrated1'));
                            idx1 = find(contains({Folder1.name}, '.tif'));
                            Frame = Load.Movie.tif.getFrame(append(Folder1(idx1).folder, filesep, Folder1(idx1).name),1:450);
                            [mask{i,1}, prob, info] = CytosolSegNet.segmentCytosol(double(Frame), 'D:\Data Hannah\CytosolSegNet\cytosolNet.mat', 'ShowOverlay', true);
                            MaskToSave = mask{i, 1};
                            save(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'ROI.mat'), "MaskToSave");
                        else
                            if strcmp(obj.info.drawROI, 'channel1')
                                Folder1 = dir(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'calibrated1'));
                                idx1 = find(contains({Folder1.name}, '.tif'));
                                Frame = Load.Movie.tif.getFrame(append(Folder1(idx1).folder, filesep, Folder1(idx1).name),obj.info.TestFrame);
                                if strcmp(obj.info.Channel1, 'Segmentation')
                                    Dilation = obj.info1.GlobalBgCorr;
                                else
                                    Dilation = 5;
                                end
                            elseif strcmp(obj.info.drawROI, 'channel2')
                                Folder2 = dir(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'calibrated2'));
                                idx2 = find(contains({Folder2.name}, '.tif'));
                                Frame = Load.Movie.tif.getFrame(append(Folder2(idx2).folder, filesep, Folder2(idx2).name),obj.info.TestFrame);
                                if strcmp(obj.info.Channel2, 'Segmentation')
                                    Dilation = obj.info2.GlobalBgCorr;
                                else
                                    Dilation = 5;
                                end
                            else
                                error('Did not specify channel to draw ROI on');
                            end 
        
 
                            f = figure;
                            imagesc(double(Frame))
                            colormap("gray");
                            axis image
                            title(append(folder2Mov(i).name, ' - Frame ', num2str(obj.info.TestFrame)));
                            ax = gca;
                            
                            combinedMask = false(size(Frame, 1), size(Frame, 2));
                            nContours = 0;
                            
                            keepGoing = true;
                            while keepGoing
                                h = drawfreehand(ax, 'Closed', true);
                                if isvalid(h) && ~isempty(h.Position)
                                    combinedMask = xor(combinedMask, createMask(h));
                                    nContours = nContours + 1;
                                end
                                choice = questdlg( ...
                                    sprintf('%d contour(s) drawn so far.', nContours), ...
                                    'Multiple ROI', 'Draw another', 'OK', 'OK');
                                keepGoing = strcmp(choice, 'Draw another');
                            end
                            
                            close(f)
                            
                            se = strel('disk', Dilation);
                            mask{i, 1} = imdilate(combinedMask, se);
                            MaskToSave = mask{i, 1};
                            save(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'ROI.mat'), "MaskToSave");
                        end
                    catch
                        disp(append("Failed to draw ROI on movie ", num2str(i-2), ' out of ', num2str(size(folder2Mov,1)-2)));
                    end
                end
                close(f)

                if exist('mask', 'var')
                    % Filename = append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'ROI.mat');
                    % save(Filename, "mask");  
    
                    f = waitbar(0, "initializing");
                    for i = 3:size(folder2Mov,1)
                        try
                            Folder1 = dir(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'calibrated1'));
                            idx1 = find(contains({Folder1.name}, '.tif'));
                            t1 = Tiff(append(Folder1(idx1).folder, filesep, Folder1(idx1).name), 'r+');

                            if obj.info.multiModal == 1
                                Folder2 = dir(append(folder2Mov(i).folder, filesep, folder2Mov(i).name, filesep, 'calibrated2'));
                                idx2 = find(contains({Folder2.name}, '.tif'));
                                t2 = Tiff(append(Folder2(idx2).folder, filesep, Folder2(idx2).name), 'r+');
                            end
        
                            if strcmp(obj.info.Channel1, 'Segmentation')
                                nFrames1 = obj.MoviesCh1.SegmentMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            elseif strcmp(obj.info.Channel1, 'Phase')
                                nFrames1 = obj.MoviesCh1.PhaseMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            elseif strcmp(obj.info.Channel1, 'DDM')
                                nFrames1 = obj.MoviesCh1.DDMMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            elseif strcmp(obj.info.Channel1, 'TICS')
                                nFrames1 = obj.MoviesCh1.TICSMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            elseif strcmp(obj.info.Channel1, 'TARDIS')
                                nFrames1 = obj.MoviesCh1.TARDISMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            else
                                nFrames1 = obj.MoviesCh1.trackMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                            end
        
                            if obj.info.multiModal == 1
                                if strcmp(obj.info.Channel2, 'Segmentation')
                                    nFrames2 = obj.MoviesCh2.SegmentMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                elseif strcmp(obj.info.Channel2, 'Phase')
                                    nFrames2 = obj.MoviesCh2.PhaseMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                elseif strcmp(obj.info.Channel2, 'DDM')
                                    nFrames2 = obj.MoviesCh2.DDMMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                elseif strcmp(obj.info.Channel2, 'TICS')
                                    nFrames2 = obj.MoviesCh2.TICSMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                elseif strcmp(obj.info.Channel2, 'TARDIS')
                                    nFrames2 = obj.MoviesCh2.TARDISMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                else
                                    nFrames2 = obj.MoviesCh2.trackMovies.(append('mov', num2str(((i-2)*2)-1))).raw.maxFrame;
                                end
            
                                if nFrames1 ~= nFrames2
                                    error('Different number of frames for ch1 and ch2')
                                else
                                    nFrames = nFrames1;
                                end
                            else
                                nFrames = nFrames1;
                            end
        
                            for j = 1:nFrames
                                waitbar(j./nFrames, f, append("Applying ROI - movie ", num2str(i-2), ' out of ', num2str(size(folder2Mov,1)-2)));
                                Frame1 = Load.Movie.tif.getFrame(append(Folder1(idx1).folder, filesep, Folder1(idx1).name),j);
                                Frame1(mask{i,1} == 0) = NaN;
                                t1.setDirectory(j);
                                t1.write(Frame1);

                                if obj.info.multiModal == 1
                                    Frame2 = Load.Movie.tif.getFrame(append(Folder2(idx2).folder, filesep, Folder2(idx2).name),j);
                                    Frame2(mask{i,1} == 0) = NaN;
                                    t2.setDirectory(j);
                                    t2.write(Frame2);   
                                end
                            end
                            t1.close();
                            if obj.info.multiModal == 1
                                t2.close();
                            end
                        catch
                            disp(append("Failed to apply ROI on movie ", num2str(i-2), ' out of ', num2str(size(folder2Mov,1)-2)));
                        end
                    end
                    close(f);             
                end
            end

            if isempty(obj.MoviesCh1)              
               error(['No %s was found for planes 9-16. Please check:\n',...
                   '1) that you gave the correct file extension.\n',...
                   '2) that you gave the path of a folder containing folders containing movies with the given extension'],obj.ext);        

            end
            disp('=======> DONE ! <========')

          end

          function RunAnalysis(obj)
              %% first run channel 1 analysis
              if strcmp(obj.info.Channel1, 'Segmentation')
                    testMov = obj.MoviesCh1.SegmentMovies.mov1;
                    testMov.getSegmentMovie(1, obj.info.TestFrame)
                    obj.MoviesCh1.retrieveSegmentMask(1);
              elseif strcmp(obj.info.Channel1, 'Phase')
                    obj.MoviesCh1.retrievePhaseMask(1);
              elseif strcmp(obj.info.Channel1, 'DDM')
                    obj.MoviesCh1.retrieveDDMMovies(1);
              elseif strcmp(obj.info.Channel1, 'Translational Tracking')
                    frame = obj.info.TestFrame;
                    val2Use = 'bestFocus';
                    obj.MoviesCh1.retrieveTrackData(obj.MoviesCh1.info.detectParam,obj.MoviesCh1.info.trackParam, 1);
                    obj.MoviesCh1.saveData(1);
                    % obj.MoviesCh1.MakeMovie;
              elseif strcmp(obj.info.Channel1, 'Rotational Tracking')
                    frame = obj.info.TestFrame;
                    testMov = obj.MoviesCh1.trackMovies.mov1;
                    testMov2 = obj.MoviesCh2.trackMovies.mov1;
                    testMov.getTransformation(testMov2, frame);
                    testMov.getROIs;
                    testMov2.getROIs;
                    testMov.showCandidate(testMov2, frame);

                    val2Use = 'bestFocus';
                    obj.MoviesCh1.retrieveTrackDataPart1(obj.MoviesCh1.info.detectParam,obj.MoviesCh1.info.trackParam, 1);
                    obj.MoviesCh2.retrieveTrackDataPart1(obj.MoviesCh2.info.detectParam,obj.MoviesCh2.info.trackParam, 2);
                    obj.PartChannelConsolidation(obj.MoviesCh1, obj.MoviesCh2);
                    obj.MoviesCh1.retrieveTrackDataPart2(obj.MoviesCh1.info.trackParam, 1);
                    obj.MoviesCh2.retrieveTrackDataPart2(obj.MoviesCh2.info.trackParam, 2);
                    obj.MoviesCh1.saveData(1);
                    obj.MoviesCh2.saveData(2);

                    obj.ConsolidateChannels3;
                    if obj.info.rotationalCalib == 1
                        obj.RotationalCalibration;
                    end
              elseif strcmp(obj.info.Channel1, 'TICS')
                    obj.MoviesCh1.retrieveTICSData(1);
              elseif strcmp(obj.info.Channel1, 'TARDIS')
                    frame = obj.info.TestFrame;
                    val2Use = 'bestFocus';
                    obj.MoviesCh1.retrieveTARDISData(obj.MoviesCh1.info.detectParam,obj.MoviesCh1.info.tardisParam, 1);
              end

              %%% then run channel 2 analysis
              if obj.info.multiModal == 1
                  if strcmp(obj.info.Channel2, 'Segmentation')
                        obj.MoviesCh2.retrieveSegmentMask(2);
                  elseif strcmp(obj.info.Channel2, 'Phase')
                        obj.MoviesCh2.retrievePhaseMask(2);
                  elseif strcmp(obj.info.Channel2, 'DDM')
                        obj.MoviesCh2.retrieveDDMMovies(2);
                  elseif strcmp(obj.info.Channel2, 'Translational Tracking')
                        val2Use = 'bestFocus';
                        obj.MoviesCh2.retrieveTrackData(obj.MoviesCh2.info.detectParam,obj.MoviesCh2.info.trackParam, 2);
                        obj.MoviesCh2.saveData(2);
                        %obj.MoviesCh2.MakeMovie;
                  elseif strcmp(obj.info.Channel2, 'TICS')
                        obj.MoviesCh1.retrieveTICSData(2);
                  elseif strcmp(obj.info.Channel2, 'TARDIS')
                        val2Use = 'bestFocus';
                        obj.MoviesCh2.retrieveTARDISData(obj.MoviesCh2.info.detectParam,obj.MoviesCh2.info.TARDISParam, 2);
                        obj.MoviesCh2.saveData(2);
                  end
              end

              % if all(ismember({'Phase', 'Translational Tracking'}, {obj.info.Channel1, obj.info.Channel2}))
              %     if strcmp(obj.info1.CalibrateAlpha, 'true')
              %       obj.PhaseCalibrationPerPlane;
              %       %obj.PhaseCalibration;
              %     else
              %       obj.PhaseTracking;
              %     end
              % elseif all(ismember({'Segmentation', 'Translational Tracking'}, {obj.info.Channel1, obj.info.Channel2}))
              %     obj.SegmentTracking;
              % elseif all(ismember({'Translational Tracking', 'Translational Tracking'}, {obj.info.Channel1, obj.info.Channel2}))
              %     obj.CalculateLocError;
              % end
          end

          function retrieveTrackData(obj,detectParam, trackParam)
                %Checking user input
                assert(nargin==3, 'retrieveZCalData expects 2 inputs, 1)detection Parameters, tracking parameter');
                %assert(and(isstruct(detectParam),and(isfield(detectParam,'chi2'),isfield(detectParam,'delta'))),'Detection parameter is expected to be a struct with 2 fields : "chi2"(~threshold for detection) and "delta"(size of window for test)');
                assert(and(isfield(trackParam,'radius'),isfield(trackParam,'memory')),...
                    'Tracking parameter is expected to be a struct with two field "radius" and "memory"')
                fieldsN = fieldnames(obj.trackMovies);
                %Extraction of Data
                nfields = numel(fieldsN);
                allTraces = [];
                for i = 1: nfields
                    
                    disp(['Retrieving data from tracking file ' num2str(i) ' / ' num2str(nfields) ' ...']);
                    currentTrackMov = obj.trackMovies.(fieldsN{i});
                    
                    %Molecule detection
                    % if currentTrackMov.info.rotationalCalib == 0
                        currentTrackMov.findCandidatePos(detectParam);
                    % else
                    % end
                    
                    %SR fitting
                    currentTrackMov.SRLocalizeCandidate(detectParam);
                    refPlane = round(currentTrackMov.calibrated{1,1}.nPlanes/2);
                    rot = true;
                    %apply SRCal
                    currentTrackMov.applySRCal(rot,refPlane);
                    
                    %apply ZCal
                    currentTrackMov.applyZCal;
                    
                    %Plane consolidation
                    frames = 1:currentTrackMov.calibrated{1,1}.nFrames;
                    currentTrackMov.consolidatePlanes(frames,detectParam)
                    
                    %superResolve
                    currentTrackMov.superResolve;
                    
                    %tracking occurs here
                    currentTrackMov.trackParticle(trackParam);
                    
                    [traces] = currentTrackMov.getTraces;
                    for q = 1:length(traces)
                        allTraces = [];
                        fileN = cell(length(traces{q,1}),1);
                        fileN(:,1) = {i};
                   
                        [xStep,xMotor] = currentTrackMov.getXPosMotor;
                        [yStep,yMotor] = currentTrackMov.getYPosMotor;
                        [zSt,zMotor]   = currentTrackMov.getZPosMotor;
        
                        colMot = cell(length(traces{q,1}),1);
                        colMot(:,1) = {xMotor};
                        colStep = cell(length(traces{q,1}),1);
                        colStep(:,1) = {xStep};
        
                        rowMot = cell(length(traces{q,1}),1);
                        rowMot(:,1) = {yMotor};
                        rowStep = cell(length(traces{q,1}),1);
                        rowStep(:,1) = {yStep};
        
                        zMot = cell(length(traces{q,1}),1);
                        zMot(:,1) = {zMotor};
                        zStep = cell(length(traces{q,1}),1);
                        zStep(:,1) = {zSt};
        
                        allTraces = [allTraces; traces{q,1}(:), fileN,colStep,colMot,rowStep,rowMot,zStep,zMot ];
                        obj.traces3D{q,1} = allTraces;
                        obj.traces3D{q,2} = q; 
                    end
                end
                
                
    %             filename = [obj.path filesep 'traces3D.mat'];
    %             save(filename,'allTraces');
                
                
                disp('=================> DONE <===================');
          end

          function PartChannelConsolidation(obj, obj1, obj2)
                %%% Pass the particles that are not detected in the other
                %%% channel. When particles are added in the new channel,
                %%% recalculate their intensity. 
                %%% loop through frames
                %Checking user input
                assert(nargin==3, 'retrieveZCalData expects 3 inputs, 1)main object, object channel 1 and object channel 2');
                fieldsN = fieldnames(obj1.trackMovies);
                %Extraction of Data
                nfields = numel(fieldsN);
                allTraces = [];
                for k = 1: nfields
                    try
                    
                        disp(['Retrieving data from tracking file ' num2str(k) ' / ' num2str(nfields) ' ...']);
                        currentTrackMov1 = obj1.trackMovies.(fieldsN{k});
                        currentTrackMov2 = obj2.trackMovies.(fieldsN{k});
                        tform = load(append(obj1.trackMovies.(fieldsN{1}).raw.movInfo.Path, filesep, 'ChannelTransformations.mat'));
                        tform = tform.transformation;
                        f = waitbar(0, 'Initizalizing');
                        for i = 1:size(currentTrackMov1.particles.List, 2)
                            D = [];
                            matches = [];
                            waitbar(i./size(currentTrackMov1.particles.List, 2), f, 'Consolidating particles in both channels')
                            ParticlesCh1 = currentTrackMov1.particles.List{1,i};
                            ParticlesCh2 = currentTrackMov2.particles.List{1,i};
            
                            %%% Delete particles that are visible in both channels.
                            %%% Those will not be passed to the other channel
                            Coord1 = [];
                            Coord2 = [];
                            for j = 1:size(ParticlesCh1,1)
                                %Coord1(j,:) = table2array(nanmean(ParticlesCh1{j, 1} (:,{'row', 'col'}), 1));
                                Coord1(j,:) = [table2array(nanmean(ParticlesCh1{j, 1} (:,{'col'}), 1)), table2array(nanmean(ParticlesCh1{j, 1} (:,{'row'}), 1))];
                            end
                            for j = 1:size(ParticlesCh2,1)
                                %Coord2(j,:) = table2array(nanmean(ParticlesCh2{j, 1} (:,{'row', 'col'}), 1));
                                Coord2(j,:) = [table2array(nanmean(ParticlesCh2{j, 1} (:,{'col'}), 1)), table2array(nanmean(ParticlesCh2{j, 1} (:,{'row'}), 1))];
                            end
                            if ~or(isempty(Coord2), isempty(Coord1))
                                % Coord2New = Transformation.Coords2toCoords1.b*Coord2*Transformation.Coords2toCoords1.T + Transformation.Coords2toCoords1.c;
                                Coord2New = transformPointsForward(tform, Coord2);
                                D = pdist2(Coord1, Coord2New);
                                [matches, costs] = matchpairs(D, 10);
            
                                PlaneCheck = [];
                                %%%Check if the matched particles have at least a plane in common & if the distance is small:
                                for k = 1:size(matches, 1)
                                    CommonPlanes = intersect(ParticlesCh1{matches(k,1)}.plane, ParticlesCh2{matches(k,2)}.plane);
                                    if numel(CommonPlanes) >= 1
                                        PlaneCheck(k,1) = 1;
                                    else
                                        PlaneCheck(k,1) = 0;
                                    end
                                end
                                matches(PlaneCheck == 0, :) = [];
            
                                %%%Delete particles that have a partner from the lists
                                ToRemove1 = zeros(size(ParticlesCh1, 1),1);
                                ToRemove2 = zeros(size(ParticlesCh2, 1),1);
                                for l = 1:size(matches, 1)
                                    ToRemove1(matches(l,1),1) = 1;
                                    ToRemove2(matches(l,2),1) = 1;
                                end
                                ParticlesCh1 = ParticlesCh1(ToRemove1 == 0);
                                ParticlesCh2 = ParticlesCh2(ToRemove2 == 0);
                            end
            
                            %%% Pass particles from Ch1 to Ch2
                            if ~isempty(ParticlesCh1)
                                ParticlesCh1(cellfun(@isempty, ParticlesCh1)) = [];
                                NewParticlesCh2 = [currentTrackMov2.particles.List{1,i}, cell(size(currentTrackMov2.particles.List{1,i}, 1), 1)];
                                [data] = currentTrackMov2.getFrame(i, 2); % get frame from ch2
                                sig = [currentTrackMov2.info.sigma_px currentTrackMov2.info.sigma_px];
                                for l = 1:size(ParticlesCh1, 1)
                                    CurrentParticle = ParticlesCh1{l, 1};
                                    Coord = [CurrentParticle.col, CurrentParticle.row];
                                    %Coord = Transformation.Coords1toCoords2.b*Coord*Transformation.Coords1toCoords2.T + Transformation.Coords1toCoords2.c;
                                    Coord = transformPointsInverse(tform, Coord);
                                    NewParticle = CurrentParticle;
                                    NewParticle.row = Coord(:,2);
                                    NewParticle.col = Coord(:,1);
                                    for m = 1:size(NewParticle, 1)
                                        if ~isnan(NewParticle.plane(m))
                                            planeData = data(:,:, NewParticle.plane(m));
                                            %AdjCoord = Transformation.Coords1toCoords2NotCorr.b*[NewParticle.rowNotCorr(m), NewParticle.colNotCorr(m)]*Transformation.Coords1toCoords2NotCorr.T + Transformation.Coords1toCoords2NotCorr.c;
                                            AdjCoord = transformPointsInverse(tform, [NewParticle.col(m), NewParticle.row(m)]);
                                            [NewParticle.roiLims{m}] = EmitterSim.getROI(AdjCoord(1), AdjCoord(2),...
                                                                currentTrackMov2.info.detectParam.delta, size(planeData,2), size(planeData,1));
                                            ROI = planeData(NewParticle.roiLims{m}(3):NewParticle.roiLims{m}(4), NewParticle.roiLims{m}(1):NewParticle.roiLims{m}(2));
                                            [NewParticle.intensity(m), NewParticle.SNR(m), ~] = currentTrackMov2.getIntensityGauss(ROI,sig);
                                        end
                                    end
                                    NewParticlesCh2{end+1,1 } = NewParticle;
                                    NewParticlesCh2{end,2} = 'Passed';
                                end
                            else
                                NewParticlesCh2 = [currentTrackMov2.particles.List{1,i}, cell(size(currentTrackMov2.particles.List{1,i}, 1), 1)];
                            end
            
                            %%% Pass particles from Ch2 to Ch1
                            if ~isempty(ParticlesCh2)
                                ParticlesCh2(cellfun(@isempty, ParticlesCh2)) = [];
                                NewParticlesCh1 = [currentTrackMov1.particles.List{1,i}, cell(size(currentTrackMov1.particles.List{1,i}, 1), 1)];
                                [data] = currentTrackMov1.getFrame(i, 1); % get frame from ch1
                                sig = [currentTrackMov1.info.sigma_px currentTrackMov1.info.sigma_px];
                                for l = 1:size(ParticlesCh2, 1)
                                    CurrentParticle = ParticlesCh2{l, 1};
                                    Coord = [CurrentParticle.col, CurrentParticle.row];
                                    %Coord = Transformation.Coords2toCoords1.b*Coord*Transformation.Coords2toCoords1.T + Transformation.Coords2toCoords1.c;
                                    Coord = transformPointsForward(tform, Coord);
                                    NewParticle = CurrentParticle;
                                    NewParticle.row = Coord(:,2);
                                    NewParticle.col = Coord(:,1);
                                    for m = 1:size(NewParticle, 1)
                                        if ~isnan(NewParticle.plane(m))
                                            planeData = data(:,:, NewParticle.plane(m));
                                            AdjCoord = transformPointsForward(tform, [NewParticle.col(m), NewParticle.row(m)]);
                                            [NewParticle.roiLims{m}] = EmitterSim.getROI(AdjCoord(1), AdjCoord(2),...
                                                                currentTrackMov1.info.detectParam.delta, size(planeData,2), size(planeData,1));
                                            ROI = planeData(NewParticle.roiLims{m}(3):NewParticle.roiLims{m}(4), NewParticle.roiLims{m}(1):NewParticle.roiLims{m}(2));
                                            [NewParticle.intensity(m), NewParticle.SNR(m), ~] = currentTrackMov1.getIntensityGauss(ROI,sig);
                                        end
                                    end
                                    NewParticlesCh1{end+1, 1} = NewParticle;
                                    NewParticlesCh1{end, 2} = 'Passed';
                                end
                            else
                                NewParticlesCh1 = [currentTrackMov1.particles.List{1,i}, cell(size(currentTrackMov1.particles.List{1,i}, 1), 1)];
                            end
            
                            currentTrackMov1.particles.List{1,i} = NewParticlesCh1;
                            currentTrackMov2.particles.List{1,i} = NewParticlesCh2;
            
                            currentTrackMov1.particles.nParticles(1,i) = size(NewParticlesCh1, 1);
                            currentTrackMov2.particles.nParticles(1,i) = size(NewParticlesCh2, 1);
                        end
                        close(f)
                    catch
                    end
                end
          end

          function ConsolidateChannels3(obj)
                      % Select particles only when visible at the same time in both
                      % channels:
                fieldsN = fieldnames(obj.MoviesCh1.trackMovies);
                nfields = numel(fieldsN);

                for Movies = 1: nfields
                    try
                        disp(['Retrieving data from tracking file ' num2str(Movies) ' / ' num2str(nfields) ' ...']);
                        currentTrackMov1 = obj.MoviesCh1.trackMovies.(fieldsN{Movies});
                        currentTrackMov2 = obj.MoviesCh2.trackMovies.(fieldsN{Movies});
    
                        ExpTime = currentTrackMov1.raw.movInfo.expT;
        
                        channel1 = currentTrackMov1.traces3D;
                        idx = cellfun(@(x) height(x) >= 10, channel1(:,1));
                        channel1 = channel1(idx, :);
        
                        channel2 = currentTrackMov2.traces3D;
                        idx = cellfun(@(x) height(x) >= 10, channel2(:,1));
                        channel2 = channel2(idx, :);
           
                        numTraces1 = size(channel1, 1);
                        numTraces2 = size(channel2, 1);

                        distances = zeros(numTraces1, numTraces2);
            
                        Transformation = load(append(obj.MoviesCh1.trackMovies.(fieldsN{1}).raw.movInfo.Path, filesep, 'ChannelTransformations.mat'));
                        Transformation = Transformation.transformation;
            
                        f = waitbar(0,'Constructing distance matrix');
                        for i = 1:numTraces1
                            waitbar(i./numTraces1,f,'Constructing distance matrix');
                            trace1 = channel1{i,1};
                            for j = 1:numTraces2
                                trace2 = channel2{j,1}; 
                                if obj.MoviesCh1.info.rotationalCalib == 1
                                    trace1.z = zeros(size(trace1.z));
                                    trace2.z = zeros(size(trace2.z));
                                end
                                         
                                coords1 = table2array(trace1(:, 1:2)); 
                                time1 = table2array(trace1(:, 10));   
                                coords2 = [trace2.col, trace2.row];
                                time2 = table2array(trace2(:, 10)); 
            
                                coords2New = transformPointsForward(Transformation, coords2);
                                coords2 = [coords2New(:,2), coords2New(:,1)];
            
                                common_time = intersect(time1, time2);
                                if ~isempty(common_time)
                                    coords1_common = [];
                                    coords2_common = [];
                                    coords1_common = coords1(ismember(time1, common_time), :);
                                    coords2_common = coords2(ismember(time2, common_time), :);
                                
                                    distance = sqrt(sum((coords1_common - coords2_common).^2, 2));
                                    distances(i, j) = mean(distance);
                                else 
                                    distances(i, j) = Inf;
                                end
                            end
                        end
                        close(f)
                        distances(isnan(distances)) = Inf;
                        % Threshold = obj.MoviesCh1.trackMovies.mov1.info.detectParam.delta^2*obj.MoviesCh1.trackMovies.mov1.info.PxSize;
                        % Threshold2 = sqrt(2* obj.MoviesCh1.trackMovies.mov1.info.detectParam.delta^2)*obj.MoviesCh1.trackMovies.mov1.info.PxSize;
                        % distances(distances > Threshold) = Inf;
                        Threshold2  = currentTrackMov1.info.euDist;
            
                        [closest_indices, ~] = matchpairs(distances, Threshold2);
                        row = closest_indices(:,2);
                        col = closest_indices(:,1);
            
                        connectedtraces = cell(size(col,1), 2);
                        IsUsed1 = zeros(max(col),1);
                        IsUsed2 = zeros(max(row),1);
                        for i = 1:size(col, 1)
                            idx1 = col(i);
                            idx2 = row(i);
            
                            if IsUsed1(idx1, 1) == 0
                                if IsUsed2(idx2,1) == 1
                                    for j = 1:size(connectedtraces, 1)
                                        if ismember(idx2, connectedtraces{j, 2})
                                            connectedtraces{j,1} = [connectedtraces{j,1}, idx1];
                                        end
                                    end
                                else
                                    connectedtraces{i,1} = idx1;
                                    connectedtraces{i,2} = idx2;
                                end
                            else
                                for j = 1:size(connectedtraces, 1)
                                    if ismember(idx1, connectedtraces{j, 1})
                                        connectedtraces{j,2} = [connectedtraces{j,2}, idx2];
                                    end
                                end
                            end
                            IsUsed2(idx2) = 1;
                            IsUsed1(idx1) = 1;
                        end
               
                        connectedtraces(cellfun(@isempty,connectedtraces(:,1)), :)=[];
                        
                        traces3Dcommon = struct([]);
                        for i = 1:size(connectedtraces, 1)
                            trace2 = [];
                            for j = 1:size(connectedtraces{i, 2}, 2)
                                idx = connectedtraces{i,2}(j);
                                ToAdd = table2array(channel2{idx,1});
                                if j ~= 1
                                    double = ismember(ToAdd(:, 10), trace2(:,10));
                                    ToAdd(double, :) = [];
                                end
                                trace2 = [trace2; ToAdd];
                            end
            
                            trace1 = [];
                            for j = 1:size(connectedtraces{i, 1}, 2)
                                idx = connectedtraces{i,1}(j);
                                ToAdd = table2array(channel1{idx,1});
                                if j ~= 1
                                    double = ismember(ToAdd(:, 10), trace1(:,10));
                                    ToAdd(double, :) = [];
                                end
                                trace1 = [trace1; ToAdd];
                            end
            
                            if ~isempty(trace1)
                                Int1 = trace1(:,8);
                                time1 = trace1(:,10);
                                Int2 = trace2(:,8);
                                time2 = trace2(:,10);
                            
                                common_time = intersect(time1, time2);
                                
                                Int1 = Int1(ismember(time1, common_time), :);
                                Int2 = Int2(ismember(time2, common_time), :);
                                time1 = time1(ismember(time1, common_time), :);
                                time2 = time2(ismember(time2, common_time), :);
                                coords1 = trace1(ismember(trace1(:,10),time1), 1:2);
                                coords2 = trace2(ismember(trace2(:,10),time2), 1:2);
                
                                traces3Dcommon{end+1,1} = coords1;
                                traces3Dcommon{end,2} = coords2;
                
                                Time = common_time*ExpTime;
                
                                traces3Dcommon{end,3} = Int1;
                                traces3Dcommon{end,4} = Int2; 
                                traces3Dcommon{end,5} = Time.';
                            end
                        end
                        if ~isempty(traces3Dcommon)
                            traces3Dcommon = cell2table(traces3Dcommon,  "VariableNames",["Coord1" "Coord2" "Int1" "Int2" "Time"]);
                            currentTrackMov1.traces3Dcommon = traces3Dcommon;
                            currentTrackMov2.traces3Dcommon = traces3Dcommon;
                            obj.MoviesCh1.trackMovies.(fieldsN{Movies}) = currentTrackMov1;
                            obj.MoviesCh2.trackMovies.(fieldsN{Movies}) = currentTrackMov2;
                            Filename = append(currentTrackMov1.raw.movInfo.Path, filesep, 'Traces3DCommon');
                            save(Filename, "traces3Dcommon")
                            disp(append('Common 3D traces from file ', num2str(Movies), ' / ', num2str(nfields), ' saved'))
                        else
                            currentTrackMov1.traces3Dcommon = [];
                            currentTrackMov2.traces3Dcommon = [];
                            obj.MoviesCh1.trackMovies.(fieldsN{Movies}) = currentTrackMov1;
                            obj.MoviesCh2.trackMovies.(fieldsN{Movies}) = currentTrackMov2;
                        end
                    catch
                        disp(append('Common 3D traces from file ', num2str(Movies), ' / ', num2str(nfields), ' FAILED'))
                    end
                end
          end

          function results = CalculateLocError(obj)
            % CalculateLocError  Compute localization error between Channel 1 and 2
            %
            %   results = CalculateLocError(obj)
            %
            %   Compares particle coordinates from Channel 1 and Channel 2 movies
            %   (mov1, mov3, ..., mov19) at the same timepoints. 
            %   For each timepoint, particles are matched to their nearest neighbor 
            %   in 3D space. Returns all per-particle displacements and their averages.
            
                % Initialize containers for all displacement components
                all_dx = [];
                all_dy = [];
                all_dz = [];
                all_dr = [];
            
                % Get list of movie fieldnames (e.g. mov1, mov3, ...)
                movieNames = fieldnames(obj.MoviesCh1.trackMovies);
            
                % Loop through all available movies
                for i = 1:numel(movieNames)
                    try
                        movName = movieNames{i};
                
                        % Skip if movie missing in Ch2
                        if ~isfield(obj.MoviesCh2.trackMovies, movName)
                            warning('Movie %s missing in Channel 2, skipping.', movName);
                            continue;
                        end
                
                        % Extract SRList tables
                        SR1 = obj.MoviesCh1.trackMovies.(movName).particles.SRList;
                        SR2 = obj.MoviesCh2.trackMovies.(movName).particles.SRList;
                
                        if isempty(SR1) || isempty(SR2)
                            continue;
                        end
                
                        % Common timepoints
                        common_t = intersect(SR1.t, SR2.t);
                
                        % For each timepoint, find nearest matches
                        for tVal = common_t'
                            idx1 = SR1.t == tVal;
                            idx2 = SR2.t == tVal;
                
                            p1 = SR1{idx1, {'row','col','z'}}; % [y x z]
                            p2 = SR2{idx2, {'row','col','z'}};
                
                            if isempty(p1) || isempty(p2)
                                continue;
                            end
                
                            % Compute pairwise distances between all points (m x n)
                            D = pdist2(p1, p2);  % requires Statistics Toolbox
                            D(D > 500) = Inf;
                            idxMatch = matchpairs(D, 10000);
    
                            for i = 1:size(idxMatch)
                                dx(i,1) = (p1(idxMatch(i,1),1) - p2(idxMatch(i,2),1));
                                dy(i,1) = (p1(idxMatch(i,1),2) - p2(idxMatch(i,2),2));
                                dz(i,1) = (p1(idxMatch(i,1),3) - p2(idxMatch(i,2),3));
                                dr(i,1) = sqrt(dx(i,1).^2 + dy(i,1).^2 + dz(i,1).^2);
                            end
                
                            % Store
                            all_dx = [all_dx; dx];
                            all_dy = [all_dy; dy];
                            all_dz = [all_dz; dz];
                            all_dr = [all_dr; dr];
    
                            dx = [];
                            dy = [];
                            dz = [];
                            dr = [];
                        end
                    catch
                    end
                end
            
                % Compute mean errors
                avg.dx = mean(abs(all_dx));
                avg.dy = mean(abs(all_dy));
                avg.dz = mean(abs(all_dz));
                avg.dr = mean(abs(all_dr));

                Var.dx = var(all_dx);
                Var.dy = var(all_dy);
                Var.dz = var(all_dz);
                Var.dr = var(all_dr);
            
            
                % Pack results
                results.displacements = table(all_dx, all_dy, all_dz, all_dr, ...
                    'VariableNames', {'dx','dy','dz','dr'});
                results.meanError = avg;
                results.varError = Var;

                save(append(obj.path, filesep, 'ChannelLocalisationError_water.mat'), "results")
            
                % Print summary
                fprintf('\n=== Localization Error Summary ===\n');
                fprintf('Mean Δx: %.3f\n', avg.dx);
                fprintf('Mean Δy: %.3f\n', avg.dy);
                fprintf('Mean Δz: %.3f\n', avg.dz);
                fprintf('Mean Overall Error: %.3f\n', avg.dr);
                fprintf('Total paired localizations: %d\n', numel(all_dr));
                fprintf('=================================\n\n');
            end

          function RotationalCalibration(obj)
            
            %%% first correct the intensities of the traces (if bg is
            %%% slightly up)
            h = waitbar(0,'RotationalCalibration');

            Model = 'a.*(cos(2*(x + b))).^2 + c';
            mkdir(append(obj.path, filesep, 'TracesChannel'));
            for i = 1:size(obj.traces3Dcommon,1)
                fig = figure();
                waitbar(i./(size(obj.traces3Dcommon,1)*2),h,'Taking diff intensity');
                Time = obj.traces3Dcommon.Time{i,1};
                Angle = (Time*10^(-3)*obj.info.RadTime*pi./180)'; %in radians
                traceCh1 = obj.traces3Dcommon.Int1{i,1};
                traceCh2 = obj.traces3Dcommon.Int2{i,1};
                TotInt = traceCh1 + traceCh2;
                traceCh1 = traceCh1./TotInt;
                traceCh2 = traceCh2./TotInt;
                IntTot = mean(TotInt); 
                obj.traces3Dcommon.TotInt{i,1} = TotInt;
                obj.traces3Dcommon.IntTot{i,1} = IntTot;

                %%% for trace 1
                try
                    [f, gof] = fit(Angle, traceCh1, Model);
                    FitRSquare(i,1) = gof.rsquare;
                    coeff = coeffvalues(f);
                    phase(i,1) = coeff(2);
                    Amp(i,1) = coeff(1);
                    subplot(1,2,1)
                    plot(f, Angle, traceCh1)
                    xlabel('Angle (rad)');
                    ylabel('Normalized Intensity')
                    ylim([0 1.2])
                    title('Channel1')

                    %%% for trace 2
                    Lower = [-Inf, phase(i,1)+pi./4-0.0001];
                    Upper = [Inf, phase(i,1)+pi./4+0.0001];
                    [f, gof] = fit(Angle, traceCh2, Model, 'Lower', Lower, 'Upper', Upper);
                    FitRSquare(i,2) = gof.rsquare;
                    coeff = coeffvalues(f);
                    Amp(i,2) = coeff(2);
                    subplot(1,2,2)
                    plot(f, Angle, traceCh2)
                    xlabel('Angle (rad)');
                    ylabel('Normalized Intensity')
                    ylim([0 1.2])
                    title('Channel2')
    
                    %%% calculate difference trace
                    DifferenceTrace = traceCh1 - traceCh2;
                    obj.traces3Dcommon.DiffTrace{i,1} = DifferenceTrace;
                    saveas(fig, append(obj.path, filesep, 'TracesChannel', filesep, 'Trace', num2str(i), '.png'));
                catch 
                end
            end

            %%%calculate tilt angle and ratio to get I0
            TiltAngle = atan((obj.info.Bipyramid(2)/2)/(obj.info.Bipyramid(1)/2)); %in radians
            CorrFactor = (cos(TiltAngle)).^2;

            Model = 'a*cos(4*(x + b))+c';
            mkdir(append(obj.path, filesep, 'TracesDiff'));
            for i = 1:size(obj.traces3Dcommon,1)
                waitbar((size(obj.traces3Dcommon,1)+i)./(size(obj.traces3Dcommon,1)*2),h,'Getting amplitude and I0');
                try
                    if ~any(FitRSquare(i,:) < 0.65)
                        fig = figure();
                        Time = obj.traces3Dcommon.Time{i,1}*10^(-3);
                        Angle = (Time*obj.info.RadTime*pi./180)'; %in radians
                        DiffTrace = obj.traces3Dcommon.DiffTrace{i,1};
        
                        Lower = [-Inf, phase(i,1)-0.0001, -Inf];
                        Upper = [Inf, phase(i,1)+0.0001, Inf];
                        Start = [max(DiffTrace) - min(DiffTrace), phase(i,1), 0];
                        [f, gof] = fit(Angle, DiffTrace, Model, 'Lower', Lower, 'Upper', Upper, 'StartPoint', Start);
                        coeff = coeffvalues(f);
                        obj.traces3Dcommon.I{i,1} = abs(coeff(1));
                        obj.traces3Dcommon.I0{i,1} = abs(coeff(1))./CorrFactor;
                        plot(f, Angle, DiffTrace)
                        xlabel('Angle (rad)');
                        ylabel('Difference channel')
                        title('Channel difference plotted to a*cos(4*x + phi)) + bg')
                        ylim([-1.2 1.2])
                        saveas(fig, append(obj.path, filesep, 'TracesDiff', filesep, 'TraceDiff', num2str(i), '.png'));
                        obj.traces3Dcommon.TotIntCorrrected{i, 1} = obj.traces3Dcommon.IntTot{i,1}/CorrFactor;
                    else
                    end  
                catch
                end
            end
            close all

            % obj.traces3Dcommon = cell2table(obj.traces3Dcommon, 'VariableNames', {'Int1', 'Int2',...
            %     'Int1Norm', 'Int2Norm', 'Time', 'Diff', 'I', 'I0', 'TotIntTrace', 'TotInt', 'TotIntCorr'});
            Traces3Dcommon = obj.traces3Dcommon;

            Filename = append(obj.path, filesep, 'Traces3Dcommon.mat');
            save(Filename, 'Traces3Dcommon');

            disp("== Rotational calibration data saved")
          end

          function PhaseTracking(obj)
              if and(strcmp(obj.info.Channel1, 'Phase'), strcmp(obj.info.Channel2, 'Translational Tracking'))
                  TrackObj = obj.MoviesCh2;
                  PhaseObj = obj.MoviesCh1;
              elseif and(strcmp(obj.info.Channel1, 'Translational Tracking'), strcmp(obj.info.Channel2, 'Phase'))
                  TrackObj = obj.MoviesCh1;
                  PhaseObj = obj.MoviesCh2;
              end

              fieldsN = fieldnames(TrackObj.trackMovies);
              nfields = numel(fieldsN);

              for i = 1:nfields
                  try
                      CurrentTrackMov = TrackObj.trackMovies.(fieldsN{i}); 
                      CurrentPhaseMov = PhaseObj.PhaseMovies.(fieldsN{i});
    
                      Traces3D = CurrentTrackMov.traces3D;
                      if isempty(Traces3D)
                          load(append(CurrentTrackMov.raw.movInfo.Path, filesep, 'Traces3D.mat'));
                          Traces3D = TrackedData';
                      end
                      keepMask = cellfun(@(t) height(t) > 20, Traces3D(:,1));
                      Traces3Dshort = Traces3D(keepMask,:);
                      CurrentQPMap = 0;
    
                      f = waitbar(0, 'initializing...');
    
                      for j = 1:size(Traces3Dshort,1)

                          try
                              CurrentTrace = Traces3Dshort{j, 1};
                              waitbar(j./size(Traces3Dshort, 1), f, append('Combining phase & tracking - Movie ', num2str(i),...
                                  ' out of ', num2str(nfields), ' - Trace ', num2str(j), ' out of ', num2str(size(Traces3Dshort,1))));
                              if size(CurrentTrace, 1) > 3
                                  for k = 1:size(CurrentTrace, 1)
                                      Row = CurrentTrace.rowM(k);
                                      Col = CurrentTrace.colM(k);
                                      z = CurrentTrace.z(k)./1000;
                                      t = CurrentTrace.t(k);
            
                                      if CurrentQPMap ~= ceil(t./100)
                                          QPmap = load(append(CurrentPhaseMov.raw.movInfo.Path, filesep, 'PhaseMovie', filesep,...
                                              'PhaseMovie', num2str(ceil(t./100)), '.mat'));
                                          QPmap = QPmap.QPmap;
                                          RawData = CurrentPhaseMov.getFrame(t, 1);
                                          for s = 1:size(RawData, 3)
                                            [GradientMagnitude(:,:,s), ~] = imgradient(QPmap(:,:,s,rem(t,100)), 'sobel');
                                            LocalVariance(:,:,s) = stdfilt(QPmap(:,:,s,rem(t,100)), true(3));
                                            SharpnessLaplacian(:,:,s) = imfilter(QPmap(:,:,s,rem(t,100)), fspecial('laplacian', 0.2), 'replicate');
                                          end
        
                                          CurrentQPMap = ceil(t./100);
                                      end
            
                                      QProw = round(Row) - CurrentPhaseMov.Cropped.StartY;
                                      QPcol = round(Col) - CurrentPhaseMov.Cropped.StartX;
            
                                      PlaneCoords = CurrentTrackMov.calibrated{1, 1}.oRelZPos;
                                      [~, idx] = min(abs(PlaneCoords - z));
                                      PlaneCoords(idx) = Inf;
                                      [~, idx2] = min(abs(PlaneCoords - z));
            
                                      test = z./(CurrentTrackMov.calibrated{1, 1}.oRelZPos(idx2) - CurrentTrackMov.calibrated{1, 1}.oRelZPos(idx));
            
                                      Frame = rem(t, 100);
                                      if Frame == 0
                                          Frame = 100;
                                      end
            
                                      if any([QPcol < 1, QProw < 1, QProw > size(QPmap,1), QPcol > size(QPmap, 2)])
                                          Phase(k,1) = NaN;
                                          IntPhaseCh(k,1) = NaN;
                                          GradMag(k,1) = NaN;
                                          LocVar(k,1) = NaN;
                                          SharpnessLapl(k,1) = NaN;
                                      else
                                          PhasePx1 = QPmap(QProw, QPcol, idx, Frame);
                                          PhasePx2 = QPmap(QProw, QPcol, idx2, Frame);
                                          if idx2 > idx
                                              Phase(k,1) = (PhasePx2 - PhasePx1)*test + PhasePx1;
                                          elseif idx2 < idx
                                              Phase(k,1) = (PhasePx1 - PhasePx2)*test + PhasePx2;
                                          end
        
                                          IntPx1 = RawData(QProw, QPcol, idx);
                                          IntPx2 = RawData(QProw, QPcol, idx);
                                          if idx2 > idx
                                              IntPhaseCh(k,1) = (IntPx2 - IntPx1)*test + IntPx1;
                                          elseif idx2 < idx
                                              IntPhaseCh(k,1) = (IntPx1 - IntPx2)*test + IntPx1;
                                          end
        
                                          GradMagPx1 = GradientMagnitude(QProw, QPcol, idx);
                                          GradMagPx2 = GradientMagnitude(QProw, QPcol, idx);
                                          if idx2 > idx
                                              GradMag(k,1) = (GradMagPx2 - GradMagPx1)*test + GradMagPx1;
                                          elseif idx2 < idx
                                              GradMag(k,1) = (GradMagPx1 - GradMagPx2)*test + GradMagPx1;
                                          end
        
                                          LocVarPx1 = LocalVariance(QProw, QPcol, idx);
                                          LocVarPx2 = LocalVariance(QProw, QPcol, idx);
                                          if idx2 > idx
                                              LocVar(k,1) = (LocVarPx2 - LocVarPx1)*test + LocVarPx1;
                                          elseif idx2 < idx
                                              LocVar(k,1) = (LocVarPx1 - LocVarPx2)*test + LocVarPx1;
                                          end
        
                                          SharpnessLaplPx1 = SharpnessLaplacian(QProw, QPcol, idx);
                                          SharpnessLaplPx2 = SharpnessLaplacian(QProw, QPcol, idx);
                                          if idx2 > idx
                                              SharpnessLapl(k,1) = (SharpnessLaplPx2 - SharpnessLaplPx1)*test + SharpnessLaplPx1;
                                          elseif idx2 < idx
                                              SharpnessLapl(k,1) = (SharpnessLaplPx1 - SharpnessLaplPx2)*test + SharpnessLaplPx1;
                                          end
                                      end
                                  end
            
                                  if ~isempty(CurrentTrace)
                                      CurrentTrace.Phase = Phase;
                                      CurrentTrace.IntPhaseCh = IntPhaseCh;
                                      CurrentTrace.GradientMagnitude = GradMag;
                                      CurrentTrace.LocalVariance = LocVar;
                                      CurrentTrace.SharpnessLaplacian = SharpnessLapl;
                                  end
                                  Traces3Dshort{j, 1} = CurrentTrace;
                                  Phase = [];
                                  IntPhaseCh = [];
                                  GradMag = [];
                                  LocVar = [];
                                  SharpnessLapl = [];
                              else
                              end
                          catch
                              Traces3Dshort{j, 1} = CurrentTrace;
                              Phase = [];
                              IntPhaseCh = [];
                              GradMag = [];
                              LocVar = [];
                              SharpnessLapl = [];
                          end
                      end
                      Traces3Dshort = Traces3Dshort(~cellfun(@isempty, Traces3Dshort(:,1)), :);
                      CurrentTrackMov.traces3D = Traces3Dshort;
                      Traces3D = Traces3Dshort;
                      TrackObj.trackMovies.(fieldsN{i}) = CurrentTrackMov;
    
                      FileName = append(CurrentTrackMov.raw.movInfo.Path, filesep, 'TraceswPhase.mat');
                      save(FileName, 'Traces3D');
                      disp(append('== Traces with phase saved - Movie ', num2str(i), ' out of ', num2str(nfields), ' =='));
                      close(f);
                      Traces3Dshort = [];
                  catch
                       disp(append('== Failed phasetracking - Movie ', num2str(i), ' out of ', num2str(nfields), ' =='));
                  end
              end

              if strcmp(obj.info.Channel2, 'Translational Tracking')
                  TrackObj = obj.MoviesCh2;
              elseif strcmp(obj.info.Channel1, 'Translational Tracking')
                  TrackObj = obj.MoviesCh1;
              end
          end

          function SegmentTracking(obj)
              if and(strcmp(obj.info.Channel1, 'Segmentation'), strcmp(obj.info.Channel2, 'Translational Tracking'))
                  TrackObj = obj.MoviesCh2;
                  SegmentObj = obj.MoviesCh1;
              elseif and(strcmp(obj.info.Channel1, 'Translational Tracking'), strcmp(obj.info.Channel2, 'Segmentation'))
                  TrackObj = obj.MoviesCh1;
                  SegmentObj = obj.MoviesCh2;
              end

              fieldsN = fieldnames(TrackObj.trackMovies);
              nfields = numel(fieldsN);

              AllTraces = {};
              for i = 1:nfields

                  try
                  
                      CurrentTrackMov = TrackObj.trackMovies.(fieldsN{i}); 
                      CurrentSegmentMov = SegmentObj.SegmentMovies.(fieldsN{i});
    
                      Traces3D = CurrentTrackMov.traces3D;
                      CurrentSegmentMap = 0;
    
                      f = waitbar(0, 'initializing...');
                      for j = 1:size(Traces3D,1)
                          waitbar(j./size(Traces3D, 1), f, append('Combining segmentation & tracking - Movie ', num2str(i),...
                              ' out of ', num2str(nfields)));
                          CurrentTrace = Traces3D{j, 1};
    
                          SegmentPx = [];
                          % for k = 1:size(CurrentTrace, 1)
                          k = 1;
                          
                              Row = CurrentTrace.rowM(k);
                              Col = CurrentTrace.colM(k);
                              z = CurrentTrace.z(k)./1000;
                              t = CurrentTrace.t(k);
    
                              if CurrentSegmentMap ~= ceil(t./100)
                                  mask = load(append(CurrentSegmentMov.raw.movInfo.Path, filesep, 'SegmentMovie', filesep,...
                                      'SegmentMovie', num2str(ceil(t./100)), '.mat'));
                                  SegmentMap = mask.Mask;
                                  CurrentSegmentMap = ceil(t./100);
                              end   
    
                              PlaneCoords = CurrentTrackMov.calibrated{1, 1}.oRelZPos;
                              [~, idx] = min(abs(PlaneCoords - z));
    
                              Frame = rem(t, 100);
                              if Frame == 0
                                  Frame = 100;
                              end
    
                              if strcmp(obj.info.Dimension, '2D')
                                Segment = SegmentMap{Frame, 1};
                                SegmentPx(k,1) = Segment(round(Row), round(Col));  
                              else
                                Segment = SegmentMap{Frame, 1};
                                SegmentPx(k,1) = Segment(round(Row), round(Col), idx);
                              end

                              SegmentPx = ones(size(CurrentTrace, 1), 1) * SegmentPx(1,1);
                          % end
    
                          CurrentTrace.InSegment = SegmentPx;
                          Traces3D{j, 1} = CurrentTrace;
                      end
                      close(f)
                      CurrentTrackMov.traces3D = Traces3D;
                      TrackObj.trackMovies.(fieldsN{i}) = CurrentTrackMov;
                        
                      FileName = append(CurrentTrackMov.raw.movInfo.Path, filesep, 'TracesWMask.mat');
                      save(FileName, 'Traces3D');
                      disp(append('== Traces with mask saved - Movie ', num2str(i), ' out of ', num2str(nfields), ' =='));
    
                      AllTraces = [AllTraces; Traces3D];
                  catch
                      disp(append('== Failed segmenttracking - Movie ', num2str(i), ' out of ', num2str(nfields), ' =='));
                  end
              end

              Filename = append(obj.path, filesep, 'TracesWMask.mat');
              save(Filename, 'AllTraces');

              if strcmp(obj.info.Channel2, 'Translational Tracking')
                  TrackObj = obj.MoviesCh2;
              elseif strcmp(obj.info.Channel1, 'Translational Tracking')
                  TrackObj = obj.MoviesCh1;
              end

              disp('All traces with mask saved')
          end

          function PhaseCalibrationPerPlane(obj)
            radius_nm = obj.MoviesCh2.info.trackParam.radius;
            memory    = obj.MoviesCh2.info.trackParam.memory;
            movieNames = fieldnames(obj.MoviesCh2.trackMovies);
            nMovies    = numel(movieNames);
        
            firstMov      = movieNames{1};
            firstPhsMov   = obj.MoviesCh1.PhaseMovies.(firstMov);
            nPlanes       = size(firstPhsMov.QPmapPerPlane, 4);

            FigFolder = fullfile(obj.path, 'PhaseCalibrationPerPlane');
            mkdir(FigFolder);

            results = struct( ...
                'plane',          cell(nPlanes, 1), ...
                'phaseValues',    cell(nPlanes, 1), ...
                'phaseMean',      cell(nPlanes, 1), ...
                'phaseMedian',    cell(nPlanes, 1), ...
                'tracePositions', cell(nPlanes, 1));
        
            for iPl = 1:nPlanes
                results(iPl).plane       = iPl;
                results(iPl).phaseValues = [];
                results(iPl).tracePositions = [];
            end
        
            for iMov = 1:nMovies
                movName = movieNames{iMov};
        
                trkMov = obj.MoviesCh2.trackMovies.(movName);
                phsMov = obj.MoviesCh1.PhaseMovies.(movName);
        
                % QPmapPerPlane: (x, y, frames, planes)
                QPmapPerPlane = phsMov.QPmapPerPlane;
        
                % Cropping offsets: tracking_pixel = QPmap_pixel + [StartX, StartY]
                % => QPmap_pixel = tracking_pixel - [StartX, StartY]
                StartX = phsMov.Cropped.StartX;
                StartY = phsMov.Cropped.StartY;
        
                % candidatePos: {nFrames x 1}, each cell is m x 4 table
                % columns: row(y coord), col(x coord), meanFAR, plane
                candPos = trkMov.candidatePos;
                nFrames = numel(candPos);
        
                for iPl = 1:nPlanes
        
                    % --- Step 1: max-project QPmapPerPlane across frames for this plane ---
                    % QPmapPerPlane(:,:,:,iPl) is (x, y, frames)
                    phaseStack  = QPmapPerPlane(:, :, :, iPl);   % (szR, szC, nFrames)
                    maxProjMap  = max(phaseStack, [], 3);          % (szR, szC) max over frames
                    [szR, szC]  = size(maxProjMap);
        
                    % --- Step 2: collect all detections in this plane across all frames ---
                    % We build a table with columns: row, col, frame
                    planeLocs = [];
        
                    for iFrame = 1:nFrames
                        frameLocs = candPos{iFrame};
                        if isempty(frameLocs), continue; end
        
                        % column 4 is the plane index
                        inPlane = frameLocs{:, 4} == iPl;
                        if ~any(inPlane), continue; end
        
                        subLocs = frameLocs(inPlane, :);
                        nSub    = sum(inPlane);
        
                        T = table( ...
                            subLocs{:, 1}, ...          % row  (y coordinate)
                            subLocs{:, 2}, ...          % col  (x coordinate)
                            repmat(iFrame, nSub, 1), ...
                            'VariableNames', {'row', 'col', 'frame'});
        
                        planeLocs = [planeLocs; T]; %#ok<AGROW>
                    end
        
                    if isempty(planeLocs)
                        continue;   % no detections in this plane for this movie
                    end
        
                    planeLocs = sortrows(planeLocs, 'frame');
        
                    % --- Step 3: link detections into traces (nearest-neighbour tracker) ---
                    trackID      = zeros(height(planeLocs), 1);
                    nextID       = 1;
                    activeTracks = struct('lastRow', {}, 'lastCol', {}, 'lastFrame', {}, 'id', {});
        
                    frames = unique(planeLocs.frame);
        
                    for iF = 1:numel(frames)
                        f     = frames(iF);
                        idxF  = find(planeLocs.frame == f);
                        nDetF = numel(idxF);
        
                        % Prune stale tracks
                        if ~isempty(activeTracks)
                            lastFrames   = [activeTracks.lastFrame];
                            keepMask     = (f - lastFrames) <= (memory + 1);
                            activeTracks = activeTracks(keepMask);
                        end
        
                        nActive = numel(activeTracks);
        
                        if nActive == 0
                            % All detections start new tracks
                            for k = 1:nDetF
                                trackID(idxF(k)) = nextID;
                                activeTracks(end+1) = struct( ...
                                    'lastRow',   planeLocs.row(idxF(k)), ...
                                    'lastCol',   planeLocs.col(idxF(k)), ...
                                    'lastFrame', f, ...
                                    'id',        nextID); %#ok<AGROW>
                                nextID = nextID + 1;
                            end
                        else
                            % Build distance matrix
                            distMat = inf(nActive, nDetF);
                            for iA = 1:nActive
                                for iD = 1:nDetF
                                    dr = activeTracks(iA).lastRow - planeLocs.row(idxF(iD));
                                    dc = activeTracks(iA).lastCol - planeLocs.col(idxF(iD));
                                    distMat(iA, iD) = sqrt(dr^2 + dc^2);
                                end
                            end
        
                            % Greedy nearest-neighbour assignment within radius
                            assigned_det   = false(1, nDetF);
                            assigned_track = false(1, nActive);
        
                            [sortedDist, sortIdx] = sort(distMat(:));
                            for s = 1:numel(sortedDist)
                                if sortedDist(s) > radius_nm, break; end
                                [iA, iD] = ind2sub([nActive, nDetF], sortIdx(s));
                                if ~assigned_track(iA) && ~assigned_det(iD)
                                    trackID(idxF(iD))         = activeTracks(iA).id;
                                    activeTracks(iA).lastRow   = planeLocs.row(idxF(iD));
                                    activeTracks(iA).lastCol   = planeLocs.col(idxF(iD));
                                    activeTracks(iA).lastFrame = f;
                                    assigned_track(iA) = true;
                                    assigned_det(iD)   = true;
                                end
                            end
        
                            % Unmatched detections start new tracks
                            for iD = 1:nDetF
                                if ~assigned_det(iD)
                                    trackID(idxF(iD)) = nextID;
                                    activeTracks(end+1) = struct( ...
                                        'lastRow',   planeLocs.row(idxF(iD)), ...
                                        'lastCol',   planeLocs.col(idxF(iD)), ...
                                        'lastFrame', f, ...
                                        'id',        nextID); %#ok<AGROW>
                                    nextID = nextID + 1;
                                end
                            end
                        end
                    end % frames
        
                    planeLocs.trackID = trackID;
        
                    % --- Step 4: average position per trace ---
                    % Each trace reduces to one (row, col) coordinate
                    uniqueIDs = unique(trackID);
                    uniqueIDs = uniqueIDs(uniqueIDs > 0);
        
                    phaseVals   = nan(numel(uniqueIDs), 1);
                    tracePosRow = nan(numel(uniqueIDs), 1);
                    tracePosCol = nan(numel(uniqueIDs), 1);
        
                    for iT = 1:numel(uniqueIDs)
                        id    = uniqueIDs(iT);
                        idxT  = planeLocs.trackID == id;
        
                        % Mean position in tracking coordinates
                        meanRow = mean(planeLocs.row(idxT));
                        meanCol = mean(planeLocs.col(idxT));
        
                        tracePosRow(iT) = meanRow;
                        tracePosCol(iT) = meanCol;
        
                        % --- Step 5: convert to QPmap coordinates ---
                        qr = meanRow - StartX;
                        qc = meanCol - StartY;
        
                        % --- Step 6: extract max phase in 11x11 patch (±5 pixels) ---
                        halfW  = 5;
                        r1 = round(qr) - halfW;
                        r2 = round(qr) + halfW;
                        c1 = round(qc) - halfW;
                        c2 = round(qc) + halfW;
        
                        % Bounds check
                        if r1 >= 1 && r2 <= szR && c1 >= 1 && c2 <= szC
                            patch          = maxProjMap(r1:r2, c1:c2);
                            phaseVals(iT)  = max(patch, [], 'all');
                        end
                        % If out of bounds, phaseVals(iT) remains NaN
                    end
        
                    % Remove out-of-bounds entries
                    validMask   = ~isnan(phaseVals);
                    phaseVals   = phaseVals(validMask);
                    tracePosRow = tracePosRow(validMask);
                    tracePosCol = tracePosCol(validMask);
        
                    % --- Step 7: accumulate into results struct ---
                    results(iPl).phaseValues    = [results(iPl).phaseValues;    phaseVals];
                    results(iPl).tracePositions = [results(iPl).tracePositions; ...
                                                   tracePosRow, tracePosCol];
                    results(iPl).phaseMean = mean(results(iPl).phaseValues, 'omitnan');
                    results(iPl).phaseMedian = median(results(iPl).phaseValues, 'omitnan');
        
                end % iPl planes
            end % iMov movies
        
            fprintf('\n--- PhaseCalibrationPerPlane results ---\n');
        
            for iPl = 1:nPlanes
                vals = results(iPl).phaseValues;
        
                if isempty(vals)
                    results(iPl).phaseMean   = NaN;
                    results(iPl).phaseMedian = NaN;
                    fprintf('  Plane %d:  no valid traces found\n', iPl);
                else
                    results(iPl).phaseMean   = mean(vals,   'omitnan');
                    results(iPl).phaseMedian = median(vals, 'omitnan');
                    fprintf('  Plane %d:  N = %d beads  |  median = %.4f rad  |  mean = %.4f rad\n', ...
                            iPl, numel(vals), results(iPl).phaseMedian, results(iPl).phaseMean);
                end
            end
        
            % -------------------------------------------------------------------------
            % --- Figure: per-plane phase value distributions (contour lines, no fill)
            % -------------------------------------------------------------------------
            % Pool all values to get shared bin edges
            allVals = cell2mat({results.phaseValues}');
            allVals = allVals(~isnan(allVals));
        
            if ~isempty(allVals)
                nBins    = 20;
                binEdges = linspace(min(allVals), max(allVals), nBins + 1);
                binCentres = (binEdges(1:end-1) + binEdges(2:end)) / 2;
                cmap     = lines(nPlanes);
        
                FigDist = figure();
                hold on;
        
                for iPl = 1:nPlanes
                    vals = results(iPl).phaseValues;
                    if isempty(vals), continue; end
        
                    counts = histcounts(vals, binEdges);
                    prob   = counts / sum(counts);   % normalise to probability
        
                    plot(binCentres, prob, ...
                         'Color',       cmap(iPl, :), ...
                         'LineWidth',   1.5, ...
                         'DisplayName', ['Plane ' num2str(iPl)]);
                end
        
                xlabel('Peak phase (rad)');
                ylabel('Probability');
                title('Phase value distribution per plane — max projection');
                legend('Location', 'best');
                box on;
        
                saveas(FigDist, fullfile(FigFolder, 'PhaseDistribution_PerPlane.png'));
                close(FigDist);
            else
                warning('PhaseCalibrationPerPlane: No valid phase values found — figure skipped.');
            end
        
            % -------------------------------------------------------------------------
            % --- Save
            % -------------------------------------------------------------------------
            save(fullfile(FigFolder, 'ResultsPhaseCalibrationPerPlane.mat'), 'results');
            fprintf('Results saved to %s\n', FigFolder);
          end

          function tracks = PhaseCalibration(obj)
            % PhaseCalibration - Extract phase values at localisation positions and perform tracking per plane.
            %
            % Input:
            %   obj - main object containing obj.MoviesCh1 (PhaseExperiment) and
            %         obj.MoviesCh2 (TrackingExperimentRotational)
            %
            % Output:
            %   tracks - struct array with fields per plane:
            %            .plane, .trajectories, .tracklist,
            %            .phaseDiffMin/Max, .phaseMin/Max, .phaseOnSpotMin/Max  (+ Median/Mean variants)
            %            .peakPhaseOnSpot   - peak phaseOnSpot per track (best in-focus estimate)
            %            .peakPhaseMax      - peak phaseMax per track (patch-robust alternative)
            %            .peakPhaseMedian / .peakPhaseMean  - summary statistics across beads
            %
            %   A histogram figure of peak phase values across all planes is saved to FigFolder.
        
            % --- Get tracking parameters ---
            radius_nm = obj.MoviesCh2.info.trackParam.radius;  % max linking radius [nm]
            memory    = obj.MoviesCh2.info.trackParam.memory;  % max gap frames
        
            % --- Get movie names ---
            movieNames = fieldnames(obj.MoviesCh2.trackMovies);
            nMovies    = numel(movieNames);
        
            % --- Collect all localisations with phase values across ALL movies ---
            allLoc    = [];
            FigFolder = '';
        
            for iMov = 1:nMovies
                movName = movieNames{iMov};
        
                trkMov = obj.MoviesCh2.trackMovies.(movName);
                phsMov = obj.MoviesCh1.PhaseMovies.(movName);
        
                QPmap  = phsMov.QPmap;   % (x, y, planes, frames)
                StartX = phsMov.Cropped.StartX;
                StartY = phsMov.Cropped.StartY;
        
                if isempty(FigFolder)
                    FigFolder = fullfile(phsMov.raw.movInfo.Path, 'PhaseTrends');
                    mkdir(FigFolder);
                end
        
                candPos = trkMov.candidatePos;
                nFrames = numel(candPos);
        
                for iFrame = 1:nFrames
                    frameLocs = candPos{iFrame};
                    if isempty(frameLocs), continue; end
        
                    nLoc            = height(frameLocs);
                    phaseValsMin    = nan(nLoc, 1);
                    phaseValsMax    = nan(nLoc, 1);
                    phaseValsOnSpot = nan(nLoc, 1);
        
                    for iLoc = 1:nLoc
                        r  = frameLocs.row(iLoc);
                        c  = frameLocs.col(iLoc);
                        pl = frameLocs.plane(iLoc);
        
                        qr = r - StartX;
                        qc = c - StartY;
        
                        [szR, szC, ~, ~] = size(QPmap);
                        if qr >= 10 && qr <= szR-9 && qc >= 10 && qc <= szC-9 && ...
                           pl >= 1 && pl <= size(QPmap, 3) && iFrame <= size(QPmap, 4)
        
                            patch = QPmap(round(qr)-9:round(qr)+9, ...
                                          round(qc)-9:round(qc)+9, pl, iFrame);
                            phaseValsMin(iLoc)    = min(patch, [], 'all');
                            phaseValsMax(iLoc)    = max(patch, [], 'all');
                            phaseValsOnSpot(iLoc) = QPmap(round(qr), round(qc), pl, iFrame);
                        end
                    end
        
                    T = table( ...
                        frameLocs.row, ...
                        frameLocs.col, ...
                        frameLocs.plane, ...
                        repmat(iFrame, nLoc, 1), ...
                        repmat(iMov,   nLoc, 1), ...
                        frameLocs.meanFAR, ...
                        phaseValsMin, ...
                        phaseValsMax, ...
                        phaseValsOnSpot, ...
                        'VariableNames', {'row','col','plane','frame','movie', ...
                                          'meanFAR','phaseMin','phaseMax','phaseOnSpot'});
        
                    allLoc = [allLoc; T]; %#ok<AGROW>
                end
            end % iMov
        
            % --- Guard: nothing found ---
            if isempty(allLoc)
                tracks = [];
                warning('PhaseCalibration: No localisations found.');
                return;
            end
        
            % --- Tracking per plane ---
            planes  = unique(allLoc.plane);
            nPlanes = numel(planes);
            tracks  = struct('plane', cell(nPlanes,1), 'trajectories', cell(nPlanes,1));
        
            for iPl = 1:nPlanes
                pl    = planes(iPl);
                locPl = allLoc(allLoc.plane == pl, :);
                locPl = sortrows(locPl, 'frame');
        
                trackID      = zeros(height(locPl), 1);
                nextID       = 1;
                activeTracks = struct('lastRow', {}, 'lastCol', {}, 'lastFrame', {}, 'id', {});
        
                frames = unique(locPl.frame);
        
                for iF = 1:numel(frames)
                    f     = frames(iF);
                    idxF  = find(locPl.frame == f);
                    nDetF = numel(idxF);
        
                    if ~isempty(activeTracks)
                        lastFrames   = [activeTracks.lastFrame];
                        keepMask     = (f - lastFrames) <= (memory + 1);
                        activeTracks = activeTracks(keepMask);
                    end
        
                    nActive = numel(activeTracks);
        
                    if nActive == 0
                        for k = 1:nDetF
                            trackID(idxF(k)) = nextID;
                            activeTracks(end+1) = struct( ...
                                'lastRow',   locPl.row(idxF(k)), ...
                                'lastCol',   locPl.col(idxF(k)), ...
                                'lastFrame', f, ...
                                'id',        nextID); %#ok<AGROW>
                            nextID = nextID + 1;
                        end
                    else
                        distMat = inf(nActive, nDetF);
                        for iA = 1:nActive
                            for iD = 1:nDetF
                                dr = activeTracks(iA).lastRow - locPl.row(idxF(iD));
                                dc = activeTracks(iA).lastCol - locPl.col(idxF(iD));
                                distMat(iA, iD) = sqrt(dr^2 + dc^2);
                            end
                        end
        
                        assigned_det   = false(1, nDetF);
                        assigned_track = false(1, nActive);
        
                        [sortedDist, sortIdx] = sort(distMat(:));
                        for s = 1:numel(sortedDist)
                            if sortedDist(s) > radius_nm, break; end
                            [iA, iD] = ind2sub([nActive, nDetF], sortIdx(s));
                            if ~assigned_track(iA) && ~assigned_det(iD)
                                trackID(idxF(iD))         = activeTracks(iA).id;
                                activeTracks(iA).lastRow   = locPl.row(idxF(iD));
                                activeTracks(iA).lastCol   = locPl.col(idxF(iD));
                                activeTracks(iA).lastFrame = f;
                                assigned_track(iA) = true;
                                assigned_det(iD)   = true;
                            end
                        end
        
                        for iD = 1:nDetF
                            if ~assigned_det(iD)
                                trackID(idxF(iD)) = nextID;
                                activeTracks(end+1) = struct( ...
                                    'lastRow',   locPl.row(idxF(iD)), ...
                                    'lastCol',   locPl.col(idxF(iD)), ...
                                    'lastFrame', f, ...
                                    'id',        nextID); %#ok<AGROW>
                                nextID = nextID + 1;
                            end
                        end
                    end
                end % frames
        
                locPl.trackID = trackID;
                tracks(iPl).plane        = pl;
                tracks(iPl).trajectories = locPl;
        
                % --- Build tracklist (>= 20 detections) ---
                uniqueIDs = unique(trackID);
                uniqueIDs = uniqueIDs(uniqueIDs > 0);
        
                tracklist = {};
                for iT = 1:numel(uniqueIDs)
                    id      = uniqueIDs(iT);
                    idxT    = locPl.trackID == id;
                    trkData = locPl(idxT, {'row','col','phaseMin','phaseMax','phaseOnSpot','frame'});
                    trkData = sortrows(trkData, 'frame');
                    if height(trkData) >= 20
                        tracklist{end+1} = trkData; %#ok<AGROW>
                    end
                end
        
                tracks(iPl).tracklist = tracklist;
            end % planes
        
            fprintf('PhaseCalibration complete: %d planes, %d total localisations.\n', nPlanes, height(allLoc));
        
            % =========================================================================
            % --- Per-plane statistics, axial profiles, and peak phase extraction ---
            % =========================================================================
        
            % Accumulators across all planes for the global histogram
            allPeakPhaseOnSpot = [];
            allPeakPhaseMax    = [];
        
            for ii = 1:nPlanes
        
                % Reset per-plane accumulators
                MinRangeDiff    = [];
                MinRangeMin     = [];
                MaxRangeDiff    = [];
                MaxRangeMax     = [];
                OnSpotMin       = [];
                OnSpotMax       = [];
                peakPhaseOnSpot = [];   % peak of phaseOnSpot axial profile per track
                peakPhaseMax    = [];   % peak of phaseMax axial profile per track
        
                % ---- Figure 1: axial phase profiles (phaseMin / phaseMax vs frame) ----
                Fig1 = figure('Visible','off');
                subplot(1,2,1); hold on;
                subplot(1,2,2); hold on;
        
                for jj = 1:numel(tracks(ii).tracklist)
                    trkData = tracks(ii).tracklist{jj};
                    if height(trkData) <= 100, continue; end
        
                    % Range / absolute statistics
                    MinRangeDiff(end+1,1) = max(trkData.phaseMin) - min(trkData.phaseMin); %#ok<AGROW>
                    MinRangeMin(end+1,1)  = min(trkData.phaseMin);                          %#ok<AGROW>
                    MaxRangeDiff(end+1,1) = max(trkData.phaseMax) - min(trkData.phaseMax); %#ok<AGROW>
                    MaxRangeMax(end+1,1)  = max(trkData.phaseMax);                          %#ok<AGROW>
                    OnSpotMin(end+1,1)    = min(trkData.phaseOnSpot);                       %#ok<AGROW>
                    OnSpotMax(end+1,1)    = max(trkData.phaseOnSpot);                       %#ok<AGROW>
        
                    % --- Peak phase: maximum along the axial (frame) profile ---
                    % This is the in-focus frame value where the QPmap most accurately
                    % represents the bead's true optical path length delay.
                    peakPhaseOnSpot(end+1,1) = max(trkData.phaseOnSpot); %#ok<AGROW>
                    peakPhaseMax(end+1,1)    = max(trkData.phaseMax);     %#ok<AGROW>
        
                    subplot(1,2,1);
                    plot(trkData.frame, trkData.phaseMin);
        
                    subplot(1,2,2);
                    plot(trkData.frame, trkData.phaseMax);
                end
        
                subplot(1,2,1); xlabel('Frame'); ylabel('Phase min (rad)');
                subplot(1,2,2); xlabel('Frame'); ylabel('Phase max (rad)');
                sgtitle(['Plane ' num2str(ii) ' — axial phase profiles']);
                saveas(Fig1, fullfile(FigFolder, ['Trend' num2str(ii) '.png']));
                close(Fig1);
        
                % ---- Figure 2: phaseOnSpot axial profile per track ----
                % Each curve should show a bell-shaped axial response peaking at the
                % in-focus frame. Asymmetry or flat curves indicate aberrations or
                % QPmap issues.
                Fig2 = figure('Visible','off');
                hold on;
                for jj = 1:numel(tracks(ii).tracklist)
                    trkData = tracks(ii).tracklist{jj};
                    if height(trkData) <= 100, continue; end
                    plot(trkData.frame, trkData.phaseOnSpot);
                end
                xlabel('Frame');
                ylabel('Phase on spot (rad)');
                title(['Plane ' num2str(ii) ' — axial phase profile (on spot)']);
                saveas(Fig2, fullfile(FigFolder, ['AxialProfile_OnSpot_Plane' num2str(ii) '.png']));
                close(Fig2);
        
                % ---- Store per-plane statistics ----
                tracks(ii).phaseDiffMin         = MinRangeDiff;
                tracks(ii).phaseDiffMinMedian   = nanmedian(MinRangeDiff);
                tracks(ii).phaseDiffMinMean     = nanmean(MinRangeDiff);
        
                tracks(ii).phaseMin             = MinRangeMin;
                tracks(ii).phaseMinMedian       = nanmedian(MinRangeMin);
                tracks(ii).phaseMinMean         = nanmean(MinRangeMin);
        
                tracks(ii).phaseDiffMax         = MaxRangeDiff;
                tracks(ii).phaseDiffMaxMedian   = nanmedian(MaxRangeDiff);
                tracks(ii).phaseDiffMaxMean     = nanmean(MaxRangeDiff);
        
                tracks(ii).phaseMax             = MaxRangeMax;
                tracks(ii).phaseMaxMedian       = nanmedian(MaxRangeMax);
                tracks(ii).phaseMaxMean         = nanmean(MaxRangeMax);
        
                tracks(ii).phaseOnSpotMin       = OnSpotMin;
                tracks(ii).phaseOnSpotMinMedian = nanmedian(OnSpotMin);
                tracks(ii).phaseOnSpotMinMean   = nanmean(OnSpotMin);
        
                tracks(ii).phaseOnSpotMax       = OnSpotMax;
                tracks(ii).phaseOnSpotMaxMedian = nanmedian(OnSpotMax);
                tracks(ii).phaseOnSpotMaxMean   = nanmean(OnSpotMax);
        
                % ---- Peak phase fields (new) ----
                tracks(ii).peakPhaseOnSpot       = peakPhaseOnSpot;
                tracks(ii).peakPhaseOnSpotMedian = nanmedian(peakPhaseOnSpot);
                tracks(ii).peakPhaseOnSpotMean   = nanmean(peakPhaseOnSpot);
        
                tracks(ii).peakPhaseMax          = peakPhaseMax;
                tracks(ii).peakPhaseMaxMedian    = nanmedian(peakPhaseMax);
                tracks(ii).peakPhaseMaxMean      = nanmean(peakPhaseMax);
        
                % Accumulate into global vectors for cross-plane histogram
                allPeakPhaseOnSpot = [allPeakPhaseOnSpot; peakPhaseOnSpot]; %#ok<AGROW>
                allPeakPhaseMax    = [allPeakPhaseMax;    peakPhaseMax];     %#ok<AGROW>
        
            end % ii planes
        
            % =========================================================================
            % --- Global histogram of peak phase values across all planes and beads ---
            % =========================================================================
            % Each entry is the maximum phaseOnSpot along a single bead's axial
            % trajectory — i.e. the in-focus phase delay estimate per bead.
            % The distribution should be narrow and centred on the theoretically
            % expected value for your bead diameter and refractive index contrast.
        
            if ~isempty(allPeakPhaseOnSpot)
                FigHist = figure('Visible','off');
        
                subplot(1,2,1);
                histogram(allPeakPhaseOnSpot, 'Normalization', 'probability', ...
                          'FaceColor', [0.2 0.5 0.8], 'EdgeColor', 'none');
                xlabel('Peak phase on spot (rad)');
                ylabel('Probability');
                title('Peak phase — on spot');
                xline(nanmedian(allPeakPhaseOnSpot), 'r--', ...
                      ['Median = ' num2str(nanmedian(allPeakPhaseOnSpot), '%.3f') ' rad'], ...
                      'LabelVerticalAlignment', 'bottom');
        
                subplot(1,2,2);
                histogram(allPeakPhaseMax, 'Normalization', 'probability', ...
                          'FaceColor', [0.9 0.5 0.2], 'EdgeColor', 'none');
                xlabel('Peak phase max in patch (rad)');
                ylabel('Probability');
                title('Peak phase — patch max');
                xline(nanmedian(allPeakPhaseMax), 'r--', ...
                      ['Median = ' num2str(nanmedian(allPeakPhaseMax), '%.3f') ' rad'], ...
                      'LabelVerticalAlignment', 'bottom');
        
                sgtitle(sprintf('Peak phase delay per bead — all planes  (N = %d beads)', ...
                                numel(allPeakPhaseOnSpot)));
                saveas(FigHist, fullfile(FigFolder, 'PeakPhaseHistogram.png'));
                close(FigHist);
        
                fprintf('Peak phase (on spot):   median = %.4f rad,  mean = %.4f rad,  N = %d beads\n', ...
                        nanmedian(allPeakPhaseOnSpot), nanmean(allPeakPhaseOnSpot), numel(allPeakPhaseOnSpot));
                fprintf('Peak phase (patch max): median = %.4f rad,  mean = %.4f rad,  N = %d beads\n', ...
                        nanmedian(allPeakPhaseMax), nanmean(allPeakPhaseMax), numel(allPeakPhaseMax));
            else
                warning('PhaseCalibration: No tracks with >100 detections found — histogram skipped.');
            end
        
            % --- Save results ---
            FileNameSave = fullfile(FigFolder, 'ResultsPhaseCalibration.mat');
            save(FileNameSave, 'tracks');
        
        end
    end
end

