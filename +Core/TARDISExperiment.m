classdef TARDISExperiment < handle

    properties
    
    path
    ext
    TARDISMovies
    cal2D
    info
    ZCal
    SRCal
    SRCal2
    traces3D
    traces3Dcommon
    MSD
        
    end

     methods
         function obj = TARDISExperiment(folder2Data,cal2D,info,SRCalPath,zCalPath, q, infoChannel)
            obj.path = folder2Data.path;
            obj.ext  = folder2Data.ext;
            obj.info = info;
            if ~isempty(infoChannel)
                obj.info = cell2struct([struct2cell(info); struct2cell(infoChannel)], ...
                         [fieldnames(info); fieldnames(infoChannel)], 1);
            end
            obj.cal2D = cal2D;
            obj.ZCal = zCalPath;
            SRCalPath = {SRCalPath, q};
            obj.SRCal = SRCalPath; 
            % obj.SRCal2 = SRCalPath;
        end

        %Set function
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

        function set.SRCal(obj,SRCal)
            if isempty(SRCal)
                obj.SRCal.cal = SRCal;
                obj.SRCal.path = SRCal;
            elseif isempty(SRCal{1,1})
                obj.SRCal.cal = SRCal;
                obj.SRCal.path = SRCal;
            else
                assert(isfolder(SRCal{1}), 'The given path is not a folder');
               

                q = SRCal{2};
                    %Check Given path
                    [file2Analyze] = Core.Movie.getFileInPath(SRCal{1},append('SRCalibration', num2str(q), '.mat'));
    
                    if isempty(file2Analyze)
                        error('No SR calibration file found in the given folder');
                    else
                        fileName = [file2Analyze.folder filesep file2Analyze.name];
                        cal = load(fileName);
                        field = fieldnames(cal);
                        cal = cal.(field{1});
                        assert(and(isstruct(cal), and(isfield(cal,'trans'),isfield(cal,'rot'))),...
                            'SR calibration is supposed to be a struct with 2 fields');
    
                        obj.SRCal.cal = cal;
                        obj.SRCal.path = SRCal{1};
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


        function retrieveMovies(obj)
            %we get the zCalibration directory
            folder2Mov = dir(obj.path);
            folder2Mov = folder2Mov(cell2mat({folder2Mov.isdir}));
            %loop through the content of the directory

            %Load the movies for planes 1-8
            for i = 3:size(folder2Mov,1)
                %Check if the directory
                folderPath = [folder2Mov(i).folder filesep folder2Mov(i).name];
                file2Analyze = Core.Movie.getFileInPath(folderPath,obj.ext);
               
                if ~isempty(file2Analyze)
                    
                    count = 0;
                    count = count+1;
                    file.path = file2Analyze.folder;
                    file.ext  = obj.ext;
                    tmp = Core.MPTARDISMovie(file , obj.cal2D, obj.info, obj.SRCal{1,1}.path, obj.ZCal.path);
                    
                    if count == 1
                        tmp.giveInfo;
                    else
                        tmp.info = obj.TARDISMovies.(['mov' num2str(1)]).getInfo; 
                    end
                    tmp.calibrate;
                    obj.TARDISMovies.(['mov' num2str(((i-2)*2)-1)]) = tmp;

                else
                    
                    warning([folder2Mov(i).folder filesep folder2Mov(i).name ' did not contain any ' obj.ext ' file and is therefore ignored']);
                    
                end
                
            end                
            
            if isempty(obj.TARDISMovies)              
               error(['No %s was found for planes 9-16. Please check:\n',...
                   '1) that you gave the correct file extension.\n',...
                   '2) that you gave the path of a folder containing folders containing movies with the given extension'],obj.ext);        
                
            end
            disp('=======> DONE ! <========')
        end

        function retrieveTARDISData(obj,detectParam, TARDISParam, q)
            %Checking user input
            assert(nargin==4, 'retrieveZCalData expects 2 inputs, 1)detection Parameters, tardis parameter and q');
            %assert(and(isstruct(detectParam),and(isfield(detectParam,'chi2'),isfield(detectParam,'delta'))),'Detection parameter is expected to be a struct with 2 fields : "chi2"(~threshold for detection) and "delta"(size of window for test)');
            fieldsN = fieldnames(obj.TARDISMovies);
            %Extraction of Data
            nfields = numel(fieldsN);
            allTraces = [];
            for i = 1: nfields
                
                try
                    
                    disp(['Retrieving data from TARDIS file ' num2str(i) ' / ' num2str(nfields) ' ...']);
                    currentTARDISMov = obj.TARDISMovies.(fieldsN{i});

                    if strcmp(obj.info.runMethod, 'load')
                        filename1 = append(currentTARDISMov.raw.movInfo.Path, filesep, 'calibrated', num2str(q), filesep,  'candidatePos.mat');
                        if exist(filename1)
                            run = 1;
                        else
                            run = 0;
                        end
                        filename2 = append(currentTARDISMov.raw.movInfo.Path, filesep, 'calibrated', num2str(q), filesep,  'SRLocPos.mat');
                        if exist(filename2)
                            run  = 2;
                        end
                        filename3 = append(currentTARDISMov.raw.movInfo.Path, filesep, 'calibrated', num2str(q), filesep,  'particle.mat');
                        if exist(filename3)
                            run  = 3;
                            load(filename3);
                            if isfield(particle, "SRList")
                                run = 4;
                            end
                        end
                        filename5 = append(currentTARDISMov.raw.movInfo.Path, filesep, 'calibrated', num2str(q), filesep,  'TARDISResults.mat');
                        if exist(filename5)
                            run  = 5;
                        end
                    else
                        run = 0;
                    end

                    if run < 1

                        if isempty(currentTARDISMov.calibrated{1,1})
                            load(append(currentTARDISMov.raw.movInfo.Path, filesep, 'calibrated', num2str(q), filesep,...
                                'calibrated', num2str(q), '.mat'));
                            currentTARDISMov.calibrated{1,1} = calib;
                        end
                        currentTARDISMov.findCandidatePos(detectParam, q);
                        currentTARDISMov.showCandidateSingleChan(obj.info.TestFrame, q);
                    else
                        load(filename1)
                        currentTARDISMov.candidatePos = candidate;
                        disp('Found candidate file - loaded it')
                    end

                    if strcmp(detectParam.fitting, 'on')
                        if run < 2
                            currentTARDISMov.SRLocalizeCandidate(detectParam, q);
                            refPlane = round(currentTARDISMov.calibrated{1,1}.nPlanes/2);
                            rot = true;
                            currentTARDISMov.applySRCal(rot,refPlane);
                            currentTARDISMov.applyZCal;
                        else
                            load(filename2)
                            currentTARDISMov.corrLocPos = locPos;
                            currentTARDISMov.unCorrLocPos = locPos;
                            disp('Found localisation positions file - loaded it')
                        end
    
                        if run < 3 
                            if strcmp(obj.info.frame2Load, 'all')
                                frames = 1:currentTARDISMov.calibrated{1,1}.nFrames;
                            elseif isa(obj.info.frame2Load, 'double')
                                frames = obj.info.frame2Load;
                            end
                            currentTARDISMov.consolidatePlanes(frames,detectParam,q)
                        else 
                            load(filename3)
                            currentTARDISMov.particles = particle;
                            disp('Found particle file - loaded it')
                        end
    
                        if run < 4
                            currentTARDISMov.superResolve(q);
                            currentTARDISMov.correctDrift;
                        end
                    else
                        currentTARDISMov.ConvCandToPart;
                        disp('Not TARDIS NPs but irregular shapes - no fitting')
                    end

                    if run < 5
                        currentTARDISMov.runTARDISanalysis;
                    else
                        load(filename5);
                        currentTARDISMov.TARDISResults = TARDISResults;
                        disp('Found TARDIS file - loaded it')
                    end
                       
                catch
                    disp(['TARDIS in file ' num2str(i) ' / ' num2str(nfields) ' failed']);
                end

            end
            
            
            filename = [obj.path filesep 'traces3D_', num2str(q), '.mat'];
            save(filename,'allTraces');
            
            
            disp('=================> DONE <===================');
        end   
     end
end

