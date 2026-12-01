clc 
clear 
close all;
%calibration info
path2ZCal = [];
path2SRCal = [];
path2Cal = 'S:\Dual Color\20250121_dualcolor\2DCal';  

%file info
file.path = 'S:\Dual Color\test\3_min\3_min';
[info, info1, info2, file] = UserInput.infoGUI(file);
 

%% create experiments
MultiModalExp = Core.MultiModalExperiment(file,path2Cal, info, info1, info2,path2SRCal,path2ZCal);

%% get Movies
MultiModalExp.RetrieveMovies;
MultiModalExp.RunAnalysis;
disp('=== Analysis done ===')

