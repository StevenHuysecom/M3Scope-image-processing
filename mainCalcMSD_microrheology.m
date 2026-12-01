clc ;
clear ;
close all;

[raw.FilePath, info.Experiment, info.FilenameRaw, info.Dimension, info.expTime, info.Temp, info.Radius1, info.Radius2, info.DiffFit, info.MinSize, info.Ext, info.ParticleType, info.path2RotCal, info.CutTraces, info.ExpModel, info.StepsizeAnalysis] = UserInput.CalcMSDinfoGUI;

MainFolder = 'D:\polymer_dynamics_PAA_multiplane';
SubFolders = {'20260811_PAA_NPs', '20260818_PAA_NPs'}; %
SubSubFolders = {'1x_normal_PAA', 'half_bAA', 'half_AA_good', 'third_AA_good', 'third_bAA_good'}; 
ExpTimes = 0.05;
% CutTraces = [50];

for i = 1:numel(SubFolders)
    for j = 1:numel(SubSubFolders)
        try
            raw.FilePath = append(MainFolder, filesep, SubFolders{i}, filesep, SubSubFolders{j});
            info.exptime = 0.05;
            info.CutTraces = 50;
            info.FilenameRaw = "traces3D_";
    
            Microrheology = MicrorheologyAnalysis.Microrheology(raw, info);
            Microrheology.setMovies;
            Microrheology.RunAnalysis;
        catch
        end
    end
end
