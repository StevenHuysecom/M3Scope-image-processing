% -------------------------------------------------------------------------
% TARDISanalysis.runVisualisations
% Recreate the three standard TARDIS figures from a results struct as
% returned by runTARDISanalysis.
%
% Usage:
%   TARDISanalysis.runVisualisations(results)
%
% Produces:
%   1. Final-fit visualisation      (TARDISanalysis.Visualisation_FF)
%   2. Estimation/BG-subtract fit   (TARDISanalysis.Visualisation_HO_BGsubtract)
%   3. Jump-distance histograms     (TARDISanalysis.Visualisation_JDs)
% -------------------------------------------------------------------------
function runVisualisations(results)

extrainfo.Data.settingsURDA = results.settings;

% --- 1. Final fit ------------------------------------------------------
if ~isempty(results.Visualisation_FF_outputCell)
    if isfield(results.settings, 'customPDF') && ~isequal(results.settings.customPDF, 0)
        TARDISanalysis.Visualisation_FF_customPDF('', '', results.Visualisation_FF_outputCell);
    else
        TARDISanalysis.Visualisation_FF('', '', results.Visualisation_FF_outputCell);
    end
end

% --- 2. Estimation fit / background subtraction -------------------------
v = results.Visualisation_HO_outputCell;
if ~isempty(v) && isstruct(v)
    TARDISanalysis.Visualisation_HO_BGsubtract('', '', v.bgbinningnr, v.dt_arr, ...
        v.JDarrBG, v.maxdist, v.minlogpoint, ...
        v.linorlogBGsubtract, v.bgarr, v.JDarrSignalCell, ...
        v.signalCurve_interp, v.stepsizearraytrue, v.bgratios, v.startpointBG, ...
        extrainfo);
end

% --- 3. Jump-distance histograms ---------------------------------------
if ~isempty(results.JDonlydata)
    TARDISanalysis.Visualisation_JDs('', '', results.JDonlydata{1}, extrainfo);
end
end
