% -------------------------------------------------------------------------
% TARDISanalysis.TARDIS
% Thin wrapper around the TARDIS engine (URDA_HO_FF_function), kept so that
% the original TARDIS call signature keeps working inside the package.
%
% Usage:
%   [...] = TARDISanalysis.TARDIS(poslist, settingsTARDIS)
%
% poslist          N-by-3 (or N-by-4) matrix: [frame, x(m), y(m), (z(m))]
% settingsTARDIS   settings struct, see TARDISanalysis.GenerateTARDISsettings
%
% TARDIS (temporal analysis of relative distances in sptPALM)
% Koen J.A. Martens et al., 2022 - https://github.com/kjamartens/TARDIS_public
% -------------------------------------------------------------------------
function [parameters, parametersCI, paramEsts, HOfitCI, tottime, time, bgarr, truthoffsetpartial, ...
    Visualisation_HO_outputCell, Visualisation_FF_outputCell, anaDDAvisInfoHO, anaDDAvisInfoFF, ...
    JDonlydata, SwiftParameters, MHTparameters] = TARDIS(poslist, settingsTARDIS)

if nargin < 2 || isempty(settingsTARDIS)
    settingsTARDIS = TARDISanalysis.GenerateTARDISsettings();
end

[parameters, parametersCI, paramEsts, HOfitCI, tottime, time, bgarr, truthoffsetpartial, ...
    Visualisation_HO_outputCell, Visualisation_FF_outputCell, anaDDAvisInfoHO, anaDDAvisInfoFF, ...
    JDonlydata, SwiftParameters, MHTparameters] = ...
    TARDISanalysis.URDA_HO_FF_function(poslist, settingsTARDIS);
end
