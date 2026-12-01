function [FilePath, Experiment, Filename, Dimension, ExpTime, Temp, Radius, Radius2, DiffFit, MinSize, Ext, ParticleType, path2RotCal, CutTraces, ExpModal, StepsizeAnalysis] = CalcMSDinfoGUI()

    % Initialize default outputs
    FilePath = '';
    Experiment = '';
    Filename = '';
    Dimension = '';
    ExpTime = NaN;
    Temp = NaN;
    Radius = NaN;
    Radius2 = NaN;
    DiffFit = NaN;
    MinSize = NaN;
    Ext = '';
    ParticleType = '';
    path2RotCal = '';
    CutTraces = NaN;
    ExpModal = '';
    StepsizeAnalysis = '';

    % Create UI Figure
    fig = uifigure('Name', 'Parameter Input', ...
                   'Position', [100 100 450 750]);

    y = 700; dy = 40;

    % FilePath
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'File Path:');
    editFilePath = uieditfield(fig, 'text', 'Position', [150 y 260 22], 'Value', 'F:\Polymer Dynamics\20251004\PAA_1x_bAA\time3');

    % Experiment
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Experiment:');
    dropdownExperiment = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'Tracking', 'Tracking-Segmentation', 'Tracking-Phase', 'Rotational Tracking', 'Dual color tracking'}, ...
        'Value', 'Dual color tracking');

    % Filename
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Filename:');
    dropdownFilename = uidropdown(fig, 'Position', [150 y 260 22],...
        'Items', {'trackResults', 'TracesWMask', 'TraceswPhase', 'traces3D_'}, ...
        'Value', 'traces3D_');

    % Dimension
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Dimension:');
    dropdownDimension = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'2D', '3D'}, 'Value', '3D');

    % ExpTime
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'ExpTime (s):');
    editExpTime = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 0.050);

    % Temp
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Temp (K):');
    editTemp = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 296.15);

    % Radius
    y = y - dy;
    labelRadius = uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Radius (µm):');
    editRadiusNumeric = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 0.050);
    editRadiusArray   = uieditfield(fig, 'text', 'Position', [150 y 260 22], 'Value', '[184 92]', 'Visible', 'off');

    % Radius2 (initially hidden)
    y = y - dy;
    labelRadius2 = uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Radius 2 (µm):', 'Visible', 'off');
    editRadius2 = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 0.250, 'Visible', 'off');

    % DiffFit
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'DiffFit:');
    editDiffFit = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 4);

    % MinSize
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'MinSize:');
    editMinSize = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 20);

    % CutTraces
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'CutTraces:');
    editCutTraces = uieditfield(fig, 'numeric', 'Position', [150 y 260 22], 'Value', 50);

    % Extension
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Extension:');
    dropdownExt = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'.mat', '.csc', '.xlsx'}, 'Value', '.mat');

    % StepsizeAnalysis (new)
    y = y - dy;
    uilabel(fig, 'Position', [20 y 120 22], 'Text', 'StepsizeAnalysis:');
    dropdownStepsize = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'on', 'off'}, 'Value', 'on');

    % ParticleType (hidden)
    y = y - dy;
    labelParticleType = uilabel(fig, 'Position', [20 y 120 22], 'Text', 'Particle Type:', 'Visible', 'off');
    dropdownParticleType = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'Bipyramid', 'ellipsoid', 'rod', 'cilinder'}, ...
        'Value', 'Bipyramid', 'Visible', 'off');

    % path2RotCal (hidden)
    y = y - dy;
    labelPath2RotCal = uilabel(fig, 'Position', [20 y 120 22], 'Text', 'path2RotCal:', 'Visible', 'off');
    editPath2RotCal = uieditfield(fig, 'text', 'Position', [150 y 260 22], 'Value', '', 'Visible', 'off');

    % ExpModal (hidden)
    y = y - dy;
    labelExpModal = uilabel(fig, 'Position', [20 y 120 22], 'Text', 'ExpModal:', 'Visible', 'off');
    dropdownExpModal = uidropdown(fig, 'Position', [150 y 260 22], ...
        'Items', {'Test', 'Single Exponential', 'Bi Exponential', 'Stretched Exponential'}, ...
        'Value', 'Single Exponential', 'Visible', 'off');

    % OK button
    btnOK = uibutton(fig, 'push', 'Text', 'OK', ...
        'Position', [170 y - 50 100 30], ...
        'ButtonPushedFcn', @(btn,event) submitCallback());

    % Show/hide extra fields when Experiment changes
    dropdownExperiment.ValueChangedFcn = @(dd,event) toggleExperimentFields();

    % ---------------------------------------------------------
    % FIX: Apply visibility rules immediately based on default
    % ---------------------------------------------------------
    toggleExperimentFields();

    % Toggle function
    function toggleExperimentFields()
        switch dropdownExperiment.Value

            case 'Rotational Tracking'
                labelParticleType.Visible = 'on';
                dropdownParticleType.Visible = 'on';
                labelPath2RotCal.Visible = 'on';
                editPath2RotCal.Visible = 'on';
                labelExpModal.Visible = 'on';
                dropdownExpModal.Visible = 'on';
                editRadiusNumeric.Visible = 'off';
                editRadiusArray.Visible = 'on';
                labelRadius.Text = 'Radius array:';
                labelRadius2.Visible = 'off';
                editRadius2.Visible = 'off';

            case 'Dual color tracking'
                labelParticleType.Visible = 'off';
                dropdownParticleType.Visible = 'off';
                labelPath2RotCal.Visible = 'off';
                editPath2RotCal.Visible = 'off';
                labelExpModal.Visible = 'off';
                dropdownExpModal.Visible = 'off';
                editRadiusNumeric.Visible = 'on';
                editRadiusArray.Visible = 'off';
                labelRadius.Text = 'Radius (µm):';
                labelRadius2.Visible = 'on';
                editRadius2.Visible = 'on';

            otherwise
                labelParticleType.Visible = 'off';
                dropdownParticleType.Visible = 'off';
                labelPath2RotCal.Visible = 'off';
                editPath2RotCal.Visible = 'off';
                labelExpModal.Visible = 'off';
                dropdownExpModal.Visible = 'off';
                editRadiusNumeric.Visible = 'on';
                editRadiusArray.Visible = 'off';
                labelRadius.Text = 'Radius (µm):';
                labelRadius2.Visible = 'off';
                editRadius2.Visible = 'off';
        end
    end

    % Block execution until OK is pressed
    uiwait(fig);

    % Submit callback
    function submitCallback()
        FilePath = editFilePath.Value;
        Experiment = dropdownExperiment.Value;
        Filename = dropdownFilename.Value;
        Dimension = dropdownDimension.Value;
        ExpTime = editExpTime.Value;
        Temp = editTemp.Value;
        DiffFit = editDiffFit.Value;
        MinSize = editMinSize.Value;
        Ext = dropdownExt.Value;
        CutTraces = editCutTraces.Value;
        StepsizeAnalysis = dropdownStepsize.Value;

        if CutTraces == 0
            CutTraces = NaN;
        end

        if strcmp(Experiment, 'Rotational Tracking')
            ParticleType = dropdownParticleType.Value;
            path2RotCal = editPath2RotCal.Value;
            Radius = str2num(editRadiusArray.Value);
            Radius2 = NaN;
            ExpModal = dropdownExpModal.Value;

        elseif strcmp(Experiment, 'Dual color tracking')
            Radius = editRadiusNumeric.Value;
            Radius2 = editRadius2.Value;
            ExpModal = '';

        else
            Radius = editRadiusNumeric.Value;
            Radius2 = NaN;
            ExpModal = '';
        end

        uiresume(fig);
        delete(fig);
    end
end
