function PlotFigure2_MotionClassification
%PLOTFIGURE2_MOTIONCLASSIFICATION  Figure 2, pooled over every selected sample.
%
%   Loops over MainFolders x SubFolders, loads the
%   NanoparticleAnalysisResults_v4.mat that mainCalcMSD_segmentation.m now
%   writes INTO each sample folder, pools every trace, and builds the figure
%   from the whole selection.
%
%   Each panel is written separately, as a PNG and as an SVG, so the SVG can
%   be opened in Illustrator and the panels assembled by hand.
%
%   Panels
%     a  two example trajectories at the same scale, coloured by P(active)
%     b  step-length distributions of those two traces (they overlap)
%     c  step lengths of all segments after dividing by sigma1 of each trace,
%        against the parameter-free Rayleigh(1) prediction
%     d  cos(turning angle) of the same segments against the uniform prediction
%     e  MSD against lag inside active and passive segments
%     f  precision / recall benchmark (numbers from the synthetic validation,
%        edit BENCH below if you re-run mainCalcMSD_validateAlgorithm)
%
%   Steven Huysecom, 2026

%% ========================= USER SETTINGS ===============================
% Which samples go into the figure. Comment out the ones you want left out.
MainFolders = {'E:\MultiColor - lysosome tracking\20260807_summer\20260730', ...
               'E:\MultiColor - lysosome tracking\20260807_summer\20260806_balls'};
SubFolders  = {'A549_NB_100ms_', 'A549_NR', 'HepG2_NB_100ms_', 'HepG2_NB_100ms_CytoD', ...
               'HepG2_NR', 'HepG2_NR_CytoD', 'A549_100ms', 'A549_100ms_NOC', ...
               'A549_100ms_replenish', 'HepG2_100ms', 'HepG2_100ms_2', ...
               'HepG2_100ms_2_NOC', 'HepG2_100ms_NOC', 'HepG2_100ms_replenished', ...
               'HepG2_100ms_starved'};

RESULTS_NAME = 'NanoparticleAnalysisResults_v4.mat';
OUT_DIR      = fullfile(pwd, 'Figure2_panels');

THR_ACTIVE   = 0.90;   % posterior above which a step counts as active
THR_PASSIVE  = 0.10;   % posterior below which a step counts as passive
MIN_TRACE    = 60;     % frames; traces shorter than this are skipped here
MIN_SEG      = 8;      % min steps in a segment for panels c and d
MIN_SEG_MSD  = 12;     % min steps in a segment for panel e
LAGS         = 1:10;   % lags for panel e

SIGLOC_QUANT = 0.25;   % low quantile across traces (see globalSigmaLoc)
STEP_QUANT   = 0.70;   % only steps below this quantile enter the sigma_loc fit

% Example traces for panels a and b, named rather than indexed so they stay
% valid when the selection above changes. Leave any field empty to let the
% script search the pooled set (slowest active run; largest-stepped passive
% trace); it prints what it chose so it can be pinned here afterwards.
PIN_ACTIVE   = struct('sample', '', 'movie', '', 'trace', NaN);
PIN_PASSIVE  = struct('sample', '', 'movie', '', 'trace', NaN);

% Panel f numbers: precision and recall of each approach.
BENCH.name = {sprintf('step\nsize'), sprintf('direction-\nality'), ...
              sprintf('this work\nP > 0.5'), sprintf('this work\nP > 0.7')};
BENCH.prec = [0.44 0.77 0.96 0.99];
BENCH.rec  = [0.49 0.65 0.82 0.75];

% Appearance
COL_ACT  = [232 118  26]/255;   % orange
COL_PAS  = [ 44 111 187]/255;   % blue
COL_GREY = [154 160 166]/255;
PANEL_CM = [6.2 5.2];           % width, height of each panel in centimetres
FONT     = 7;

%% ========================= COLLECT EVERY SAMPLE =========================
nMain = numel(MainFolders);
nSub  = numel(SubFolders);
bucket      = cell(1, nMain*nSub);
sampleName  = cell(1, nMain*nSub);
samplePath  = cell(1, nMain*nSub);
nb = 0;

fprintf('=== Loading samples ===\n');
for mi = 1:nMain
    for si = 1:nSub
        baseDir = fullfile(MainFolders{mi}, SubFolders{si});
        matPath = fullfile(baseDir, RESULTS_NAME);
        if ~isfile(matPath)
            fprintf('  %-28s  no %s - skipped\n', SubFolders{si}, RESULTS_NAME);
            continue
        end
        S = load(matPath, 'DATA');
        if ~isfield(S, 'DATA') || isempty(S.DATA)
            warning('%s holds no DATA - skipped.', matPath);
            continue
        end
        D = S.DATA;  clear S

        sx = {}; sy = {}; ss = {}; sD = []; smov = {}; str_ = [];
        for fi = 1:numel(D)
            if isempty(D(fi).name), continue; end
            if ~isfield(D(fi), 'rawTraces'), continue; end
            for ti = 1:numel(D(fi).rawTraces)
                t = D(fi).rawTraces{ti};
                if ~isstruct(t) || ~isfield(t, 'x'), continue; end
                if numel(t.x) < MIN_TRACE, continue; end
                if ~isfield(D(fi), 'frameScoreS5') || ...
                   ti > numel(D(fi).frameScoreS5) || ...
                   isempty(D(fi).frameScoreS5{ti}), continue; end
                sc = D(fi).frameScoreS5{ti}(:);
                if numel(sc) < numel(t.x) - 1, continue; end

                Dt = NaN;
                if isfield(D(fi), 'segD') && ti <= numel(D(fi).segD)
                    Dt = D(fi).segD(ti);
                end
                if ~isfinite(Dt) || Dt <= 0, Dt = 1e-9; end

                sx{end+1}  = double(t.x(:));            %#ok<AGROW>
                sy{end+1}  = double(t.y(:));            %#ok<AGROW>
                ss{end+1}  = sc(1:numel(t.x)-1);        %#ok<AGROW>
                sD(end+1)  = Dt;                        %#ok<AGROW>
                smov{end+1}= D(fi).name;                %#ok<AGROW>
                str_(end+1)= ti;                        %#ok<AGROW>
            end
        end
        clear D

        if isempty(sx)
            fprintf('  %-28s  no usable traces\n', SubFolders{si});
            continue
        end
        % Built by assignment, not struct(): struct('x',{sx}) would treat the
        % cell as a distribution list and return a 1-by-numel(sx) struct array.
        nb = nb + 1;
        bk = struct();
        bk.x = sx;  bk.y = sy;  bk.s = ss;
        bk.D = sD;  bk.movie = smov;  bk.trace = str_;
        bucket{nb}     = bk;
        sampleName{nb} = SubFolders{si};
        samplePath{nb} = baseDir;
        fprintf('  %-28s  %5d traces\n', SubFolders{si}, numel(sx));
    end
end

if nb == 0
    error(['No results files found. Run mainCalcMSD_segmentation.m first, or ' ...
           'check MainFolders / SubFolders at the top of this script.']);
end
bucket     = bucket(1:nb);
sampleName = sampleName(1:nb);
samplePath = samplePath(1:nb); %#ok<NASGU>

B       = [bucket{:}];
allX    = [B.x];
allY    = [B.y];
allS    = [B.s];
allD    = [B.D];
allMov  = [B.movie];
allTr   = [B.trace];
allSamp = [];
for k = 1:nb
    allSamp = [allSamp, repmat(k, 1, numel(bucket{k}.x))]; %#ok<AGROW>
end
nTr = numel(allX);
fprintf('  ----\n  %d samples, %d traces pooled\n\n', nb, nTr);

outDir = ensureWritableDir(OUT_DIR);
fprintf('Panels will be written to:\n  %s\n', outDir);

%% ========================= LOCALISATION NOISE ===========================
% For free Brownian motion plus independent localisation noise,
%     E[dr_n . dr_{n+1}] = -2 sigma_loc^2
% A LOW quantile across traces is taken because confinement makes the same
% dot product more negative, so caged traces over-estimate sigma_loc.
vals = nan(nTr, 1);
for k = 1:nTr
    dx = diff(allX{k});  dy = diff(allY{k});
    if numel(dx) < 5, continue; end
    d  = dx(1:end-1).*dx(2:end) + dy(1:end-1).*dy(2:end);
    sl = hypot(dx, dy);
    t  = quantile(sl, STEP_QUANT);
    ok = (sl(1:end-1) < t) & (sl(2:end) < t);
    if sum(ok) < 5, continue; end
    vals(k) = mean(d(ok));
end
vals     = vals(isfinite(vals));
perTrace = sqrt(max(-vals/2, 0));
SIG_LOC  = quantile(perTrace, SIGLOC_QUANT);
fprintf('sigma_loc = %.1f nm  (from %d traces)\n', SIG_LOC, numel(perTrace));

%% ========================= GATHER STATISTICS ============================
rhoA = []; rhoP = []; cosA = []; cosP = [];
msdA = zeros(0, numel(LAGS));  msdP = zeros(0, numel(LAGS));
medStep = nan(1, nTr);  medActStep = nan(1, nTr);
fAct    = nan(1, nTr);  maxS       = nan(1, nTr);

for k = 1:nTr
    x = allX{k};  y = allY{k};  s = allS{k};
    dx = diff(x);  dy = diff(y);
    sl = hypot(dx, dy);
    sig1 = sqrt(2*allD(k) + 2*SIG_LOC^2);

    % cos(turning angle), NaN for the first step and for zero-length steps
    c   = nan(size(sl));
    den = sl(1:end-1).*sl(2:end);
    ok  = den > 0;
    dot = dx(1:end-1).*dx(2:end) + dy(1:end-1).*dy(2:end);
    cc  = nan(numel(sl)-1, 1);
    cc(ok) = dot(ok) ./ den(ok);
    c(2:end) = max(-1, min(1, cc));

    mAct = s >  THR_ACTIVE;
    mPas = s <  THR_PASSIVE;

    segA = runsOf(mAct, MIN_SEG);
    segP = runsOf(mPas, MIN_SEG);
    for q = 1:size(segA,1)
        a = segA(q,1);  b = segA(q,2);
        rhoA = [rhoA; sl(a:b)/sig1];            %#ok<AGROW>
        cosA = [cosA; c(min(a+1,b):b)];         %#ok<AGROW>
    end
    for q = 1:size(segP,1)
        a = segP(q,1);  b = segP(q,2);
        rhoP = [rhoP; sl(a:b)/sig1];            %#ok<AGROW>
        cosP = [cosP; c(min(a+1,b):b)];         %#ok<AGROW>
    end

    msdA = [msdA; msdCurves(x, y, runsOf(mAct, MIN_SEG_MSD), LAGS)]; %#ok<AGROW>
    msdP = [msdP; msdCurves(x, y, runsOf(mPas, MIN_SEG_MSD), LAGS)]; %#ok<AGROW>

    medStep(k) = median(sl);
    fAct(k)    = mean(mAct);
    maxS(k)    = max(s);
    if sum(mAct) > 4, medActStep(k) = median(sl(mAct)); end
end
cosA = cosA(isfinite(cosA));
cosP = cosP(isfinite(cosP));

fprintf('segments: %d active steps, %d passive steps\n', numel(rhoA), numel(rhoP));
fprintf('median rho  active %.2f  passive %.2f  (Rayleigh(1) = 1.18)\n', ...
        median(rhoA), median(rhoP));
fprintf('mean cos(theta)  active %+.3f  passive %+.3f\n', mean(cosA), mean(cosP));

%% ========================= PICK THE EXAMPLES ============================
iA = findPinned(PIN_ACTIVE,  sampleName, allSamp, allMov, allTr);
iP = findPinned(PIN_PASSIVE, sampleName, allSamp, allMov, allTr);

if isnan(iA) || isnan(iP)
    okA = fAct > 0.15 & isfinite(medActStep);
    okP = maxS < 0.20;
    if ~any(okA) || ~any(okP)
        error(['No suitable example pair in this selection: %d traces pass the ' ...
               'active test, %d the passive test.'], sum(okA), sum(okP));
    end
    if isnan(iA)
        cand = find(okA);  [~, j] = min(medActStep(cand));  iA = cand(j);
    end
    if isnan(iP)
        cand = find(okP);  [~, j] = max(medStep(cand));     iP = cand(j);
    end
    fprintf(['picked examples (pin these at the top to freeze the figure):\n' ...
             '  PIN_ACTIVE  = struct(''sample'',''%s'',''movie'',''%s'',''trace'',%d);\n' ...
             '  PIN_PASSIVE = struct(''sample'',''%s'',''movie'',''%s'',''trace'',%d);\n'], ...
            sampleName{allSamp(iA)}, allMov{iA}, allTr(iA), ...
            sampleName{allSamp(iP)}, allMov{iP}, allTr(iP));
end

xa = allX{iA};  ya = allY{iA};  sa = allS{iA};  Da = allD(iA);
xp = allX{iP};  yp = allY{iP};  sp = allS{iP};  Dp = allD(iP);
stepA = hypot(diff(xa), diff(ya));
stepP = hypot(diff(xp), diff(yp));
fprintf('example A: %s / %s / trace %d - median step %.0f nm, D %.0f, sigma1 %.0f nm\n', ...
        sampleName{allSamp(iA)}, allMov{iA}, allTr(iA), median(stepA), Da, ...
        sqrt(2*Da + 2*SIG_LOC^2));
fprintf('example B: %s / %s / trace %d - median step %.0f nm, D %.0f, sigma1 %.0f nm\n', ...
        sampleName{allSamp(iP)}, allMov{iP}, allTr(iP), median(stepP), Dp, ...
        sqrt(2*Dp + 2*SIG_LOC^2));

CMAP = buildCmap(COL_PAS, COL_ACT);

%% ========================= PANEL a ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
OFFX = 2150;  OFFY = -520;
colourLine(ax, xa, ya, sa, CMAP);
colourLine(ax, xp + OFFX, yp + OFFY, sp, CMAP);
text(ax, mean(xa), max(ya)+170, 'motor-driven', 'HorizontalAlignment', 'center', ...
     'FontSize', FONT-0.5);
text(ax, mean(xp)+OFFX, max(yp)+OFFY+170, 'diffusive', ...
     'HorizontalAlignment', 'center', 'FontSize', FONT-0.5);
plot(ax, [1450 1950], [-1250 -1250], 'k-', 'LineWidth', 1.6);
text(ax, 1700, -1180, '500 nm', 'HorizontalAlignment', 'center', 'FontSize', FONT-1);
colormap(ax, CMAP);  clim(ax, [0 1]);
cb = colorbar(ax, 'southoutside', 'Ticks', [0 0.5 1]);
cb.Label.String = 'P(active)';  cb.FontSize = FONT-1;
daspect(ax, [1 1 1]);  axis(ax, 'off');
xlim(ax, [-250 2500]);  ylim(ax, [-1320 420]);
savePanel(f, outDir, 'Fig2a_trajectories');

%% ========================= PANEL b ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
edges = linspace(0, 250, 30);
histogram(ax, stepP, edges, 'Normalization', 'pdf', 'FaceColor', COL_PAS, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', 'DisplayName', 'diffusive');
histogram(ax, stepA, edges, 'Normalization', 'pdf', 'FaceColor', COL_ACT, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', 'DisplayName', 'motor-driven');
xline(ax, median(stepP), '--', 'Color', COL_PAS, 'LineWidth', 0.9, ...
      'HandleVisibility', 'off');
xline(ax, median(stepA), '--', 'Color', COL_ACT, 'LineWidth', 0.9, ...
      'HandleVisibility', 'off');
xlabel(ax, 'step length (nm)');  ylabel(ax, 'density');
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', FONT-1);
normText(ax, [0.97 0.63], sprintf('medians\n%.0f nm vs %.0f nm', ...
         median(stepA), median(stepP)), 'k', FONT-1);
tidy(ax, FONT);
savePanel(f, outDir, 'Fig2b_rawSteps');

%% ========================= PANEL c ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
edges = linspace(0, 8, 41);
histogram(ax, rhoP, edges, 'Normalization', 'pdf', 'FaceColor', COL_PAS, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', ...
          'DisplayName', sprintf('passive (n = %d)', numel(rhoP)));
histogram(ax, rhoA, edges, 'Normalization', 'pdf', 'FaceColor', COL_ACT, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', ...
          'DisplayName', sprintf('active (n = %d)', numel(rhoA)));
r = linspace(0, 8, 400);
plot(ax, r, r.*exp(-r.^2/2), 'k-', 'LineWidth', 1.1, ...
     'DisplayName', 'Rayleigh(1), Brownian');
xlabel(ax, '\rho = step / \sigma_1 of that lysosome');  ylabel(ax, 'density');
xlim(ax, [0 8]);
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', FONT-1);
tidy(ax, FONT);
savePanel(f, outDir, 'Fig2c_normalisedSteps');

%% ========================= PANEL d ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
edges = linspace(-1, 1, 25);
histogram(ax, cosP, edges, 'Normalization', 'pdf', 'FaceColor', COL_PAS, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', 'DisplayName', 'passive');
histogram(ax, cosA, edges, 'Normalization', 'pdf', 'FaceColor', COL_ACT, ...
          'FaceAlpha', 0.55, 'EdgeColor', 'none', 'DisplayName', 'active');
yline(ax, 0.5, 'k-', 'LineWidth', 1.1, 'HandleVisibility', 'off');
text(ax, -0.95, 0.60, 'uniform (Brownian)', 'FontSize', FONT-1);
normText(ax, [0.97 0.93], sprintf('mean %+.2f', mean(cosA)), COL_ACT, FONT-1);
normText(ax, [0.97 0.85], sprintf('mean %+.2f', mean(cosP)), COL_PAS, FONT-1);
xlabel(ax, 'cos \theta  (turning angle)');  ylabel(ax, 'density');
legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', FONT-1);
tidy(ax, FONT);
savePanel(f, outDir, 'Fig2d_turningAngle');

%% ========================= PANEL e ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
plotBand(ax, LAGS, msdP, COL_PAS, sprintf('passive (n = %d)', size(msdP,1)));
plotBand(ax, LAGS, msdA, COL_ACT, sprintf('active (n = %d)',  size(msdA,1)));
plot(ax, LAGS, LAGS,    '--', 'Color', COL_GREY, 'LineWidth', 0.9, ...
     'HandleVisibility', 'off');
plot(ax, LAGS, LAGS.^2, ':',  'Color', 'k',      'LineWidth', 0.9, ...
     'HandleVisibility', 'off');
text(ax, 3.4, 20,  'm^2 (drift)',     'FontSize', FONT-1, 'Rotation', 38);
text(ax, 4.6, 2.6, 'm^1 (diffusion)', 'FontSize', FONT-1, 'Rotation', 20, ...
     'Color', COL_GREY);
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, 'lag m (frames)');  ylabel(ax, 'MSD(m) / MSD(1)');
legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', FONT-1);
tidy(ax, FONT);
savePanel(f, outDir, 'Fig2e_msdVsLag');

%% ========================= PANEL f ======================================
f = newPanel(PANEL_CM, FONT);
ax = axes(f); hold(ax, 'on');
xx = 1:numel(BENCH.prec);
b = bar(ax, xx, [BENCH.prec(:) BENCH.rec(:)], 1.0);
b(1).FaceColor = COL_ACT;  b(1).EdgeColor = 'none';  b(1).DisplayName = 'precision';
b(2).FaceColor = COL_PAS;  b(2).EdgeColor = 'none';  b(2).DisplayName = 'recall';
for k = 1:numel(xx)
    text(ax, b(1).XEndPoints(k), BENCH.prec(k)+0.03, sprintf('%.2f', BENCH.prec(k)), ...
         'HorizontalAlignment', 'center', 'FontSize', FONT-1.5);
    text(ax, b(2).XEndPoints(k), BENCH.rec(k)+0.03,  sprintf('%.2f', BENCH.rec(k)), ...
         'HorizontalAlignment', 'center', 'FontSize', FONT-1.5);
end
set(ax, 'XTick', xx, 'XTickLabel', BENCH.name);
ylim(ax, [0 1.2]);  ylabel(ax, 'score');
legend(ax, 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off', ...
       'FontSize', FONT-1);
tidy(ax, FONT);
savePanel(f, outDir, 'Fig2f_benchmark');

%% ========================= CAPTION NUMBERS ==============================
fprintf('\n--- numbers for the figure caption ---\n');
fprintf('  samples pooled      : %d  (%s)\n', nb, strjoin(sampleName, ', '));
fprintf('  trajectories        : %d\n', nTr);
fprintf('  sigma_loc           : %.1f nm\n', SIG_LOC);
fprintf('  example medians     : %.0f nm (active) vs %.0f nm (passive)\n', ...
        median(stepA), median(stepP));
fprintf('  median rho          : %.2f active, %.2f passive\n', ...
        median(rhoA), median(rhoP));
fprintf('  mean cos(theta)     : %+.2f active, %+.2f passive\n', ...
        mean(cosA), mean(cosP));
fprintf('  MSD segments        : %d active, %d passive\n', size(msdA,1), size(msdP,1));
fprintf('\nDone. 6 panels written as PNG and SVG.\n');
end
% ========================================================================
% ============================ LOCAL FUNCTIONS ===========================
% ========================================================================

function k = findPinned(pin, sampleName, allSamp, allMov, allTr)
%FINDPINNED  Index of a trace named by sample / movie / trace, else NaN.
k = NaN;
if ~isstruct(pin) || isempty(pin.sample) || isempty(pin.movie) || ...
        ~isfinite(pin.trace)
    return
end
si = find(strcmp(sampleName, pin.sample), 1);
if isempty(si)
    warning('Pinned sample "%s" is not in the current selection.', pin.sample);
    return
end
hit = find(allSamp == si & strcmp(allMov, pin.movie) & allTr == pin.trace, 1);
if isempty(hit)
    warning('Pinned trace %s / %s / %d not found; searching instead.', ...
            pin.sample, pin.movie, pin.trace);
    return
end
k = hit;
end


function seg = runsOf(mask, minLen)
%RUNSOF  Start and end indices of every true-run at least minLen long.
mask = mask(:)';
d    = diff([false mask false]);
a    = find(d ==  1);
b    = find(d == -1) - 1;
keep = (b - a + 1) >= minLen;
seg  = [a(keep)' b(keep)'];
end


function M = msdCurves(x, y, seg, lags)
%MSDCURVES  One row per segment: MSD(lag) normalised to MSD(1).
M = zeros(0, numel(lags));
for k = 1:size(seg, 1)
    xs = x(seg(k,1):seg(k,2)+1);
    ys = y(seg(k,1):seg(k,2)+1);
    v  = nan(1, numel(lags));
    for j = 1:numel(lags)
        m = lags(j);
        if numel(xs) <= m, continue; end
        v(j) = mean((xs(m+1:end)-xs(1:end-m)).^2 + (ys(m+1:end)-ys(1:end-m)).^2);
    end
    if isfinite(v(1)) && v(1) > 0 && sum(isfinite(v)) >= 6
        M(end+1, :) = v / v(1); %#ok<AGROW>
    end
end
end


function plotBand(ax, lags, M, col, name)
%PLOTBAND  Median curve with an interquartile band.
if isempty(M), return; end
md = median(M, 1, 'omitnan');
lo = prctile(M, 25, 1);
hi = prctile(M, 75, 1);
ok = isfinite(md) & isfinite(lo) & isfinite(hi);
fill(ax, [lags(ok) fliplr(lags(ok))], [lo(ok) fliplr(hi(ok))], col, ...
     'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, lags(ok), md(ok), '-o', 'Color', col, 'MarkerSize', 3, ...
     'MarkerFaceColor', col, 'LineWidth', 1.2, 'DisplayName', name);
end


function colourLine(ax, x, y, c, cmap)
%COLOURLINE  Line whose colour follows the per-step score c.
x = x(:)';  y = y(:)';  c = c(:)';
if numel(c) == numel(x) - 1, c = [c c(end)]; end
patch(ax, 'XData', [x NaN], 'YData', [y NaN], 'CData', [c NaN], ...
      'CDataMapping', 'scaled', 'FaceColor', 'none', 'EdgeColor', 'interp', ...
      'LineWidth', 1.2, 'HandleVisibility', 'off');
colormap(ax, cmap);
end


function cmap = buildCmap(c0, c1)
%BUILDCMAP  blue -> light grey -> orange
mid = [0.86 0.86 0.86];
n   = 128;
t   = linspace(0, 1, n)';
cmap = [c0 + t.*(mid - c0); mid + t.*(c1 - mid)];
end


function f = newPanel(cm, fontSize)
f = figure('Units', 'centimeters', 'Position', [2 2 cm(1) cm(2)], ...
           'Color', 'w', 'PaperPositionMode', 'auto');
set(f, 'DefaultAxesFontSize', fontSize, 'DefaultAxesFontName', 'Arial', ...
       'DefaultTextFontName', 'Arial', 'DefaultAxesLineWidth', 0.7);
end


function normText(ax, pos, str, col, fontSize)
%NORMTEXT  Right-aligned text placed in normalised axes coordinates.
%   Units are set after creation: passing 'Units','normalized' as a
%   name-value pair to text() applies it after Position, so the position is
%   first read in data units and lands somewhere else.
th = text(ax, 0, 0, str);
set(th, 'Units', 'normalized', 'Position', [pos 0], ...
        'HorizontalAlignment', 'right', 'Color', col, 'FontSize', fontSize);
end


function tidy(ax, fontSize)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', fontSize, ...
        'LineWidth', 0.7, 'Layer', 'top');
end


function outDir = ensureWritableDir(wanted)
%ENSUREWRITABLEDIR  Make the folder and prove it can be written to.
%   exportgraphics reports "PNG library failed: Could not open file" when the
%   target folder does not exist or is read-only (OneDrive placeholders do
%   this), which looks like a plotting bug but is not. Fall back to tempdir.
cands = {wanted, fullfile(tempdir, 'Figure2_panels')};
for k = 1:numel(cands)
    d = cands{k};
    if ~isfolder(d)
        [ok, msg] = mkdir(d);
        if ~ok
            warning('Cannot create %s (%s)', d, msg);
            continue
        end
    end
    probe = fullfile(d, '.write_probe');
    fid = fopen(probe, 'w');
    if fid > 0
        fclose(fid);  delete(probe);
        outDir = d;
        return
    end
    warning('Folder is not writable: %s', d);
end
error('No writable output folder found.');
end


function savePanel(f, outDir, name)
%SAVEPANEL  Write one panel as PNG (450 dpi) and SVG. Never fatal.
png = fullfile(outDir, [name '.png']);
svg = fullfile(outDir, [name '.svg']);
drawnow;
try
    exportgraphics(f, png, 'Resolution', 450, 'BackgroundColor', 'white');
catch ME
    warning('exportgraphics failed for %s (%s); using print.', name, ME.message);
    try
        print(f, '-dpng', '-r450', png);
    catch ME2
        warning('PNG export failed for %s: %s', name, ME2.message);
    end
end
try
    % -painters keeps the SVG as editable vector objects for Illustrator.
    print(f, '-dsvg', '-painters', svg);
catch ME
    warning('SVG export failed for %s: %s', name, ME.message);
end
fprintf('  wrote %s (.png, .svg)\n', name);
close(f);
end
