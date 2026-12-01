%% MSDCalcNinaV4_nomovie — MSD analysis of EVERY XY file in a folder
%
% Batch version of MSDCalcNinaV4 with the rendering removed. It loops over all
% *_XY.xlsx (or *_XY.csv) files in DataDir, analyses every trace in every file,
% and pools the results. No per-trace figures, no classification, no video.
%
%   Per trace:
%       MSD(lag)                           over lags 1 .. N_FIT_LAGS
%       linear fit    MSD = 4*D*tau        -> D      [um^2/min]
%       power law     MSD = 4*K*tau^alpha  -> alpha, K
%   Both fits are forced through (0,0) and alpha is bounded to ALPHA_BOUNDS.
%
% ---------------------------------------------------------------------------
% TWO DIFFERENCES FROM MSDCalcNinaV4, BOTH ABOUT THE WIDTH OF THE ALPHA
% DISTRIBUTION. Measured on 3000 simulated Brownian traces (true alpha = 1,
% 30 points each), where the only honest answer is 1.000 for every trace:
%
%   1. N_FIT_LAGS replaces FIT_FRACTION.
%      FIT_FRACTION ties the number of fitted lags to the trace length, and the
%      added lags are the badly averaged ones: MSD(7) of a 30-point trace is an
%      average over 23 overlapping displacements, only ~4 of them independent,
%      and in log(tau) it sits furthest from the centre, so it has the most
%      leverage on the slope and the most noise.
%           lags 1..3  SD(alpha) 0.19        lags 1..7   SD 0.26  (FIT_FRACTION=1/4)
%           lags 1..4  SD(alpha) 0.21        lags 1..14  SD 0.38
%      Worse, with FIT_FRACTION a longer trace does not help at all: N = 1000
%      with 250 lags still gives SD 0.26. With the lag count FIXED the scatter
%      finally falls as 1/sqrt(N):
%           lags 1..4:  N=30 SD 0.19 | N=100 SD 0.10 | N=400 SD 0.05
%
%   2. ALPHA_ESTIMATOR = 'loglog' is the default.
%      The MSDCalcNinaV4 fit minimises residuals on the MSD itself, whose
%      absolute error grows with lag, so the noisy long lags dominate the fit.
%      A slope in log-log space weights the lags evenly:
%           7 lags:  linear-space SD 0.26  ->  log-log SD 0.21
%      Both are computed for every trace and both are written to the results
%      table, so the two estimators can be compared on the same traces.
%
%   Together at 30 points: SD 0.26 -> 0.19, 90 % interval [0.51, 1.38] ->
%   [0.65, 1.27]. Anything narrower needs more frames per trace, not a better
%   fit: alpha is a shape parameter fitted over less than one decade of lag.
%
%   MSD_FRACTION is gone. It only set how far the MSD was computed for the
%   per-trace figures, and there are none here.
% ---------------------------------------------------------------------------
%
% Output in DataDir\MSDResults_batch:
%   all_traces_results.xlsx   one row per trace, both alpha estimators
%   alpha_intervals.xlsx      central intervals holding 90/95/98/99 % of alpha,
%                             one-sided thresholds, summary, settings
%   alpha_histogram.png       histogram of alpha with those intervals
%
% Runs on MATLAB R2016b+. No toolboxes.

clear; clc; close all;

%% -------------------------------------------------------------------------
%  Input folder
% --------------------------------------------------------------------------
DataDir = 'C:\Users\steve\OneDrive\Documenten\Projects\Lysosomes\Nina\nina-simulations\tracesXY';

%% -------------------------------------------------------------------------
%  Settings
% --------------------------------------------------------------------------
S.MIN_POINTS   = 5;      % traces with <= this many points are skipped
S.N_FIT_LAGS   = 4;      % lags used in BOTH fits: 1 .. N_FIT_LAGS.
                         % FIXED, never a fraction of the trace length.
                         % A trace shorter than this uses every lag it has.
S.MIN_FIT_LAGS = 3;      % a trace with fewer usable lags than this is skipped
                         % (3 is the minimum for a slope plus its error)
S.ALPHA_BOUNDS = [0 2];  % allowed range of alpha; values outside are clamped
S.ALPHA_ESTIMATOR = 'loglog';   % 'loglog' (recommended) or 'linear'
                                % 'linear' = the MSDCalcNinaV4 fit.
                                % Both are always computed; this only chooses
                                % which one the histogram and intervals use.

S.COVERAGES    = [90 95 98 99];   % central intervals to report, in percent
S.N_ALPHA_BINS = 60;              % bins of the alpha histogram
S.FIG_DPI      = 150;

R = analyse_folder_batch(DataDir, S);


%% =========================================================================
%  Batch analysis
% ==========================================================================
function R = analyse_folder_batch(DataDir, S)

    if ~isfolder(DataDir)
        error('Folder not found: %s', DataDir);
    end
    if S.N_FIT_LAGS < S.MIN_FIT_LAGS
        error('N_FIT_LAGS (%d) is below MIN_FIT_LAGS (%d).', S.N_FIT_LAGS, S.MIN_FIT_LAGS);
    end
    useLog = strcmpi(S.ALPHA_ESTIMATOR, 'loglog');
    if ~useLog && ~strcmpi(S.ALPHA_ESTIMATOR, 'linear')
        error('ALPHA_ESTIMATOR must be ''loglog'' or ''linear''.');
    end

    files = [dir(fullfile(DataDir, '*_XY.xlsx')); dir(fullfile(DataDir, '*_XY.csv'))];
    files = files(~startsWith({files.name}, '~$'));          % Excel lock files
    if isempty(files)
        error('No *_XY.xlsx or *_XY.csv files in %s', DataDir);
    end
    [~, ord] = sort({files.name});  files = files(ord);

    OutDir = fullfile(DataDir, 'MSDResults_batch');
    if ~isfolder(OutDir); mkdir(OutDir); end

    fprintf('\n############################################################\n');
    fprintf('  Folder    : %s\n', DataDir);
    fprintf('  Files     : %d\n', numel(files));
    fprintf('  Fit lags  : 1 .. %d  (fixed)\n', S.N_FIT_LAGS);
    fprintf('  Estimator : %s\n', lower(S.ALPHA_ESTIMATOR));
    fprintf('############################################################\n\n');

    % ---- collect every trace of every file --------------------------------
    f_name = {}; t_id = []; t_npts = []; t_nfit = []; t_D = [];
    t_aLog = []; t_sLog = []; t_kLog = [];
    t_aLin = []; t_sLin = []; t_kLin = [];
    n_skipped = 0;

    tStart = tic;
    for k = 1:numel(files)
        fpath = fullfile(files(k).folder, files(k).name);
        data  = readtable(fpath);

        need = {'track_id', 'time_min', 'x_um', 'y_um'};
        miss = need(~ismember(need, data.Properties.VariableNames));
        if ~isempty(miss)
            warning('%s: missing column(s) %s - file skipped.', ...
                files(k).name, strjoin(miss, ', '));
            continue
        end

        ids = data.track_id;  tm = data.time_min;
        xu  = data.x_um;      yu = data.y_um;
        uid = unique(ids);

        for i = 1:numel(uid)
            m = (ids == uid(i));
            [t, o] = sort(tm(m));
            x = xu(m); x = x(o);
            y = yu(m); y = y(o);

            [r, ok] = analyse_one_trace(t, x, y, S);
            if ~ok
                n_skipped = n_skipped + 1;
                continue
            end

            f_name{end+1, 1} = files(k).name;  %#ok<AGROW>
            t_id(end+1, 1)   = uid(i);         %#ok<AGROW>
            t_npts(end+1, 1) = numel(t);       %#ok<AGROW>
            t_nfit(end+1, 1) = r.n_fit;        %#ok<AGROW>
            t_D(end+1, 1)    = r.D;            %#ok<AGROW>
            t_aLog(end+1, 1) = r.alpha_log;    %#ok<AGROW>
            t_sLog(end+1, 1) = r.aSE_log;      %#ok<AGROW>
            t_kLog(end+1, 1) = r.K_log;        %#ok<AGROW>
            t_aLin(end+1, 1) = r.alpha_lin;    %#ok<AGROW>
            t_sLin(end+1, 1) = r.aSE_lin;      %#ok<AGROW>
            t_kLin(end+1, 1) = r.K_lin;        %#ok<AGROW>
        end

        if mod(k, 10) == 0 || k == numel(files)
            fprintf('  %3d / %d files   (%d traces, %.0f s)\n', ...
                k, numel(files), numel(t_aLog), toc(tStart));
        end
    end

    n_tr = numel(t_aLog);
    if n_tr == 0
        error('No analysable traces found (need > %d points per trace).', S.MIN_POINTS);
    end

    if useLog
        a = t_aLog; aSE = t_sLog; estName = 'log-log slope';
    else
        a = t_aLin; aSE = t_sLin; estName = 'linear-space fit (MSDCalcNinaV4)';
    end
    n_clamped = sum(a <= S.ALPHA_BOUNDS(1) | a >= S.ALPHA_BOUNDS(2));

    %% ---- per-trace table --------------------------------------------------
    T_all = table(f_name, t_id, t_npts, t_nfit, t_D, a, aSE, ...
                  t_aLog, t_sLog, t_kLog, t_aLin, t_sLin, t_kLin, ...
        'VariableNames', {'file', 'track_id', 'n_points', 'n_fit_lags', ...
        'D_um2_per_min', 'alpha', 'alpha_SE', ...
        'alpha_loglog', 'alpha_SE_loglog', 'K_loglog', ...
        'alpha_linfit', 'alpha_SE_linfit', 'K_linfit'});

    ResPath = fullfile(OutDir, 'all_traces_results.xlsx');
    if isfile(ResPath); delete(ResPath); end
    writetable(T_all, ResPath, 'Sheet', 'All traces');

    %% ---- intervals of alpha -----------------------------------------------
    cov = S.COVERAGES(:);
    lo = nan(numel(cov), 1); hi = lo; wid = lo; frac = lo; one = lo;
    for c = 1:numel(cov)
        p = (100 - cov(c)) / 2;
        lo(c)   = pctl(a, p);
        hi(c)   = pctl(a, 100 - p);
        wid(c)  = hi(c) - lo(c);
        frac(c) = mean(a >= lo(c) & a <= hi(c));
        one(c)  = pctl(a, cov(c));          % one-sided: "active" threshold at
    end                                     % a (100-cov) % false-positive rate
    T_int = table(cov, lo, hi, wid, round(100 * frac, 2), one, ...
        'VariableNames', {'coverage_pct', 'alpha_low', 'alpha_high', ...
                          'interval_width', 'traces_inside_pct', ...
                          'one_sided_upper_threshold'});

    T_sum = table( ...
        {'traces analysed'; 'traces skipped'; 'files'; 'fit lags per trace'; ...
         'alpha mean'; 'alpha median'; 'alpha SD'; ...
         'alpha 25th pct'; 'alpha 75th pct'; ...
         'alpha at a bound (clamped)'; ...
         'fraction alpha > 1'; 'fraction alpha > 1.2'; 'fraction alpha < 0.8'; ...
         'SD alpha, log-log'; 'SD alpha, linear fit'; ...
         'D median (um^2/min)'}, ...
        [n_tr; n_skipped; numel(files); median(t_nfit); ...
         mean(a); median(a); std(a); pctl(a, 25); pctl(a, 75); ...
         n_clamped; ...
         mean(a > 1); mean(a > 1.2); mean(a < 0.8); ...
         std(t_aLog); std(t_aLin); median(t_D)], ...
        'VariableNames', {'quantity', 'value'});

    T_set = table( ...
        {'N_FIT_LAGS'; 'MIN_POINTS'; 'MIN_FIT_LAGS'; 'ALPHA_BOUNDS'; ...
         'ALPHA_ESTIMATOR'; 'input folder'}, ...
        {num2str(S.N_FIT_LAGS); num2str(S.MIN_POINTS); num2str(S.MIN_FIT_LAGS); ...
         num2str(S.ALPHA_BOUNDS); lower(S.ALPHA_ESTIMATOR); DataDir}, ...
        'VariableNames', {'setting', 'value'});

    IntPath = fullfile(OutDir, 'alpha_intervals.xlsx');
    if isfile(IntPath); delete(IntPath); end
    writetable(T_int, IntPath, 'Sheet', 'Alpha intervals');
    writetable(T_sum, IntPath, 'Sheet', 'Summary');
    writetable(T_set, IntPath, 'Sheet', 'Settings');

    %% ---- report -----------------------------------------------------------
    fprintf('\n============================================================\n');
    fprintf('  Pooled MSD analysis    (alpha from the %s)\n', estName);
    fprintf('============================================================\n');
    fprintf('  Files                         : %d\n', numel(files));
    fprintf('  Traces analysed               : %d\n', n_tr);
    fprintf('  Traces skipped                : %d\n', n_skipped);
    fprintf('  Fit lags per trace            : %d .. %d\n', min(t_nfit), max(t_nfit));
    fprintf('  alpha  mean / median / SD     : %.3f / %.3f / %.3f\n', ...
        mean(a), median(a), std(a));
    fprintf('  SD: log-log %.3f   linear fit %.3f\n', std(t_aLog), std(t_aLin));
    if n_clamped > 0
        fprintf('  alpha clamped at a bound      : %d (%.2f %%)\n', ...
            n_clamped, 100 * n_clamped / n_tr);
    end
    fprintf('  D      median                 : %.3g um^2/min\n', median(t_D));
    fprintf('------------------------------------------------------------\n');
    fprintf('  Central intervals of alpha        one-sided upper\n');
    for c = 1:numel(cov)
        fprintf('    %3d%%   [%7.3f , %7.3f ]  width %6.3f      %7.3f\n', ...
            cov(c), lo(c), hi(c), wid(c), one(c));
    end
    fprintf('------------------------------------------------------------\n');
    fprintf('  alpha > 1   : %5.1f %%\n', 100 * mean(a > 1));
    fprintf('  alpha > 1.2 : %5.1f %%\n', 100 * mean(a > 1.2));
    fprintf('  alpha < 0.8 : %5.1f %%\n', 100 * mean(a < 0.8));
    fprintf('============================================================\n');

    %% ---- histogram --------------------------------------------------------
    fig = figure('Color', 'w', 'Position', [120 120 900 520], 'Name', 'alpha distribution');
    ax  = axes('Parent', fig); hold(ax, 'on');

    edges = linspace(min(a), max(a), S.N_ALPHA_BINS + 1);
    if edges(1) == edges(end); edges = edges(1) + linspace(-0.5, 0.5, S.N_ALPHA_BINS + 1); end
    histogram(ax, a, edges, 'FaceColor', [0.25 0.50 0.80], 'EdgeColor', 'w');

    yl = ylim(ax);
    col = lines(numel(cov));
    h = gobjects(numel(cov) + 2, 1);
    lab = cell(numel(cov) + 2, 1);
    for c = numel(cov):-1:1          % widest first, so the narrow ones stay visible
        plot(ax, [lo(c) lo(c)], yl, '--', 'Color', col(c, :), 'LineWidth', 1.6);
        h(c) = plot(ax, [hi(c) hi(c)], yl, '--', 'Color', col(c, :), 'LineWidth', 1.6);
        lab{c} = sprintf('%d %%:  [%.2f , %.2f]', cov(c), lo(c), hi(c));
    end
    h(end-1) = plot(ax, [1 1], yl, 'k-', 'LineWidth', 2.2);
    lab{end-1} = '\alpha = 1 (simulated)';
    h(end) = plot(ax, median(a) * [1 1], yl, 'r-', 'LineWidth', 2.2);
    lab{end} = sprintf('median = %.3f', median(a));

    ylim(ax, yl);
    xlabel(ax, '\alpha  (anomalous diffusion exponent)', 'FontSize', 12);
    ylabel(ax, 'Number of traces', 'FontSize', 12);
    title(ax, sprintf('%d traces from %d files   %s, %d lags   (mean %.3f, SD %.3f)', ...
        n_tr, numel(files), estName, S.N_FIT_LAGS, mean(a), std(a)), 'FontSize', 11);
    legend(ax, h, lab, 'Location', 'northeast', 'FontSize', 9);
    set(ax, 'Box', 'on', 'FontSize', 11);

    print(fig, fullfile(OutDir, 'alpha_histogram.png'), '-dpng', sprintf('-r%d', S.FIG_DPI));

    %% ---- return -----------------------------------------------------------
    R.traces    = T_all;
    R.intervals = T_int;
    R.summary   = T_sum;
    R.alpha     = a;
    R.D         = t_D;
    R.outDir    = OutDir;

    fprintf('\nPer-trace results  -->  %s\n', ResPath);
    fprintf('Alpha intervals    -->  %s\n', IntPath);
    fprintf('Histogram          -->  %s\n', fullfile(OutDir, 'alpha_histogram.png'));
end


%% =========================================================================
%  Helper functions
% ==========================================================================
function [r, ok] = analyse_one_trace(t, x, y, S)
% One trace: MSD over lags 1..N_FIT_LAGS, then both alpha estimators and D.
    r = struct('D', NaN, 'n_fit', NaN, ...
               'alpha_log', NaN, 'aSE_log', NaN, 'K_log', NaN, ...
               'alpha_lin', NaN, 'aSE_lin', NaN, 'K_lin', NaN);
    ok = false;

    n_pts = numel(t);
    if n_pts <= S.MIN_POINTS, return; end

    n_fit = min(n_pts - 1, S.N_FIT_LAGS);      % FIXED lag count, capped by the trace
    if n_fit < S.MIN_FIT_LAGS, return; end

    msd = zeros(n_fit, 1); lag_time = zeros(n_fit, 1);
    for lag = 1:n_fit
        dx = x(lag+1:end) - x(1:end-lag);
        dy = y(lag+1:end) - y(1:end-lag);
        msd(lag)      = mean(dx.^2 + dy.^2);
        lag_time(lag) = mean(t(lag+1:end) - t(1:end-lag));
    end
    if any(msd <= 0) || any(lag_time <= 0)
        return                      % a trace that never moved: log impossible
    end

    r.n_fit = n_fit;
    r.D = sum(lag_time .* msd) / (4 * sum(lag_time.^2));        % MSD = 4 D tau

    [r.alpha_log, r.K_log, r.aSE_log] = fit_loglog(lag_time, msd, S.ALPHA_BOUNDS);
    [r.alpha_lin, r.K_lin, r.aSE_lin] = fit_powerlaw_origin(lag_time, msd, S.ALPHA_BOUNDS);
    ok = true;
end


function [alpha, K, alpha_se] = fit_loglog(tau, msd, bounds)
% Slope of log(MSD) against log(tau): ordinary least squares, so every lag
% carries the same weight. The linear-space fit below instead minimises
% residuals on MSD, whose absolute error grows with lag, which lets the noisy
% long lags dominate - that is the whole reason this estimator is narrower.
    lt = log(tau(:)); lm = log(msd(:));
    n  = numel(lt);
    ltc = lt - mean(lt);
    Sxx = sum(ltc .^ 2);
    alpha = sum(ltc .* lm) / Sxx;
    icpt  = mean(lm) - alpha * mean(lt);

    alpha_se = NaN;
    if n > 2
        res = lm - (icpt + alpha * lt);
        alpha_se = sqrt(sum(res .^ 2) / (n - 2) / Sxx);
    end

    alpha = min(max(alpha, bounds(1)), bounds(2));
    K = exp(icpt) / 4;
end


function [alpha, K, alpha_se] = fit_powerlaw_origin(tau, msd, bounds)
% Least-squares fit of MSD = 4 K tau^alpha in linear space, alpha in bounds.
% For fixed alpha, K = sum(tau^a .* msd) / (4 sum(tau^(2a))) (analytic).
% This is the MSDCalcNinaV4 estimator, kept verbatim for comparison.
tau = tau(:);  msd = msd(:);
Kopt = @(a) sum(tau.^a .* msd) / (4 * sum(tau.^(2*a)));
ssr  = @(a) sum((msd - 4 * Kopt(a) * tau.^a).^2);
alpha = fminbnd(ssr, bounds(1), bounds(2), optimset('TolX', 1e-6));
% fminbnd never returns the exact bound: check the bounds themselves
cand = [bounds(1), alpha, bounds(2)];
[~, j] = min(arrayfun(ssr, cand));
alpha = cand(j);
K = Kopt(alpha);
% standard error of alpha from the Jacobian (NaN if not enough points)
n = numel(tau);
alpha_se = NaN;
if n > 2
    J   = [4 * tau.^alpha, 4 * K * tau.^alpha .* log(tau)];
    s2  = ssr(alpha) / (n - 2);
    JtJ = J' * J;
    if rcond(JtJ) > 1e-12
        C = s2 * inv(JtJ);
        alpha_se = sqrt(C(2, 2));
    end
end
end


function v = pctl(x, p)
% Percentile with linear interpolation, no Statistics Toolbox.
    x = sort(x(:)); n = numel(x);
    if n == 0, v = NaN; return; end
    if n == 1, v = x; return; end
    q = (0.5:1:n-0.5) / n * 100;
    v = interp1(q, x, p, 'linear', 'extrap');
end
