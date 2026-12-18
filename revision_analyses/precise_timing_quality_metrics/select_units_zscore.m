function [T, info] = select_units_zscore(runFile, varargin)
%SELECT_UNITS_ZSCORE  Select units by noise-correlation and learning z-scores.
%
%   [T, info] = select_units_zscore(runFile, Name, Value, ...)
%
%   For each candidate unit in a presorted *_aligned.mat file, this builds the
%   two Fig 2 curves with the repo functions
%       contingency_correlation_uncertainty  (correlation of firing rate with noise)
%       response_width_fitUncertainty        (learning rate, Hz/trial)
%   on 0.5 ms bins over +/-20 ms around the contingency-window midpoint
%   (firing-rate normalisation on, as in fig2.m), and scores them:
%
%   Correlation z = (mean r over the contingency window, +/- cW/2)
%                   minus (mean r of bins more than 5 ms from the window centre),
%                   divided by the SD (N-1) of those baseline bins.
%
%   Learning z    = the learning peak is the highest point, within +/-7.5 ms of
%                   the window centre, of the learning curve smoothed by a
%                   Gaussian of SD 1 ms (edges padded with the end values).
%                   z = (mean of the raw curve over +/-8 ms around that peak)
%                   minus (mean of all other bins), divided by their SD (N-1).
%
%   A unit passes if both z-scores are >= ZThresh (default 1.5).
%
%   It saves two figures (cutoff scatter; curves of passing units) and a CSV
%   of per-unit scores in OutDir, and returns:
%     T     table: unit, single, valid, corrZ, learnZ, learnPeakMs, pass,
%                  highlighted
%     info  struct: run name, delay used and its source, settings, the list
%                   of passing units (info.passUnits) and every unit's curves.
%
%   Name-value options
%     'Units'           candidate unit numbers (default: lmanNum, else unitNum)
%     'Delay'           delay (s) that centres the window, as fig2.m's snipDelay
%     'DelayFrom'       path of another .mat whose snipDelay to use (e.g. the
%                       old presorted_data copy of the same run)
%                       Order used: Delay, then DelayFrom, then this file's
%                       snipDelay, then trigDelay (with a warning).
%     'ZThresh'         cutoff on both z-scores (default 1.5)
%     'BinMs'           bin width, ms (default 0.5)
%     'HalfWidthMs'     curve half-width, ms (default 20)
%     'CorrBaselineMs'  correlation baseline = bins beyond this, ms (default 5)
%     'LearnSearchMs'   learning peak search half-width, ms (default 7.5)
%     'LearnSmoothSdMs' SD of the smoothing used to find that peak, ms (default 1)
%     'LearnWinMs'      learning window half-width around the peak, ms (default 8)
%     'Highlight'       unit numbers to ring in the scatter (e.g. Fig 2 units)
%     'OutDir'          folder for figures and CSV (default: none written)
%     'MakePlots'       true/false (default true)
%
%   Units whose curves cannot be computed (non-finite learning curve, usually a
%   firing-rate normalisation factor of 0) are kept in T with valid = false and
%   never pass.
%
%   Requires ncaf_paper_code/utils, the ndSparse toolbox and the Curve Fitting
%   Toolbox (response_width_fitUncertainty uses fit).

% ---------------------------------------------------------------- options
p = inputParser;
p.addRequired('runFile', @(s) ischar(s) || isstring(s));
p.addParameter('Units', []);
p.addParameter('Delay', []);
p.addParameter('DelayFrom', '');
p.addParameter('ZThresh', 1.5);
p.addParameter('BinMs', 0.5);
p.addParameter('HalfWidthMs', 20);
p.addParameter('CorrBaselineMs', 5);
p.addParameter('LearnSearchMs', 7.5);
p.addParameter('LearnSmoothSdMs', 1);
p.addParameter('LearnWinMs', 8);
p.addParameter('Highlight', []);
p.addParameter('OutDir', '');
p.addParameter('MakePlots', true);
p.parse(runFile, varargin{:});
o = p.Results;
runFile = char(runFile);

% ------------------------------------------------------------------- load
ws = warning('off', 'MATLAB:load:variableNotFound');
S = load(runFile, 'unitSigSparse', 'unitNum', 'np_fs', 'cW', 'isNoise', ...
    'lmanNum', 'lmanSingleUnit', 'trigDelay', 'snipDelay', 'run_name');
warning(ws);
[~, fname] = fileparts(runFile);
if isfield(S, 'run_name'), runName = char(S.run_name); else, runName = fname; end

np_fs   = double(S.np_fs);
cW      = double(S.cW);
isNoise = logical(S.isNoise);
unitNum = double(S.unitNum(:));

% delay that centres the contingency window
if ~isempty(o.Delay)
    delay = double(o.Delay); delaySrc = 'given (Delay option)';
elseif ~isempty(o.DelayFrom)
    D = load(o.DelayFrom, 'snipDelay');
    if ~isfield(D, 'snipDelay')
        error('select_units_zscore:noSnipDelay', 'No snipDelay in %s', o.DelayFrom);
    end
    delay = double(D.snipDelay); delaySrc = ['snipDelay from ' o.DelayFrom];
elseif isfield(S, 'snipDelay')
    delay = double(S.snipDelay); delaySrc = 'snipDelay (this file)';
else
    delay = double(S.trigDelay); delaySrc = 'trigDelay (no snipDelay found)';
    warning('select_units_zscore:trigDelay', ...
        ['%s has no snipDelay; using trigDelay = %.4f s. In the Fig 2 runs ' ...
         'snipDelay is 0.2-13 ms earlier than trigDelay, so the window may ' ...
         'be misplaced. Pass ''Delay'' or ''DelayFrom'' if you have it.'], ...
        runName, delay);
end

% candidate units
if ~isempty(o.Units)
    units = double(o.Units(:));
elseif isfield(S, 'lmanNum')
    units = double(S.lmanNum(:));
else
    units = unitNum;
end
isSingle = nan(numel(units), 1);
if isfield(S, 'lmanNum') && isfield(S, 'lmanSingleUnit')
    [tf, loc] = ismember(units, double(S.lmanNum(:)));
    isSingle(tf) = double(S.lmanSingleUnit(loc(tf)));
end

% ------------------------------------------------------- bins and windows
binW  = round(o.BinMs / 1000 * np_fs);       % samples per bin (15 at 30 kHz)
binS  = binW / np_fs;                         % actual bin width, s
ww    = o.HalfWidthMs / 1000;
kCorr = round((cW / 2) / binS);               % contingency window, +/- bins (5)
kBase = round(o.CorrBaselineMs / 1000 / binS);% correlation baseline beyond (10)
kSrch = round(o.LearnSearchMs / 1000 / binS); % learning peak search (15)
kLwin = round(o.LearnWinMs / 1000 / binS);    % learning window (16)
sdB   = o.LearnSmoothSdMs / 1000 / binS;      % smoothing SD in bins (2)
g     = gausskern(sdB);

% ------------------------------------------------------------- per unit
n = numel(units);
corrZ = nan(n,1); learnZ = nan(n,1); learnPeakMs = nan(n,1); valid = false(n,1);
curves = struct('t', {}, 'r', {}, 'rCI', {}, 'L', {}, 'LCI', {}, 'Ls', {}, 'pk', {});
fprintf('%s: %d candidate units, delay %.4f s (%s)\n', runName, n, delay, delaySrc);
for i = 1:n
    u = units(i);
    col = find(unitNum == u, 1);
    if isempty(col)
        warning('select_units_zscore:noUnit', 'Unit %d not in unitNum', u);
        continue
    end
    X = full(S.unitSigSparse(:, :, col));     % one unit: time x trials
    try
        [t, r, rCI] = contingency_correlation_uncertainty(X, np_fs, delay, cW, ...
            u, u, isNoise, [], true, ww, binW);
        [~, L, LCI] = response_width_fitUncertainty(X, np_fs, delay, cW, ...
            u, u, [], true, ww, binW);
    catch err
        fprintf('  unit %d skipped: %s\n', u, err.message);
        continue
    end
    if ~all(isfinite(L)) || ~all(isfinite(r))
        fprintf('  unit %d skipped: non-finite curve\n', u);
        continue
    end
    r = r(:); L = L(:); nb = numel(r); K0 = (nb + 1) / 2; idx = (1:nb)';

    % correlation z
    inW  = abs(idx - K0) <= kCorr;
    base = abs(idx - K0) >  kBase;
    corrZ(i) = (mean(r(inW)) - mean(r(base))) / std(r(base));

    % learning z
    Ls  = smooth_nearest(L, g);
    srch = find(abs(idx - K0) <= kSrch);
    [~, j] = max(Ls(srch));
    pk  = srch(j);
    inL = abs(idx - pk) <= kLwin;
    learnZ(i) = (mean(L(inL)) - mean(L(~inL))) / std(L(~inL));
    learnPeakMs(i) = t(pk);

    valid(i) = true;
    curves(i).t = t(:); curves(i).r = r; curves(i).rCI = rCI;
    curves(i).L = L; curves(i).LCI = LCI; curves(i).Ls = Ls; curves(i).pk = pk;
end

pass = valid & corrZ >= o.ZThresh & learnZ >= o.ZThresh;
highlighted = ismember(units, double(o.Highlight(:)));
T = table(units, isSingle, valid, corrZ, learnZ, learnPeakMs, pass, highlighted, ...
    'VariableNames', {'unit','single','valid','corrZ','learnZ','learnPeakMs','pass','highlighted'});

info.run       = runName;
info.file      = runFile;
info.delay     = delay;
info.delaySrc  = delaySrc;
info.opts      = o;
info.bins      = struct('binW', binW, 'binMs', binS*1000, 'kCorr', kCorr, ...
                        'kBase', kBase, 'kSrch', kSrch, 'kLwin', kLwin, 'sdBins', sdB);
info.passUnits = units(pass);
info.curves    = curves;

fprintf('  %d of %d valid units pass z >= %.2f on both: %s\n', nnz(pass), ...
    nnz(valid), o.ZThresh, mat2str(units(pass)'));

% ---------------------------------------------------------------- output
if ~isempty(o.OutDir)
    if ~exist(o.OutDir, 'dir'), mkdir(o.OutDir); end
    writetable(T, fullfile(o.OutDir, [runName '_unit_zscores.csv']));
end
if o.MakePlots
    f1 = plot_cutoff_scatter(T, o.ZThresh, runName, delaySrc);
    f2 = plot_pass_curves(T, curves, info.bins, cW, o, runName);
    if ~isempty(o.OutDir)
        exportgraphics(f1, fullfile(o.OutDir, [runName '_cutoff_scatter.png']), 'Resolution', 300);
        savefig(f1, fullfile(o.OutDir, [runName '_cutoff_scatter.fig']));
        if ~isempty(f2)
            exportgraphics(f2, fullfile(o.OutDir, [runName '_passing_unit_curves.png']), 'Resolution', 300);
            savefig(f2, fullfile(o.OutDir, [runName '_passing_unit_curves.fig']));
        end
    end
end
end

% ======================================================================
function g = gausskern(sd)
% Gaussian kernel, radius floor(4*sd + 0.5) bins (as scipy gaussian_filter1d).
rad = floor(4 * sd + 0.5);
x = (-rad:rad)';
g = exp(-x.^2 / (2 * sd^2));
g = g / sum(g);
end

function ys = smooth_nearest(y, g)
% Convolve with g, padding each end with its end value.
rad = (numel(g) - 1) / 2;
yp = [repmat(y(1), rad, 1); y(:); repmat(y(end), rad, 1)];
ys = conv(yp, g, 'valid');
end

% ----------------------------------------------------------------------
function f = plot_cutoff_scatter(T, th, runName, delaySrc)
f = figure('Color', 'w', 'Position', [100 100 520 480]);
hold on;
v = T.valid;
h = gobjects(0); lab = {};
m = v & ~T.pass;
if any(m)
    h(end+1) = scatter(T.corrZ(m), T.learnZ(m), 22, [0.55 0.55 0.55]);
    lab{end+1} = 'fails';
end
m = v & T.pass;
if any(m)
    h(end+1) = scatter(T.corrZ(m), T.learnZ(m), 30, [0.13 0.40 0.67], 'filled', ...
        'MarkerEdgeColor', 'k');
    lab{end+1} = 'passes';
end
m = v & T.highlighted;
if any(m)
    h(end+1) = scatter(T.corrZ(m), T.learnZ(m), 70, [0.70 0.09 0.17], 'LineWidth', 1.2);
    lab{end+1} = 'highlighted';
end
xline(th, '--k'); yline(th, '--k');
idx = find(v & T.pass);
for k = idx'
    text(T.corrZ(k), T.learnZ(k), sprintf('  %d', T.unit(k)), 'FontSize', 7);
end
xlabel('correlation z-score (contingency window)');
ylabel('learning z-score (window around peak)');
title({sprintf('%s', strrep(runName, '_', '\_')), ...
       sprintf('%d of %d units pass z \\geq %.2f on both (delay: %s)', ...
       nnz(T.pass), nnz(v), th, strrep(delaySrc, '_', '\_'))}, 'FontWeight', 'normal', 'FontSize', 9);
if ~isempty(h), legend(h, lab, 'Location', 'southeast', 'Box', 'off'); end
set(gca, 'TickDir', 'out', 'Box', 'off');
axis square;
end

% ----------------------------------------------------------------------
function f = plot_pass_curves(T, curves, B, cW, o, runName)
idx = find(T.pass);
f = [];
if isempty(idx), return; end
nc = min(4, numel(idx)); nr = ceil(numel(idx) / nc);
f = figure('Color', 'w', 'Position', [100 100 260*nc 300*nr]);
tl = tiledlayout(2*nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: units passing (titles: correlation z / learning z)', ...
    strrep(runName, '_', '\_')), 'FontSize', 9);
xlabel(tl, 'time from contingency midpoint (ms)');
grey = [0.88 0.88 0.88]; blue = [0.13 0.40 0.67];
for k = 1:numel(idx)
    i = idx(k); c = curves(i); t = c.t; nb = numel(t); K0 = (nb+1)/2;
    rr = ceil(k / nc); cc = k - (rr-1)*nc;
    % correlation
    ax = nexttile(tl, (2*rr-2)*nc + cc); hold(ax, 'on');
    band(ax, t, c.rCI(:,1), c.rCI(:,2), blue);
    plot(ax, t, c.r, 'Color', blue, 'LineWidth', 0.9);
    shade(ax, t(K0 - B.kCorr), t(K0 + B.kCorr), grey);
    yline(ax, 0, 'k'); xline(ax, -B.kBase*B.binMs, ':k'); xline(ax, B.kBase*B.binMs, ':k');
    title(ax, sprintf('u%d  %.2f / %.2f', T.unit(i), T.corrZ(i), T.learnZ(i)), ...
        'FontWeight', 'normal', 'FontSize', 8);
    xlim(ax, [t(1) t(end)]); set(ax, 'XTickLabel', [], 'TickDir', 'out', 'FontSize', 7);
    if cc == 1, ylabel(ax, 'r'); end
    % learning
    ax = nexttile(tl, (2*rr-1)*nc + cc); hold(ax, 'on');
    lo = max(1, c.pk - B.kLwin); hi = min(nb, c.pk + B.kLwin);
    band(ax, t, c.LCI(:,1), c.LCI(:,2), blue);
    plot(ax, t, c.L, 'Color', blue, 'LineWidth', 0.9);
    plot(ax, t, c.Ls, 'k', 'LineWidth', 0.7);
    plot(ax, t(c.pk), c.Ls(c.pk), 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
    shade(ax, t(lo), t(hi), grey);
    yline(ax, 0, 'k');
    xline(ax, -cW/2*1000, '--k'); xline(ax, cW/2*1000, '--k');
    xline(ax, -B.kSrch*B.binMs, ':k'); xline(ax, B.kSrch*B.binMs, ':k');
    xlim(ax, [t(1) t(end)]); set(ax, 'TickDir', 'out', 'FontSize', 7);
    if cc == 1, ylabel(ax, 'Hz/trial'); end
end
end

function shade(ax, x0, x1, col)
% Shade [x0 x1] across the current y-limits, behind everything already drawn.
yl = ylim(ax);
h = patch(ax, [x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], col, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
uistack(h, 'bottom');
ylim(ax, yl);
end

function band(ax, t, lo, hi, col)
patch(ax, [t; flipud(t)], [lo(:); flipud(hi(:))], col, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
end
