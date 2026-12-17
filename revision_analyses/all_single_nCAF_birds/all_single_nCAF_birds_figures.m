%% all_single_nCAF_birds_figures.m
% Learning rate vs. covariance with noise for the single-bird nCAF runs. Makes
% three figures from one per-unit pass (fig4.m pipeline, baseline firing-rate
% correction on, flucFrac < 0.25):
%   1. LMAN units, learning rate vs covariance, separate straight-line fits
%      for covariance > 0 and < 0                -> lman_cov_split_fits_fluc025.png
%   2. LMAN units, linear mixed-effects model with a shared offset and a random
%      slope per session, learning rate normalised by session slope
%                                                -> lman_cov_lme_fluc025.png
%   3. Nido runs, non-LMAN units, single straight-line fit
%                                                -> nido_cov_single_fit_fluc025.png
%
% Data: ONLY ../../presorted_data_new/<run>_aligned.mat is read.
% Run from ncaf_paper_code/revision_analyses/all_single_nCAF_birds/.
% Outputs (figures, per-unit tables, fit tables): ../outputs/all_single_nCAF_birds/
% Set recompute = false to redraw from the saved per-unit tables.
% Requires the Curve Fitting Toolbox (fit, confint, predint) and the
% Statistics and Machine Learning Toolbox (fitlm, fitlme).

rng(0);
addpath('../../utils');
addpath('../../external/ndSparse_G4_2021_03_16');

dataDir = '../../presorted_data_new';
outDir  = '../outputs/all_single_nCAF_birds';
if ~exist(outDir, 'dir'); mkdir(outDir); end
recompute = true;

flucLim = 0.25;  % fig4.m flucLim

lmanRuns = ["2024-01-16_10687_nCAF_LMAN-X_1"
            "2024-02-28_10762_LMAN_nCAF_0"
            "2024-02-29_10762_LMAN_nCAF_1"
            "2024-04-22_10847_LMAN_nCAF"
            "2024-04-23_10847_LMAN_nCAF"
            "2024-04-27_10872_LMAN-X_nCAF_1"
            "2024-04-27_10872_LMAN-X_nCAF_2"
            "2024-07-24_10977_LMAN_nCAF"
            "2024-07-25_10977_LMAN_nCAF"
            "2025-01-21_11152_nCAF"
            "2025-01-23_11152_nCAF"
            "2025-02-18_11208_Post-Advance_LMAN_BOTM_0"
            "2025-02-21_11208_Post-Advance_LMAN_nCAF_0"
            "2025-03-09_11225_Post-Advance_LMAN_nCAF_0"
            "2025-03-23_11238_LMAN_nCAF_0"
            "2025-06-05_11283_LMAN_nCAF_0"
            "2025-06-10_11283_LMAN_nCAF_0"
            "2025-06-11_11301_Post-Advance_LMAN_nCAF_0"
            "2025-11-12_Yellow33_Post-Advance_LMAN_BOTM_0"
            "2025-11-13_Yellow33_Post-Advance_LMAN_BOTM_0"];
nidoFiles = dir(fullfile(dataDir, '*Nido*_aligned.mat'));   % also matches "Nidopallium"

%% per-unit metrics
lmanCsv = fullfile(outDir, 'lman_units.csv');
nidoCsv = fullfile(outDir, 'nido_nonlman_units.csv');
if recompute
    L = table();
    for k = 1:numel(lmanRuns)
        f = fullfile(dataDir, lmanRuns(k) + "_aligned.mat");
        if ~isfile(f)
            fprintf('%s: no file in presorted_data_new; skipped\n', lmanRuns(k));
            continue
        end
        L = [L; unit_metrics(f, 'lman', flucLim)]; %#ok<AGROW>
    end
    N = table();
    for k = 1:numel(nidoFiles)
        N = [N; unit_metrics(fullfile(nidoFiles(k).folder, nidoFiles(k).name), 'nonlman', flucLim)]; %#ok<AGROW>
    end
    writetable(L, lmanCsv);
    writetable(N, nidoCsv);
else
    L = readtable(lmanCsv, 'TextType', 'string');
    N = readtable(nidoCsv, 'TextType', 'string');
    for v = ["single", "good_fluc", "good_nofluc"]
        L.(v) = logical(L.(v)); N.(v) = logical(N.(v));
    end
end
GL = L(L.good_fluc, :);
GN = N(N.good_fluc, :);

%% figure 1: LMAN, covariance > 0 and < 0 fitted separately
groups = {GL.cov > 0, GL.cov < 0};
names  = {'covariance > 0', 'covariance < 0'};
cols   = {[0.835 0.369 0], [0 0.447 0.698]};   % Okabe-Ito vermillion, blue

figure('Units', 'inches', 'Position', [1 1 5.5 4.5]);
hold on;
xline(0, '--k'); yline(0, '--k');
hLine = gobjects(1, 2); legTxt = cell(1, 2); fit1 = cell(2, 1);
for g = 1:2
    d = GL(groups{g}, :);
    scatter(d.cov(~d.single), d.learnR(~d.single), 28, cols{g}, 'LineWidth', 1);   % multiunit
    scatter(d.cov(d.single), d.learnR(d.single), 32, cols{g}, 'filled');            % single unit
    [hLine(g), fit1{g}] = line_with_band(d.cov, d.learnR, cols{g}, 0.2, 2);
    legTxt{g} = sprintf('%s: slope %.3g \\pm %.2g, n=%d', names{g}, fit1{g}.slope, ...
        fit1{g}.slope_ci_halfwidth, height(d));
    fit1{g}.group = string(names{g});
end
hS = scatter(nan, nan, 32, [0.4 0.4 0.4], 'filled');
hM = scatter(nan, nan, 28, [0.4 0.4 0.4], 'LineWidth', 1);
legend([hLine hS hM], [legTxt {'single unit', 'multiunit'}], 'Location', 'northwest', 'Box', 'off');
xlabel('covariance between unit and noise (spikes)');
ylabel('learning rate (Hz/trial)');
title(sprintf('All LMAN units, flucFrac < %.2g', flucLim), 'FontWeight', 'normal');
set(gca, 'TickDir', 'out', 'Box', 'off');
exportgraphics(gcf, fullfile(outDir, 'lman_cov_split_fits_fluc025.png'), 'Resolution', 300);
fit1 = vertcat(fit1{:});
writetable(fit1, fullfile(outDir, 'lman_cov_split_fits_fluc025.csv'));
disp(fit1);

%% figure 2: LMAN, LME with shared offset and random session slope, normalised
% learnR_ij = a + (beta + u_j) * cov_ij + e_ij; normalised learnR = a + (learnR - a) * beta / b_j
G = GL;
G.covN = G.cov;                 % avoid the name of the cov() function in the formula
G.run = categorical(G.run);
lme = fitlme(G, 'learnR ~ 1 + covN + (covN - 1 | run)', 'FitMethod', 'REML');
disp(lme);
fe = lme.Coefficients;
a    = fe.Estimate(strcmp(fe.Name, '(Intercept)'));
beta = fe.Estimate(strcmp(fe.Name, 'covN'));
betaCI = [fe.Lower(strcmp(fe.Name, 'covN')), fe.Upper(strcmp(fe.Name, 'covN'))];
[~, ~, reStats] = covarianceParameters(lme);
disp(reStats{1});                              % random-slope SD with CI
[re, reNames] = randomEffects(lme);            % BLUPs, one per session
bSession = beta + re;
sessions = categorical(reNames.Level);
runs = sort(categories(G.run));

figure('Units', 'inches', 'Position', [1 1 7.2 4.2]);
hold on;
xline(0, '--', 'Color', [0.6 0.6 0.6]); yline(0, '--', 'Color', [0.6 0.6 0.6]);
hS = gobjects(numel(runs), 1); legS = strings(numel(runs), 1);
for i = 1:numel(runs)
    d = G(G.run == runs{i}, :);
    b = bSession(sessions == runs{i});
    [c, mk] = session_style(i);
    hS(i) = scatter(d.covN, a + (d.learnR - a) * beta / b, 14, c, mk, 'filled', 'MarkerFaceAlpha', 0.8);
    legS(i) = sprintf('%s (b=%.2f, n=%d)', session_label(runs{i}), b, height(d));
end
xv = linspace(min(G.covN), max(G.covN), 200)';
X = [ones(size(xv)) xv];
se = sqrt(sum((X * lme.CoefficientCovariance) .* X, 2));   % order: (Intercept), covN
yf = a + beta * xv;
fill([xv; flipud(xv)], [yf - 1.96*se; flipud(yf + 1.96*se)], 'k', 'FaceAlpha', 0.15, 'EdgeColor', 'none');
hL = plot(xv, yf, 'k', 'LineWidth', 1.8);
legend([hS; hL], [legS; sprintf('fixed effect: slope %.3f [%.3f, %.3f]', beta, betaCI)], ...
    'Location', 'eastoutside', 'Box', 'off', 'FontSize', 5.5);
xlabel('covariance between unit and noise (spikes)');
ylabel('normalised learning rate (Hz/trial)');
title(sprintf('LME, shared offset + random session slope (LMAN units, flucFrac < %.2g; %d units, %d sessions)', ...
    flucLim, height(G), numel(runs)), 'FontWeight', 'normal', 'FontSize', 8);
set(gca, 'TickDir', 'out', 'Box', 'off');
exportgraphics(gcf, fullfile(outDir, 'lman_cov_lme_fluc025.png'), 'Resolution', 300);
writetable(table(string(reNames.Level), bSession, re, 'VariableNames', {'run', 'b_session', 'u_random'}), ...
    fullfile(outDir, 'lman_cov_lme_session_slopes_fluc025.csv'));
fprintf('LME: a = %.4f, beta = %.3f [%.3f, %.3f], p = %.2g\n', a, beta, betaCI, ...
    fe.pValue(strcmp(fe.Name, 'covN')));

%% figure 3: Nido (non-LMAN) units, single straight-line fit
runsN = unique(GN.run);
figure('Units', 'inches', 'Position', [1 1 7.2 4.2]);
hold on;
xline(0, '--', 'Color', [0.6 0.6 0.6]); yline(0, '--', 'Color', [0.6 0.6 0.6]);
hS = gobjects(numel(runsN), 1); legS = strings(numel(runsN), 1);
for i = 1:numel(runsN)
    d = GN(GN.run == runsN(i), :);
    [c, mk] = session_style(i);
    hS(i) = scatter(d.cov, d.learnR, 14, c, mk, 'filled', 'MarkerFaceAlpha', 0.8);
    legS(i) = sprintf('%s (n=%d)', session_label(runsN(i)), height(d));
end
[hL, fit3] = line_with_band(GN.cov, GN.learnR, [0 0 0], 0.15, 1.8);
legend([hS; hL], [legS; sprintf('single fit: slope %.3f [%.3f, %.3f], r^2=%.2f', fit3.slope, ...
    fit3.slope_lo, fit3.slope_hi, fit3.r2)], 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 6);
xlabel('covariance between unit and noise (spikes)');
ylabel('learning rate (Hz/trial)');
title(sprintf('Single linear fit, all sessions pooled (Nido (non-LMAN) units, flucFrac < %.2g; %d units, %d sessions)', ...
    flucLim, height(GN), numel(runsN)), 'FontWeight', 'normal', 'FontSize', 8);
set(gca, 'TickDir', 'out', 'Box', 'off');
exportgraphics(gcf, fullfile(outDir, 'nido_cov_single_fit_fluc025.png'), 'Resolution', 300);
writetable(fit3, fullfile(outDir, 'nido_cov_single_fit_fluc025.csv'));
disp(fit3);

%% ------------------------------------------------------------------------
%% local functions
function T = unit_metrics(f, unitSet, flucLim)
% Per-unit learning rate, correlation and covariance with noise for one run
% (fig4.m pipeline, baseline correction on).
%   unitSet 'lman'    : units in lmanUnits (as fig4.m)
%           'nonlman' : every unit NOT in lmanNum (files carry no single-unit
%                       flag for these, so 'single' is false)
% good_fluc   = flucFrac < flucLim & learnR, phi defined
% good_nofluc = learnR, phi defined (no flucFrac criterion)
% Empty table if the run has no units of that set.
    [~, name] = fileparts(f);
    run = string(erase(name, "_aligned"));
    S = load(f, 'unitSigSparse', 'unitNum', 'lmanNum', 'isNoise', 'trigDelay', 'cW', 'np_fs');
    V = whos('-file', f);
    has = @(v) any(strcmp({V.name}, v));
    if has('lmanUnits')
        tmp = load(f, 'lmanUnits'); lmanUnits = logical(tmp.lmanUnits(:));
    else
        lmanUnits = ismember(S.unitNum(:), S.lmanNum(:));
    end
    if strcmp(unitSet, 'lman')
        sel = lmanUnits;
        tmp = load(f, 'lmanSingleUnit'); single = logical(tmp.lmanSingleUnit(:));
    else
        sel = ~lmanUnits;
        single = false(sum(sel), 1);
    end
    nU = sum(sel);
    if nU == 0
        T = table();
        fprintf('%s: no %s units; skipped\n', run, unitSet);
        return
    end
    unitSignal = full(S.unitSigSparse);
    sig = unitSignal(:, :, sel);
    clear unitSignal

    % one unit at a time: a unit whose out-of-window baseline is exactly 0 in
    % some motif gives Inf in relR, which fit() rejects; it gets NaN instead
    % of stopping the run.
    learnR = nan(nU, 1); confR = nan(nU, 2);
    for u = 1:nU
        try
            [learnR(u), confR(u, :)] = learning_per_neuron(sig(:, :, u), S.np_fs, S.trigDelay, S.cW, true);
        catch
        end
    end
    learnR(~isfinite(learnR)) = NaN;

    spikeCount = contingent_spikes(sig, S.np_fs, S.trigDelay, S.cW, true);
    spikeCount(~isfinite(spikeCount)) = NaN;
    [phi, ~] = activity_noise_corr(spikeCount, S.isNoise);
    covN = activity_noise_cov(spikeCount, S.isNoise);
    flucFrac = fr_fluctuations(sig, S.np_fs, S.trigDelay, S.cW);

    base = ~isnan(learnR) & ~isnan(phi(:));
    unitIDs = S.unitNum(sel);
    T = table(repmat(run, nU, 1), unitIDs(:), single, learnR, confR(:, 1), confR(:, 2), ...
        phi(:), covN(:), flucFrac(:), base & flucFrac(:) < flucLim, base, ...
        'VariableNames', {'run', 'unit', 'single', 'learnR', 'confR_lo', 'confR_hi', ...
        'phi', 'cov', 'flucFrac', 'good_fluc', 'good_nofluc'});
    fprintf('%s: %d %s units, %d pass\n', run, nU, unitSet, sum(T.good_fluc));
end

function covB = activity_noise_cov(spikeCount, isNoise)
% activity_noise_corr.m (utils/) with cov in place of corrcoef: covariance of
% the excess contingent-window spikes (count minus the median of the preceding
% 50 motifs) with escape (~isNoise), N-1 normalisation.
    medW = 50;
    movThresh = movmedian(spikeCount, [medW-1 0], 'Endpoints', 'discard');
    movThresh = movThresh(1:end-1, :);
    excessSpikes = spikeCount(medW+1:end, :) - movThresh;
    esc = double(~isNoise(medW+1:end))';
    covB = nan(size(spikeCount, 2), 1);
    for i = 1:numel(covB)
        c = cov(excessSpikes(:, i), esc);
        covB(i) = c(1, 2);
    end
end

function [h, out] = line_with_band(x, y, col, alpha, lw)
% Straight-line fit (fit 'poly1', as fig4.m) with its 95% confidence band on the
% fitted line (predint 'functional'); returns the line handle and a one-row table.
    f = fit(x, y, 'poly1');
    xv = linspace(min(x), max(x), 200)';
    ci = predint(f, xv, 0.95, 'functional', 'on');
    fill([xv; flipud(xv)], [ci(:, 1); flipud(ci(:, 2))], col, 'FaceAlpha', alpha, 'EdgeColor', 'none');
    h = plot(xv, f(xv), 'Color', col, 'LineWidth', lw);
    fCI = confint(f);
    mdl = fitlm(x, y);
    out = table(numel(x), f.p1, fCI(1, 1), fCI(2, 1), diff(fCI(:, 1))/2, f.p2, fCI(1, 2), fCI(2, 2), ...
        mdl.Rsquared.Ordinary, mdl.Coefficients.pValue(2), ...
        'VariableNames', {'n', 'slope', 'slope_lo', 'slope_hi', 'slope_ci_halfwidth', 'intercept', ...
        'intercept_lo', 'intercept_hi', 'r2', 'p_slope'});
end

function [c, mk] = session_style(i)
% Colour (tab20-style) and marker for the i-th session, so sessions differ in
% shape as well as colour.
    cmap = [31 119 180; 174 199 232; 255 127 14; 255 187 120; 44 160 44; 152 223 138; ...
            214 39 40; 255 152 150; 148 103 189; 197 176 213; 140 86 75; 196 156 148; ...
            227 119 194; 247 182 210; 127 127 127; 199 199 199; 188 189 34; 219 219 141; ...
            23 190 207; 158 218 229] / 255;
    markers = {'o', 's', '^', 'd', 'v', 'p', 'h', '<', '>'};
    c = cmap(mod(i-1, size(cmap, 1)) + 1, :);
    mk = markers{mod(i-1, numel(markers)) + 1};
end

function lab = session_label(run)
% "bird yy-mm-dd", plus the run index for the LMAN-X runs.
    p = split(string(run), "_");
    lab = p(2) + " " + extractAfter(p(1), 2);
    if contains(run, "LMAN-X") && any(p(end) == ["0" "1" "2"]); lab = lab + " " + p(end); end
end
