%% fig2_nonparametric.m
% Fig 2 with a non-parametric (moment-based) estimate of the learning-kernel
% delay and width, in place of fig2.m's Gaussian fits. Same 15 units and the
% same learning-rate and activity-noise correlation curves as fig2.m.
%
% Method
%   Curves  : learning-rate curve L(t) and activity-noise correlation curve
%             C(t) from the repo functions response_width_fitUncertainty and
%             contingency_correlation_uncertainty (100 us bins), extended to
%             +-40 ms of the contingency midpoint (fig2.m: +-20 ms) because
%             the baseline is taken from 20 < |t| <= 40 ms.
%   Centre and width of each curve (knp_moment):
%             the peak (maximum within |t| <= 10 ms) and the full width at
%             half maximum are measured on the curve smoothed with a Gaussian
%             of SD P.sdMs (set below), relative to the median of the unsmoothed curve over
%             20 < |t| <= 40 ms. Window = peak +- (2/2.355)*FWHM (+-2 sigma
%             for a Gaussian). The first moment mu and second central moment
%             v of the UNSMOOTHED curve are taken over the window, relative
%             to the median of the unsmoothed curve from 10 ms outside the
%             window edges out to +-40 ms. v can come out <= 0; it is kept.
%   Kernel  : L = C (*) K, so mu_K = mu_L - mu_C and v_K = v_L - v_C.
%   Pooled  : width a = sqrt(max(mean over units of (v_L - v_C), 0)), the
%             variance-scale least-squares fit of fig2.m's hyperbola
%             sigma_L = sqrt(a^2 + sigma_C^2); delay = max(mean(mu_L - mu_C), 0).
%   95% CIs : Nsim iterations.
%             Per unit (panels c-e error bars): fig2.m's jitter bootstrap;
%             in each iteration every bin of L and of C is drawn from
%             normrnd(value, CI width/4) (95% CIs of the repo functions) and
%             the moments are recomputed on the jittered curves.
%             Pooled width and delay (panel d hyperbola band, log):
%             hierarchical bootstrap over birds, experiments and units
%             (knp_hier_indices). In iteration i, birds are drawn with
%             replacement, then each drawn bird's experiments (runs), then
%             each drawn experiment's units, and the pooled values are
%             computed from the drawn units' iteration-i jitter moments, so
%             the jitter is the lowest level of the hierarchy. Bird = 2nd
%             '_' field of the run name; experiment = run. The flat jitter
%             CI (all units in every iteration, as fig2.m) is also given in
%             the log for comparison.
%   Figure  : knp_plot_fig2, the published Fig 2 layout. a, b: example
%             unit as in fig2.m. c: centres. d: widths (units with both
%             variances > 0) and the hyperbola with its 95% CI. e: per-unit
%             kernel delay and width (width = real(sqrt(v_K)), as fig2.m),
%             bars = pooled delay and width.
%
% Outputs (revision_analyses/outputs/kernel_nonparametric/)
%   fig2_nonparametric.pdf/.png/.fig, fig2_nonparametric_units.csv,
%   fig2_nonparametric.mat (struct K), fig2_nonparametric_log.txt

%% paths
knpDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(knpDir));
addpath(knpDir);
addpath(fullfile(repoRoot, 'utils'));
addpath(fullfile(repoRoot, 'external', 'ndSparse_G4_2021_03_16'));
dataDir = fullfile(repoRoot, 'presorted_data');
outDir = fullfile(repoRoot, 'revision_analyses', 'outputs', 'kernel_nonparametric');
if ~exist(outDir, 'dir'), mkdir(outDir); end
logFile = fullfile(outDir, 'fig2_nonparametric_log.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

%% set random seed
rng(0);

%% units and runs (as fig2.m)
unitVec = [58,59,61,62,65,63,64,68,71,75,148,153,38,36,214];
runVec = [repmat({'2024-11-18_11085_LMAN_nCAF_aligned.mat'}, 1, 3), ...
    repmat({'2024-11-21_11085_LMAN_nCAF_aligned.mat'}, 1, 2), ...
    repmat({'2024-11-24_11085_LMAN_nCAF_aligned.mat'}, 1, 5), ...
    repmat({'2025-11-18_Yellow33_Post-Advance_LMAN_Precise-Alignment_BOTM_1_aligned.mat'}, 1, 2), ...
    repmat({'2025-11-19_Yellow33_Post-Advance_LMAN_Precise-Alignment_BOTM_0_aligned.mat'}, 1, 2), ...
    repmat({'2025-12-05_11384_Post-Advance_LMAN_Precise-Timing_BOTM_1_aligned.mat'}, 1, 1)];

% hierarchy: bird = 2nd '_' field of the run name; experiment = run
birdTok = regexp(runVec, '^\d{4}-\d{2}-\d{2}_([^_]+)_', 'tokens', 'once');
birdName = cellfun(@(c) c{1}, birdTok, 'UniformOutput', false);
[birdList, ~, birdID] = unique(birdName, 'stable');
[expList, ~, expID] = unique(runVec, 'stable');

%% parameters
ww = 0.04;          % curves to +-40 ms of the contingency midpoint (s)
downsampW = 3;      % 100 us bins (as fig2.m)
Nsim = 1000;        % bootstrap iterations (jitter as fig2.m; one hierarchical draw each)
P = struct('sdMs', 1, 'hPeak', 10, 'baseLo', 20, 'baseHi', 40, 'mult', 2/2.355, ...
    'momGap', 10, 'momOuter', 40, 'momMinMs', 2);   % knp_moment
exRun = '2024-11-21_11085_LMAN_nCAF_aligned.mat';  % example unit of panels a, b (as fig2.m)
exUnit = 65;
exWW = 0.02;        % display: +-20 ms ...
exBinS = .0005;     % ... in 0.5 ms bins (as fig2.m)

fprintf('fig2_nonparametric  %s\n', datestr(now));
fprintf(['window = peak +- %.4f*FWHM; peak and FWHM from the SD %g ms smoothed curve relative to the median of the ' ...
    'unsmoothed curve over %g < |t| <= %g ms; moments of the unsmoothed curve relative to the median from %g ms outside ' ...
    'the window to +-%g ms; %d iterations of jitter (SD = CI width/4, as fig2.m) within a hierarchical bootstrap (bird > experiment > unit)\n'], P.mult, P.sdMs, P.baseLo, P.baseHi, ...
    P.momGap, P.momOuter, Nsim);

%% per-unit moments and jitter bootstrap
nU = numel(unitVec);
z1 = NaN(nU, 1); zS = NaN(nU, Nsim);
muL = z1; vL = z1; muC = z1; vC = z1;
simMuL = zS; simVL = zS; simMuC = zS; simVC = zS;
win = struct('loL', z1, 'hiL', z1, 'tPeakL', z1, 'fwhmL', z1, 'b0L', z1, 'bL', z1, 'fallbackL', z1, ...
    'loC', z1, 'hiC', z1, 'tPeakC', z1, 'fwhmC', z1, 'b0C', z1, 'bC', z1, 'fallbackC', z1);
curRun = '';
tStart = tic;
for k = 1:nU
    if ~strcmp(curRun, runVec{k})
        R = knp_load_run(dataDir, runVec{k});
        curRun = runVec{k};
    end
    u = unitVec(k);
    U = knp_get_unit(R, u);

    % curves and their 95% CIs, exactly as fig2.m computes them (+-40 ms)
    [tvals, learnR, confR] = response_width_fitUncertainty(U.unitSignal, U.np_fs, U.snipDelay, U.cW, ...
        u, u, [], true, ww, downsampW);
    [~, frateCorr, confC] = contingency_correlation_uncertainty(U.unitSignal, U.np_fs, U.snipDelay, U.cW, ...
        u, u, U.isNoise, [], true, ww, downsampW);
    t = tvals(:);

    % moments of the real curves
    EL = knp_moment(t, learnR(:), P);
    EC = knp_moment(t, frateCorr(:), P);
    muL(k) = EL.mu; vL(k) = EL.v; muC(k) = EC.mu; vC(k) = EC.v;
    for f = {'lo', 'hi', 'tPeak', 'fwhm', 'b0', 'b', 'fallback'}
        win.([f{1} 'L'])(k) = EL.(f{1});
        win.([f{1} 'C'])(k) = EC.(f{1});
    end

    % jitter bootstrap (fig2.m): every bin drawn from normrnd(value, CI width/4),
    % learning curve then correlation curve in each iteration, as in fig2.m
    sdLj = (confR(:, 2) - confR(:, 1))/4;
    sdCj = (confC(:, 2) - confC(:, 1))/4;
    simL = zeros(numel(t), Nsim); simC = simL;
    for i = 1:Nsim
        simL(:, i) = normrnd(learnR(:), sdLj);
        simC(:, i) = normrnd(frateCorr(:), sdCj);
    end
    ESL = knp_moment(t, simL, P);
    ESC = knp_moment(t, simC, P);
    simMuL(k, :) = ESL.mu; simVL(k, :) = ESL.v; simMuC(k, :) = ESC.mu; simVC(k, :) = ESC.v;

    % example unit for panels a, b (fig2.m display)
    if u == exUnit && strcmp(runVec{k}, exRun)
        binEx = round(exBinS*U.np_fs);
        [ex.t, ex.corr, ex.confC] = contingency_correlation_uncertainty(U.unitSignal, U.np_fs, U.snipDelay, ...
            U.cW, u, u, U.isNoise, [], true, exWW, binEx);
        [~, ex.learn, ex.confR] = response_width_fitUncertainty(U.unitSignal, U.np_fs, U.snipDelay, ...
            U.cW, u, u, [], true, exWW, binEx);
        ex.cWms = U.cW*1000;
    end

    fprintf(['%2d u%-3d | L: peak %5.1f FWHM %5.2f win [%5.1f %5.1f] mu %6.2f v %7.2f | ' ...
        'C: peak %5.1f FWHM %5.2f win [%5.1f %5.1f] mu %6.2f v %7.2f | v_K %7.2f | %.0f s\n'], k, u, ...
        EL.tPeak, EL.fwhm, EL.lo, EL.hi, EL.mu, EL.v, EC.tPeak, EC.fwhm, EC.lo, EC.hi, EC.mu, EC.v, ...
        EL.v - EC.v, toc(tStart));
end
clear R U simL simC

%% pooled kernel width and delay
[a, a2, delay, nUsed] = knp_pool(muL, vL, muC, vC);

% flat jitter bootstrap (as fig2.m): all units in every iteration
[simAFlat, simA2Flat, simDelayFlat] = knp_pool(simMuL, simVL, simMuC, simVC);

% hierarchical bootstrap: birds -> experiments -> units, iteration-i jitter
% moments of the drawn units (these draws come after all jitter draws)
simA = zeros(1, Nsim); simA2 = simA; simDelay = simA;
hierIdx = cell(Nsim, 1);
for i = 1:Nsim
    idx = knp_hier_indices(birdID, expID);
    hierIdx{i} = idx;
    [simA(i), simA2(i), simDelay(i)] = knp_pool(simMuL(idx, i), simVL(idx, i), simMuC(idx, i), simVC(idx, i));
end
nUnitsDraw = cellfun(@numel, hierIdx);
nBirdsDraw = cellfun(@(x) numel(unique(birdID(x))), hierIdx);

aCI = prctile(simA, [2.5 97.5]);
a2CI = prctile(simA2, [2.5 97.5]);
delayCI = prctile(simDelay, [2.5 97.5]);

%% per-unit values and 95% CIs
ci = @(X) prctile(X, [2.5 97.5], 2);
sdL = sqrt(max(vL, 0)); sdL(~(vL > 0)) = NaN;
sdC = sqrt(max(vC, 0)); sdC(~(vC > 0)) = NaN;
muK = muL - muC;
vK = vL - vC;
sdK = real(sqrt(vK));                       % 0 where v_K <= 0, as fig2.m's real(sqrt(...))
muLci = ci(simMuL); muCci = ci(simMuC);
sdLci = ci(sqrt(max(simVL, 0))); sdCci = ci(sqrt(max(simVC, 0)));
muKci = ci(simMuL - simMuC); sdKci = ci(real(sqrt(simVL - simVC)));

%% text output
fprintf('\n');
fprintf('birds:');
for b = 1:numel(birdList)
    fprintf(' %s (%d experiment(s), %d unit(s));', birdList{b}, numel(unique(expID(birdID == b))), sum(birdID == b));
end
fprintf('\n');
fprintf('95%% CIs below: hierarchical bootstrap (bird > experiment > unit > jitter)\n');
fprintf('kernel delay = %.3f ms (95%% CI %.3f to %.3f)\n', delay, delayCI(1), delayCI(2));
fprintf('kernel width = %.3f ms (95%% CI %.3f to %.3f); a^2 = %.3f ms^2 (95%% CI %.3f to %.3f); a^2 <= 0 in %.1f%% of iterations\n', ...
    a, aCI(1), aCI(2), a2, a2CI(1), a2CI(2), 100*mean(simA2 <= 0));
fprintf('hierarchical draws: units per draw median %g (range %d-%d); draws with 1/2/3 distinct birds: %.1f/%.1f/%.1f%%\n', ...
    median(nUnitsDraw), min(nUnitsDraw), max(nUnitsDraw), 100*mean(nBirdsDraw == 1), 100*mean(nBirdsDraw == 2), ...
    100*mean(nBirdsDraw == 3));
fprintf('for comparison, flat jitter bootstrap (all units every iteration, as fig2.m): delay 95%% CI %.3f to %.3f; width 95%% CI %.3f to %.3f; a^2 <= 0 in %.1f%%\n', ...
    prctile(simDelayFlat, 2.5), prctile(simDelayFlat, 97.5), prctile(simAFlat, 2.5), prctile(simAFlat, 97.5), ...
    100*mean(simA2Flat <= 0));
fprintf('units used %d of %d; units with v_K <= 0: %s\n', nUsed, nU, sprintf('%d ', unitVec(vK <= 0)));
fprintf('units with v_L <= 0: %s; with v_C <= 0: %s (not shown in panel d)\n', ...
    sprintf('%d ', unitVec(~(vL > 0))), sprintf('%d ', unitVec(~(vC > 0))));
fprintf('correlation width = %.3f +/- %.3f ms (mean +/- s.d., units with v_C > 0)\n', mean(sdC(vC > 0)), std(sdC(vC > 0)));
fprintf('learning width range = %.3f to %.3f ms; learning width = %.3f +/- %.3f ms\n', ...
    min(sdL(vL > 0)), max(sdL(vL > 0)), mean(sdL(vL > 0)), std(sdL(vL > 0)));
fprintf('mean per-unit kernel delay = %.3f +/- %.3f ms\n', mean(muK), std(muK));
fprintf('moment-baseline fallback in %d of %d curves\n', sum(win.fallbackL) + sum(win.fallbackC), 2*nU);

%% save
K = struct('unitVec', unitVec(:), 'runVec', {runVec(:)}, 'P', P, 'ww', ww, ...
    'downsampW', downsampW, 'Nsim', Nsim, 'muL', muL, 'vL', vL, 'muC', muC, 'vC', vC, ...
    'simMuL', simMuL, 'simVL', simVL, 'simMuC', simMuC, 'simVC', simVC, 'win', win, 'a', a, 'a2', a2, 'delay', delay, ...
    'aCI', aCI, 'a2CI', a2CI, 'delayCI', delayCI, 'simA', simA, 'simA2', simA2, 'simDelay', simDelay, ...
    'simAFlat', simAFlat, 'simA2Flat', simA2Flat, 'simDelayFlat', simDelayFlat, ...
    'birdName', {birdName(:)}, 'birdList', {birdList(:)}, 'birdID', birdID(:), 'expList', {expList(:)}, 'expID', expID(:), ...
    'hierIdx', {hierIdx}, 'nUnitsDraw', nUnitsDraw, 'nBirdsDraw', nBirdsDraw, 'ex', ex);
save(fullfile(outDir, 'fig2_nonparametric.mat'), 'K', '-v7');

fid = fopen(fullfile(outDir, 'fig2_nonparametric_units.csv'), 'w');
fprintf(fid, ['unit,run,muL,muL_lo,muL_hi,varL,sdL,sdL_lo,sdL_hi,muC,muC_lo,muC_hi,varC,sdC,sdC_lo,sdC_hi,' ...
    'muK,muK_lo,muK_hi,varK,sdK,sdK_lo,sdK_hi,peakL,fwhmL,winL_lo,winL_hi,peakC,fwhmC,winC_lo,winC_hi\n']);
for k = 1:nU
    fprintf(fid, '%d,%s', unitVec(k), strrep(runVec{k}, '_aligned.mat', ''));
    fprintf(fid, ',%.6g', [muL(k) muLci(k, :) vL(k) sdL(k) sdLci(k, :) muC(k) muCci(k, :) vC(k) sdC(k) sdCci(k, :) ...
        muK(k) muKci(k, :) vK(k) sdK(k) sdKci(k, :) win.tPeakL(k) win.fwhmL(k) win.loL(k) win.hiL(k) ...
        win.tPeakC(k) win.fwhmC(k) win.loC(k) win.hiC(k)]);
    fprintf(fid, '\n');
end
fclose(fid);

%% figure
F = struct('ex', ex, 'muL', muL, 'muC', muC, 'muLci', muLci, 'muCci', muCci, ...
    'sdL', sdL, 'sdC', sdC, 'sdLci', sdLci, 'sdCci', sdCci, ...
    'muK', muK, 'muKci', muKci, 'sdK', sdK, 'sdKci', sdKci, 'a', a, 'aCI', aCI, 'delay', delay);
knp_plot_fig2(F, fullfile(outDir, 'fig2_nonparametric'));

fprintf('done in %.0f s; outputs in %s\n', toc(tStart), outDir);
diary off;
