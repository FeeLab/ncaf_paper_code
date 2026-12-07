function fig = knp_plot_fig2(F, outBase)
%KNP_PLOT_FIG2 Fig 2 of the paper with moment-based centres and widths,
%in the published layout and style.
%
%   fig = knp_plot_fig2(F, outBase)
%
%   F       : struct built by fig2_nonparametric.m
%     ex.t, ex.corr, ex.confC, ex.learn, ex.confR, ex.cWms  example unit
%             (panels a, b; fig2.m display: +-20 ms, 0.5 ms bins)
%     muL, muC, muLci, muCci          first moments and 95% CIs (c; jitter bootstrap)
%     sdL, sdC, sdLci, sdCci          sqrt of the second moments, CIs (d);
%                                     NaN where the variance is <= 0
%     muK, muKci, sdK, sdKci          per-unit kernel delay / width (e)
%     a, aCI, delay                   pooled kernel width, its 95% CI (hyperbola
%                                     band in d; hierarchical bootstrap), delay
%   outBase : output path without extension (.pdf and .png are written,
%             and .fig in MATLAB)
%
%   Layout, colours, alphas, line widths and font sizes are measured from
%   the published figure (bioRxiv 2026.07.31.740148, Fig 2; 3.25 x 3.54 in):
%   Okabe-Ito colours, 95% CI envelopes at alpha 0.2, error bars at alpha
%   0.5, range-bar axes offset from the data, and marginal distributions
%   (dashes) along the axes of c and d.

    W = 3.25; H = 3.54;                       % figure size (in)
    pxW = 1063; pxH = 1159;                   % pixel grid of the published figure
    cCorr = [204 121 167]/255;                % reddish purple
    cLearn = [213 94 0]/255;                  % vermillion
    cOff = [0 114 178]/255;                   % blue
    cWid = [0 158 115]/255;                   % bluish green
    S.font = 'Arial';
    S.fsTick = 5.5; S.fsLabel = 5.25; fsLetter = 7.5;
    S.lwAxis = 0.5; S.tickMaj = 1.3; S.tickMin = 0.9; S.tickGap = 1.0;
    lwCurve = 0.75; lwErr = 0.5; lwRef = 0.5; msDot = 2;
    gRef = [0.3 0.3 0.3];                     % zero lines and contingent-window edges in a, b
    gDash = [0.65 0.65 0.65];                 % dashed zero lines in c
    gZero = [0.6 0.6 0.6];                    % zero line in e
    eb = @(c) 1 - 0.5*(1 - c);                % alpha 0.5 on white

    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 W H], ...
        'PaperUnits', 'inches', 'PaperSize', [W H], 'PaperPosition', [0 0 W H], ...
        'Renderer', 'painters', 'InvertHardcopy', 'off');
    % axes boxes [left right bottom top] in published-figure pixels; the
    % left and bottom edges are the axis lines
    box.a = [99 625 522 53]; box.b = [99 625 1064 636];
    box.c = [731 1035 332 38]; box.d = [731 1030 728 414]; box.e = [731 1032 1110 840];
    mk = @(bx) axes('Position', [bx(1)/pxW, 1 - bx(3)/pxH, (bx(2) - bx(1))/pxW, (bx(3) - bx(4))/pxH], ...
        'Visible', 'off', 'NextPlot', 'add', 'FontName', S.font);

    %% a, b: example unit
    E = F.ex;
    for p = 1:2
        if p == 1
            ax = mk(box.a); y = E.corr(:); ci = E.confC; c = cCorr;
            ylab = {'Correlation between activity and', 'DAF escape'};
        else
            ax = mk(box.b); y = E.learn(:); ci = E.confR; c = cLearn;
            ylab = {'Learning rate (Hz/trial)'};
        end
        t = E.t(:);
        [wPt, hPt] = axpts(ax, W, H);
        yt = nice_ticks(min(ci(:)), max(ci(:)));
        xl = padlim(-20, 20, 2.9, 0.5, wPt);
        yl = padlim(min([ci(:); yt(1)]), max([ci(:); yt(end)]), 7, 0.5, hPt);
        set(ax, 'XLim', xl, 'YLim', yl);
        fill([t; flipud(t)], [ci(:, 1); flipud(ci(:, 2))], c, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'Parent', ax);
        line([-20 20], [0 0], 'Color', gRef, 'LineWidth', 0.4, 'Parent', ax);
        for xw = [-1 1]*E.cWms/2
            line([xw xw], yt([1 end]), 'Color', gRef, 'LineStyle', '--', 'LineWidth', lwRef, 'Parent', ax);
        end
        line(t, y, 'Color', c, 'LineWidth', lwCurve, 'Parent', ax);
        frame_x(ax, S, [-20 20], -20:10:20, -15:10:15, 'Time relative to contingent window midpoint (ms)', wPt, hPt);
        frame_y(ax, S, yt([1 end]), yt, [], ylab, wPt, hPt);
    end

    %% c: centres
    ax = mk(box.c); [wPt, hPt] = axpts(ax, W, H);
    xr = [min(F.muCci(:, 1)) max(F.muCci(:, 2))]; yr = [min(F.muLci(:, 1)) max(F.muLci(:, 2))];
    set(ax, 'XLim', padlim(xr(1), xr(2), 5.8, 0.7, wPt), 'YLim', padlim(yr(1), yr(2), 6, 0.5, hPt));
    line(get(ax, 'XLim'), [0 0], 'Color', gDash, 'LineStyle', '--', 'LineWidth', lwRef, 'Parent', ax);
    line([0 0], get(ax, 'YLim'), 'Color', gDash, 'LineStyle', '--', 'LineWidth', lwRef, 'Parent', ax);
    errbars(ax, F.muC, F.muL, F.muCci, F.muLci, eb(cOff), lwErr);
    line(F.muC, F.muL, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', msDot, ...
        'MarkerFaceColor', cOff, 'MarkerEdgeColor', 'none', 'Parent', ax);
    rugs(ax, F.muC, F.muL, S, wPt, hPt);
    frame_x(ax, S, xr, nice_ticks(xr(1), xr(2)), [], 'Correlation offset (ms)', wPt, hPt);
    frame_y(ax, S, yr, nice_ticks(yr(1), yr(2)), [], {'Learning offset (ms)'}, wPt, hPt);

    %% d: widths and the hyperbola sigma_L = sqrt(a^2 + sigma_C^2)
    ax = mk(box.d); [wPt, hPt] = axpts(ax, W, H);
    ok = ~isnan(F.sdL) & ~isnan(F.sdC);
    xr = [min(F.sdCci(ok, 1)) max(F.sdCci(ok, 2))]; yr = [min(F.sdLci(ok, 1)) max(F.sdLci(ok, 2))];
    xl = padlim(xr(1), xr(2), 5.8, 0.7, wPt); yl = padlim(yr(1), yr(2), 6, 0.5, hPt);
    set(ax, 'XLim', xl, 'YLim', yl);
    xs = linspace(max(xl(1), 0), xl(2), 200);
    fill([xs fliplr(xs)], [sqrt(F.aCI(1)^2 + xs.^2) fliplr(sqrt(F.aCI(2)^2 + xs.^2))], [0 0 0], ...
        'FaceAlpha', 0.1, 'EdgeColor', 'none', 'Parent', ax);
    line([0 max(xl(2), yl(2))], [0 max(xl(2), yl(2))], 'Color', gRef, 'LineStyle', '--', 'LineWidth', lwRef, 'Parent', ax);
    line(xs, sqrt(F.a^2 + xs.^2), 'Color', 'k', 'LineWidth', 0.6, 'Parent', ax);
    errbars(ax, F.sdC(ok), F.sdL(ok), F.sdCci(ok, :), F.sdLci(ok, :), eb(cWid), lwErr);
    line(F.sdC(ok), F.sdL(ok), 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', msDot, ...
        'MarkerFaceColor', cWid, 'MarkerEdgeColor', 'none', 'Parent', ax);
    rugs(ax, F.sdC(ok), F.sdL(ok), S, wPt, hPt);
    frame_x(ax, S, xr, nice_ticks(xr(1), xr(2)), [], 'Correlation width (ms)', wPt, hPt);
    frame_y(ax, S, yr, nice_ticks(yr(1), yr(2)), [], {'Learning width (ms)'}, wPt, hPt);

    %% e: kernel delay and width per unit, bars = pooled estimates
    ax = mk(box.e); [wPt, hPt] = axpts(ax, W, H);
    allv = [F.muKci(:); F.sdKci(:); F.muK(:); F.sdK(:); 0];
    yt = nice_ticks(min(allv), max(allv));
    xl = [-0.64 1.48];
    set(ax, 'XLim', xl, 'YLim', padlim(min([allv; yt(1)]), max([allv; yt(end)]), 0.8, 0.5, hPt));
    bw = 0.42;
    vals = [F.delay F.a]; cols = {cOff, cWid};
    for j = 1:2
        patch(j - 1 + [-bw bw bw -bw], [0 0 vals(j) vals(j)], cols{j}, 'FaceAlpha', 0.2, ...
            'EdgeColor', cols{j}, 'EdgeAlpha', 0.55, 'LineWidth', 0.5, 'Parent', ax);
    end
    line(xl, [0 0], 'Color', gZero, 'LineWidth', 0.5, 'Parent', ax);
    nU = numel(F.muK);
    xo = linspace(-0.3, 0.3, nU)';
    pts = {F.muK(:), F.sdK(:)}; cis = {F.muKci, F.sdKci};
    for j = 1:2
        xj = xo + (j - 1);
        line([xj xj]', cis{j}', 'Color', eb(cols{j}), 'LineWidth', lwErr, 'Parent', ax);
        line(xj, pts{j}, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', msDot, ...
            'MarkerFaceColor', cols{j}, 'MarkerEdgeColor', 'none', 'Parent', ax);
    end
    dy = pt2dat(ax, 3.3, hPt, 'y');
    text(0, -dy, 'Offset', 'Color', cOff, 'FontName', S.font, 'FontSize', S.fsTick, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Parent', ax);
    text(1, -dy, 'Width', 'Color', cWid, 'FontName', S.font, 'FontSize', S.fsTick, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Parent', ax);
    text(0.5, -pt2dat(ax, 10.3, hPt, 'y'), 'Kernel parameters', 'FontName', S.font, 'FontSize', S.fsLabel, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Parent', ax);
    frame_y(ax, S, yt([1 end]), yt, [], {'Width or offset (ms)'}, wPt, hPt);

    %% panel letters (baselines measured from the published figure)
    axL = axes('Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1], 'NextPlot', 'add');
    let = {'a', 18, 35; 'b', 18, 631; 'c', 662, 35; 'd', 662, 416; 'e', 662, 809};
    for i = 1:size(let, 1)
        text(let{i, 2}/pxW, 1 - let{i, 3}/pxH, let{i, 1}, 'FontName', S.font, 'FontSize', fsLetter, ...
            'FontWeight', 'bold', 'VerticalAlignment', 'baseline', 'Parent', axL);
    end

    print(fig, [outBase '.pdf'], '-dpdf', '-painters');
    print(fig, [outBase '.png'], '-dpng', '-r600');
    if ~exist('OCTAVE_VERSION', 'builtin')
        savefig(fig, [outBase '.fig']);
    end
end

%% helpers ------------------------------------------------------------------

function [wPt, hPt] = axpts(ax, W, H)
% axes size in points
    p = get(ax, 'Position');
    wPt = p(3)*W*72; hPt = p(4)*H*72;
end

function lim = padlim(lo, hi, padLo, padHi, lenPt)
% limits that leave padLo / padHi points between [lo hi] and the axes edges
    if hi <= lo, hi = lo + 1; end
    s = (hi - lo)/(1 - (padLo + padHi)/lenPt);
    lim = [lo - padLo*s/lenPt, hi + padHi*s/lenPt];
end

function d = pt2dat(ax, pts, lenPt, which)
% points -> data units along x or y
    if which == 'x', l = get(ax, 'XLim'); else, l = get(ax, 'YLim'); end
    d = pts*diff(l)/lenPt;
end

function tk = nice_ticks(lo, hi)
% ticks at the largest 1/2/5 x 10^k step that gives at least 3 intervals
% over [lo hi] (as in the published panels), covering [lo hi] to within a
% quarter step
    r = hi - lo;
    if ~(r > 0), r = max(abs(hi), 1); end
    steps = [1 2 5]'*10.^(floor(log10(r)) - 2:floor(log10(r)) + 1);
    steps = sort(steps(:));
    st = steps(find(r./steps >= 3, 1, 'last'));
    tk = (ceil((lo - 0.25*st)/st):floor((hi + 0.25*st)/st))*st;
    tk(abs(tk) < st*1e-9) = 0;
end

function s = tick_str(v)
% tick label with a typographic minus
    s = sprintf('%g', v);
    s = strrep(s, '-', char(8722));
end

function w = str_width(s, fs)
% approximate width (pt) of a tick label in Arial
    w = 0;
    for ch = s
        if ch == '.', w = w + 0.278*fs;
        elseif ch == char(8722), w = w + 0.584*fs;
        else, w = w + 0.556*fs;
        end
    end
end

function frame_x(ax, S, rng, tk, tkMinor, lab, wPt, hPt)
% x axis drawn as a range bar along the bottom edge of the axes
    yl = get(ax, 'YLim'); y0 = yl(1);
    dMaj = pt2dat(ax, S.tickMaj, hPt, 'y'); dMin = pt2dat(ax, S.tickMin, hPt, 'y');
    line(rng, [y0 y0], 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
    for v = tk
        line([v v], [y0 y0 - dMaj], 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
        text(v, y0 - dMaj - pt2dat(ax, S.tickGap, hPt, 'y'), tick_str(v), 'FontName', S.font, ...
            'FontSize', S.fsTick, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Parent', ax);
    end
    for v = tkMinor
        line([v v], [y0 y0 - dMin], 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
    end
    text(mean(rng), y0 - pt2dat(ax, 9.8, hPt, 'y'), lab, 'FontName', S.font, 'FontSize', S.fsLabel, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Parent', ax);
end

function frame_y(ax, S, rng, tk, tkMinor, lab, wPt, hPt)
% y axis drawn as a range bar along the left edge of the axes; lab is a
% cell array of label lines (top line first)
    xl = get(ax, 'XLim'); x0 = xl(1);
    dMaj = pt2dat(ax, S.tickMaj, wPt, 'x'); dMin = pt2dat(ax, S.tickMin, wPt, 'x');
    line([x0 x0], rng, 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
    wMax = 0;
    for v = tk
        line([x0 x0 - dMaj], [v v], 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
        s = tick_str(v); wMax = max(wMax, str_width(s, S.fsTick));
        text(x0 - dMaj - pt2dat(ax, S.tickGap, wPt, 'x'), v, s, 'FontName', S.font, 'FontSize', S.fsTick, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Parent', ax);
    end
    for v = tkMinor
        line([x0 x0 - dMin], [v v], 'Color', 'k', 'LineWidth', S.lwAxis, 'Clipping', 'off', 'Parent', ax);
    end
    % pt from the axis line to the nearest label line: as published (8.8 pt),
    % or more if the tick labels are wider (ink width ~0.6 x advance width)
    off = max(8.8, S.tickMaj + S.tickGap + 0.6*wMax + 1.0);
    nL = numel(lab);
    for i = 1:nL
        xi = x0 - pt2dat(ax, off + (nL - i)*1.3*S.fsLabel, wPt, 'x');
        text(xi, mean(rng), lab{i}, 'FontName', S.font, 'FontSize', S.fsLabel, 'Rotation', 90, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Parent', ax);
    end
end

function errbars(ax, x, y, xci, yci, c, lw)
% horizontal and vertical 95% CI bars
    x = x(:); y = y(:);
    line(xci', [y y]', 'Color', c, 'LineWidth', lw, 'Parent', ax);
    line([x x]', yci', 'Color', c, 'LineWidth', lw, 'Parent', ax);
end

function rugs(ax, xv, yv, S, wPt, hPt)
% marginal distributions: short dashes just inside the x and y axis lines
    xl = get(ax, 'XLim'); yl = get(ax, 'YLim');
    g = 0.9; len = 1.8;                                 % pt
    y1 = yl(1) + pt2dat(ax, g, hPt, 'y'); y2 = y1 + pt2dat(ax, len, hPt, 'y');
    x1 = xl(1) + pt2dat(ax, g, wPt, 'x'); x2 = x1 + pt2dat(ax, len, wPt, 'x');
    xv = xv(:); yv = yv(:);
    line([xv xv]', repmat([y1; y2], 1, numel(xv)), 'Color', 'k', 'LineWidth', S.lwAxis, 'Parent', ax);
    line(repmat([x1; x2], 1, numel(yv)), [yv yv]', 'Color', 'k', 'LineWidth', S.lwAxis, 'Parent', ax);
end
