function E = knp_moment(t, Y, P)
%KNP_MOMENT Centre and width of a curve from its first and second moments,
%taken over a window placed at the curve's peak.
%
%   E = knp_moment(t, Y, P)
%
%   t : nBin x 1 time (ms); Y : nBin x nCurves, one curve per column
%       (unsmoothed learning-rate or activity-noise correlation curves)
%   P : parameters (values used for the revision in fig2_nonparametric.m)
%       P.sdMs      SD (ms) of the Gaussian smoothing that locates the peak
%                   and measures the FWHM (2)
%       P.hPeak     the peak is searched within |t| <= hPeak (ms) (10)
%       P.baseLo, P.baseHi  baseline region baseLo < |t| <= baseHi (ms) (20, 40)
%       P.mult      window half-width in units of the FWHM (2/2.355, i.e.
%                   +-2 sigma for a Gaussian)
%       P.momGap    the moment baseline starts momGap ms outside each
%                   window edge (10)
%       P.momOuter  ... and runs to |t| = momOuter (40, the curve edge)
%       P.momMinMs  if that region holds fewer than momMinMs ms of bins,
%                   the baseline of step 2 is used instead (2)
%
%   For each curve:
%     1. ys = Y smoothed with a Gaussian of SD P.sdMs (kernel to +-4 SD,
%        weights renormalised at the curve ends).
%     2. b0 = median of the UNSMOOTHED curve over baseLo < |t| <= baseHi.
%     3. Peak: maximum of z = ys - b0 within |t| <= hPeak, at tPeak with
%        height h. The curve is used only if h > 0 (E.ok).
%     4. FWHM = tR - tL, where tL / tR are the times either side of the
%        peak at which z falls below h/2 (linear interpolation between
%        bins; the curve end if it never does).
%     5. Window: bins with |t - tPeak| <= P.mult*FWHM.
%     6. Moment baseline b = median of the unsmoothed curve over
%        -momOuter <= t <= lo - momGap and hi + momGap <= t <= momOuter,
%        where lo/hi are the first/last window times (b0 if that region
%        holds fewer than momMinMs ms of bins).
%     7. With w = Y - b over the window:
%        mu = sum(t.*w)/sum(w),  v = sum((t - mu).^2.*w)/sum(w).
%        The weights can be negative, so v can be <= 0; such values are
%        kept (they enter the pooled estimate unchanged).
%
%   E (fields 1 x nCurves): mu (ms), v (ms^2), lo, hi (window, ms), tPeak,
%   fwhm (ms), b0, b, fallback (step 6 used b0), ok. mu and v are NaN when
%   ~ok or sum(w) <= 0.

    tol = 1e-9;
    t = t(:);
    nT = numel(t);
    if size(Y, 1) ~= nT, Y = Y.'; end
    nC = size(Y, 2);
    dt = t(2) - t(1);
    cols = 1:nC;

    % 1. smoothed curve
    half = ceil(4*P.sdMs/dt - 1e-9);
    u = (-half:half)'*dt;
    g = exp(-u.^2/(2*P.sdMs^2));
    g = g/sum(g);
    Ys = conv2(Y, g, 'same')./repmat(conv2(ones(nT, 1), g, 'same'), 1, nC);

    % 2. baseline of the unsmoothed curve
    baseR = abs(t) > P.baseLo + tol & abs(t) <= P.baseHi + tol;
    b0 = median(Y(baseR, :), 1);
    Z = Ys - repmat(b0, nT, 1);

    % 3. peak
    Zs = Z;
    Zs(abs(t) > P.hPeak + tol, :) = -Inf;
    [h, pk] = max(Zs, [], 1);
    ok = h > 0;
    tPeak = reshape(t(pk), 1, []);

    % 4. half-maximum crossings and FWHM
    I = repmat((1:nT)', 1, nC);
    Pk = repmat(pk, nT, 1);
    below = Z < repmat(h/2, nT, 1);
    Lm = I; Lm(~(below & I < Pk)) = 0;
    iL = max(Lm, [], 1);                    % last bin below h/2 before the peak (0 if none)
    Rm = I; Rm(~(below & I > Pk)) = nT + 1;
    iR = min(Rm, [], 1);                    % first bin below h/2 after the peak (nT+1 if none)
    iLc = min(max(iL, 1), nT - 1);
    iRc = min(max(iR, 2), nT);
    zL0 = Z(sub2ind([nT nC], iLc, cols));     zL1 = Z(sub2ind([nT nC], iLc + 1, cols));
    zR0 = Z(sub2ind([nT nC], iRc - 1, cols)); zR1 = Z(sub2ind([nT nC], iRc, cols));
    tL = reshape(t(iLc), 1, []) + (h/2 - zL0)./(zL1 - zL0)*dt;
    tR = reshape(t(iRc - 1), 1, []) + (h/2 - zR0)./(zR1 - zR0)*dt;
    tL(iL == 0) = t(1);
    tR(iR == nT + 1) = t(end);
    fwhm = tR - tL;

    % 5. window
    T = repmat(t, 1, nC);
    win = abs(T - repmat(tPeak, nT, 1)) <= repmat(P.mult*fwhm, nT, 1) + tol;
    Tl = T; Tl(~win) = Inf;  lo = min(Tl, [], 1);
    Th = T; Th(~win) = -Inf; hi = max(Th, [], 1);

    % 6. moment baseline
    momR = (T >= -P.momOuter - tol & T <= repmat(lo - P.momGap, nT, 1) + tol) | ...
           (T <= P.momOuter + tol & T >= repmat(hi + P.momGap, nT, 1) - tol);
    b = colmedian_masked(Y, momR);
    fallback = sum(momR, 1)*dt < P.momMinMs - tol;
    b(fallback) = b0(fallback);

    % 7. moments of the unsmoothed curve
    W = Y - repmat(b, nT, 1);
    W(~win) = 0;
    S = sum(W, 1);
    mu = (t.'*W)./S;
    v = sum((T - repmat(mu, nT, 1)).^2.*W, 1)./S;
    bad = ~ok | ~(S > 0);
    mu(bad) = NaN;
    v(bad) = NaN;

    E = struct('mu', mu, 'v', v, 'lo', lo, 'hi', hi, 'tPeak', tPeak, 'fwhm', fwhm, ...
        'b0', b0, 'b', b, 'fallback', fallback, 'ok', ok);
end

function m = colmedian_masked(X, M)
% median of X(M(:,c), c) for every column c (NaN where the mask is empty)
    X(~M) = NaN;
    S = sort(X, 1);                         % NaNs sort to the end
    n = sum(M, 1);
    nT = size(X, 1);
    off = (0:size(X, 2)-1)*nT;
    i1 = max(floor((n + 1)/2), 1);
    i2 = max(ceil((n + 1)/2), 1);
    m = (S(i1 + off) + S(i2 + off))/2;
    m(n == 0) = NaN;
end
