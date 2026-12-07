function [a, a2, delay, nUsed] = knp_pool(muL, vL, muC, vC)
%KNP_POOL Pooled learning-kernel width and delay across units.
%
%   [a, a2, delay, nUsed] = knp_pool(muL, vL, muC, vC)
%
%   Inputs are nUnits x nIter (one column per jitter-bootstrap iteration, or a single
%   column for the point estimate): first moments mu (ms) and second
%   central moments v (ms^2) of the learning (L) and correlation (C) curves.
%
%   The learning profile is the correlation profile convolved with the
%   kernel, so mu_L = mu_C + mu_K and v_L = v_C + v_K for every unit.
%   Width: the Fig 2 hyperbola sigma_L = sqrt(a^2 + sigma_C^2), fitted on
%   the variance scale (v_L = a^2 + v_C), has the least-squares solution
%       a2 = mean over units of (v_L - v_C),   a = sqrt(max(a2, 0)).
%   Units whose v_L - v_C is negative are kept. A unit enters only if both
%   of its variances are defined; nUsed counts the units used.
%   Delay: fig2.m fits mu_L = delay + mu_C with delay >= 0; least squares
%   gives delay = max(mean over units of (mu_L - mu_C), 0).

    d = vL - vC;
    ok = ~isnan(d);
    nUsed = sum(ok, 1);
    d(~ok) = 0;
    a2 = sum(d, 1)./nUsed;
    a = sqrt(max(a2, 0));

    m = muL - muC;
    okm = ~isnan(m);
    m(~okm) = 0;
    delay = max(sum(m, 1)./sum(okm, 1), 0);
end
