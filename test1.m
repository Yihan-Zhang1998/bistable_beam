solve_elastica_a(37.5, 32, 1.378127771)
function out = solve_elastica_a(S, L, theta)
% SOLVE_ELASTICA_A  Euler elastica under horizontal tip load.
% Input:
%   S     - arc length of the bent beam (same units as L, e.g., mm)
%   L     - bottom chord length between the two red vertices (see your sketch)
%   theta - the angle (in rad) between the left red straight edge and the bottom edge.
%           Can be acute or obtuse.
%
% Model/geometry relations (consistent with our discussion):
%   Δx = S * f_x(k) = L + (S * f_y(k)) / tan(theta)
%   a  = S * f_y(k)
% where k = sin(theta_t/2) in (0,1), and
%   f_x = (2*E(m) - K(m)) / K(m),   f_y = 2*k / K(m),   m = k^2,
%   K(m), E(m) are complete elliptic integrals (MATLAB: ellipke).
%
% Output (struct):
%   out.a         - vertical size a (same units as S)
%   out.theta_t   - tip tangent angle (rad)
%   out.k         - modulus k = sin(theta_t/2)
%   out.fx, out.fy- the dimensionless functions f_x, f_y
%   out.checkLHS  - S*f_x(k)          (computed)
%   out.checkRHS  - L + S*f_y(k)/tanθ (should match checkLHS)
    arguments
        S    (1,1) double {mustBeFinite, mustBePositive}
        L    (1,1) double {mustBeFinite, mustBeNonnegative}
        theta(1,1) double {mustBeFinite}
    end
    % Guard against theta near multiples of pi/2 (tan -> inf or 0)
    if abs(cos(theta)) < 1e-12
        error('theta too close to pi/2 + n*pi; tan(theta) ill-conditioned.');
    end
    % Root function in k \in (0,1): enforce S*f_x = L + S*f_y/tan(theta)
    F = @(k) S*fx_of_k(k) - (L + S*fy_of_k(k)/tan(theta));
    % Find a bracket with sign change on (0,1)
    ks = linspace(1e-6, 1-1e-6, 2000);
    vals = arrayfun(F, ks);
    idx = find(vals(1:end-1).*vals(2:end) <= 0, 1, 'first');
    if ~isempty(idx)
        k1 = ks(idx); k2 = ks(idx+1);
        k  = fzero(F, [k1, k2]);                 % robust bracketing solve
    else
        % Fall back: use the k with minimal |F| as an initial guess
        [~, j] = min(abs(vals));
        k0 = ks(j);
        k = fzero(F, k0);
    end
    if ~(k > 0 && k < 1)
        error('Failed to find a physical solution with k in (0,1).');
    end
    if abs(F(k)) > 1e-10 * max(1, abs(S*fx_of_k(k)))
        error('No consistent solution found: residual %.3g too large.', F(k));
    end
    % Compute outputs
    m        = k.^2;
    [K, E]   = ellipke(m);
    fx       = (2*E - K)./K;
    fy       = (2*k)./K;
    a        = S*fy;                   % ← this is the vertical size you want
    theta_t  = 2*asin(k);
    out = struct('a',a,'theta_t',theta_t,'k',k, ...
                 'fx',fx,'fy',fy, ...
                 'checkLHS', S*fx, ...
                 'checkRHS', L + S*fy/tan(theta));
end
% ---- helpers ----
function fx = fx_of_k(k)
    m      = k.^2;
    [K, E] = ellipke(m);
    fx     = (2*E - K)./K;
end
function fy = fy_of_k(k)
    m      = k.^2;
    K      = ellipke(m);
    if isscalar(K), K = K(1); end    % ellipke returns [K,E]; handle both forms
    fy     = (2*k)./K;
end
