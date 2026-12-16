function res = floquetSweep(makeSys, pVals, methods, varargin)
% FLOQUETSWEEP  Evaluate a FloquetSystem over a parameter sweep.
%
%   res = floquetSweep(makeSys, pVals)
%   res = floquetSweep(makeSys, pVals, methods)
%   res = floquetSweep(makeSys, pVals, methods, 'nRange', -4:4, 'NHill', 15, 'nPer', 50)
%
%   makeSys : function handle p -> FloquetSystem, e.g.
%             @(nu) FloquetSystem.mathieuDamped(nu, nu, 0.01)
%   pVals   : vector of parameter values
%   methods : cell array, any of 'winding', 'hill', 'participation'
%             (exponents, bubble flag and bubble counting are always computed)
%
%   res     : struct with one row per parameter value
%     .param          parameter values (column)
%     .sigma          real parts of the exponents           (np x n)
%     .omegaPrincipal imaginary parts, principal value       (np x n)
%     .mu             characteristic multipliers             (np x n)
%     .isBubble       real multipliers (resonance region)
%     .m_bubble       addition factor by bubble counting (classical construction)
%     .m_winding, .omega_winding, .halfTurns      ('winding')
%     .m_hill, .omega_hill, .ReHill               ('hill')
%     .phi, .nRange                               ('participation')
%
%   In MATLAB, struct2table(rmfield(res, 'nRange')) gives a table.

if nargin < 3 || isempty(methods), methods = {}; end
o.nRange = -4:4;
o.NHill  = [];
o.nPer   = [];
for i = 1:2:numel(varargin)
    o.(varargin{i}) = varargin{i+1};
end

pVals = pVals(:);
np    = numel(pVals);
S0    = makeSys(pVals(1));
n     = S0.n;

res.param          = pVals;
res.sigma          = zeros(np, n);
res.omegaPrincipal = zeros(np, n);
res.mu             = zeros(np, n);
res.isBubble       = false(np, 1);
doW = any(strcmp(methods, 'winding'));
doH = any(strcmp(methods, 'hill'));
doP = any(strcmp(methods, 'participation'));
if doW
    res.m_winding = zeros(np, 1); res.omega_winding = zeros(np, 1); res.halfTurns = zeros(np, 1);
end
if doH
    res.m_hill = zeros(np, 1); res.omega_hill = zeros(np, 1); res.ReHill = zeros(np, n);
end
if doP
    res.nRange = o.nRange;
    res.phi    = zeros(np, numel(o.nRange));
end

for k = 1:np
    if k == 1, S = S0; else, S = makeSys(pVals(k)); end
    [s, mu] = S.exponents();
    res.sigma(k, :)          = real(s).';
    res.omegaPrincipal(k, :) = imag(s).';
    res.mu(k, :)             = mu.';
    res.isBubble(k)          = S.isBubble();
    if doW
        [res.m_winding(k), res.omega_winding(k), res.halfTurns(k)] = S.windingM(o.nPer);
    end
    if doH
        [res.m_hill(k), res.omega_hill(k)] = S.hillM(o.NHill);
        res.ReHill(k, :) = S.hillRealParts(o.NHill).';
    end
    if doP
        res.phi(k, :) = S.participation(o.nRange);
    end
end

res.m_bubble = bubbleCount(res.isBubble);
end

% -------------------------------------------------------------------------
function m = bubbleCount(isBubble)
% Classical construction: the addition factor increases by 0.5 each time
% a resonance region (bubble) opens. Starts at 0 at the first parameter value.
m = zeros(size(isBubble));
for k = 2:numel(isBubble)
    m(k) = m(k-1) + 0.5 * (isBubble(k) && ~isBubble(k-1));
end
end
