%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Strutt chart, characteristic exponents and addition factor of the
% damped Mathieu equation
%     phi'' + 2D phi' + (nu_0^2 + nu_C^2 cos(psi)) phi = 0
% along the diagonal nu_0^2 = nu_C^2.
%
% Addition factor by three methods:
%   m_bubble  : classical construction (bubble counting)
%   m_winding : rotation number of the transition matrix
%   m_hill    : eigenvectors of the Hill matrix
%
% Template for the figure scripts: all computations are done by
% FloquetSystem / floquetSweep, this script only sets parameters and plots.
% Replaces the computations of Strutt_Hill_Mathieu_Arnold.m.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; clear; close all;
addpath(fileparts(mfilename('fullpath')));   % folder with FloquetSystem.m and floquetSweep.m

% --- Parameters ---
loadMat  = 1;              % mat-file laden, wenn Ergebnisse mit gleichem D vorhanden
D        = 0.01;           % damping
SW       = 0.1;            % step width of the grid
nuMax    = 9;              % upper bound for nu_0^2 and nu_C^2
doStrutt = true;           % stability map over the full grid (8281 ODE solves)

% --- Output folders ---
fDir = fullfile('figureFolder', 'figureFolder_FloquetSystem');
dDir = fullfile('dataFolder',   'dataFolder_FloquetSystem');
if ~isfolder(fDir), mkdir(fDir); end
if ~isfolder(dDir), mkdir(dDir); end
baseName = strrep(sprintf('StruttAdditionFactor_MathieuDamped_D%g_SW%g_max%g', D, SW, nuMax), '.', 'p');
matFile  = fullfile(dDir, [baseName, '.mat']);

% =====================================================================
% 1) Load existing results (same D, SW, nuMax) or compute them
% =====================================================================
nuVals  = 0:SW:nuMax;
haveMat = false;
if loadMat == 1 && isfile(matFile)
    L = load(matFile);
    haveMat = all(isfield(L, {'res', 'D', 'SW', 'nuMax', 'stable'})) ...
        && L.D == D && L.SW == SW && L.nuMax == nuMax ...
        && all(isfield(L.res, {'m_winding', 'm_hill', 'ReHill'})) ...
        && (~doStrutt || ~isempty(L.stable));
    if haveMat
        res    = L.res;
        stable = L.stable;
        fprintf('Loaded results from %s\n', matFile);
    else
        fprintf('%s does not match the current parameters, recomputing.\n', matFile);
    end
end

if ~haveMat
    % --- Strutt chart: stability over the (nu_0^2, nu_C^2) grid ---
    stable = [];
    if doStrutt
        optsMap = struct('dense', false);       % monodromy matrix only
        stable  = false(numel(nuVals));         % rows: nu_C^2, columns: nu_0^2
        for i0 = 1:numel(nuVals)
            for iC = 1:numel(nuVals)
                S = FloquetSystem.mathieuDamped(nuVals(i0), nuVals(iC), D, 1, optsMap);
                [~, mu] = S.exponents();
                stable(iC, i0) = max(abs(mu)) < 1;
            end
        end
    end

    % --- Diagonal sweep: exponents and addition factor ---
    res = floquetSweep(@(nu) FloquetSystem.mathieuDamped(nu, nu, D), nuVals, {'winding', 'hill'});

    save(matFile, 'res', 'stable', 'D', 'SW', 'nuMax');
    try
        writetable(struct2table(res), fullfile(dDir, [baseName, '.xlsx']));
    catch ME
        warning('Excel export skipped: %s', ME.message);
    end
end
[NU0, NUC] = meshgrid(nuVals, nuVals);

fprintf('Points: %d | m_winding ~= m_bubble: %d | m_hill ~= m_bubble: %d | max|Re - ReHill|: %.2e\n', ...
    numel(res.param), sum(res.m_winding ~= res.m_bubble), sum(res.m_hill ~= res.m_bubble), ...
    max(max(abs(sort(res.sigma, 2, 'descend') - res.ReHill))));

% =====================================================================
% 3) Figure 1: Strutt chart, real parts, frequency
% =====================================================================
cl = lines(5);
fs = 10.5;
x  = res.param;

hf = figure('Position', [10 10 600 700]);
h(1) = subplot(3, 1, 1);
if ~isempty(stable)
    scatter(NU0(stable), NUC(stable), 5, 'filled');
end
title('Strutt Chart for $\ddot{\phi} + 2D \dot{\phi} + (\nu^2_0 + \nu^2_C \cos(\psi))\phi = 0$', ...
    'Interpreter', 'latex', 'FontSize', fs+2);
ylabel('Parameter $\nu_C^2$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
grid on;

h(2) = subplot(3, 1, 2);
sig = sort(res.sigma, 2, 'descend');
plot(x, sig(:, 1), 'LineWidth', 1.5, 'Color', cl(1, :), 'DisplayName', '$\sigma_1$'); hold on;
plot(x, sig(:, 2), 'LineWidth', 1.5, 'Color', cl(2, :), 'DisplayName', '$\sigma_2$');
plot(x, res.ReHill(:, 1), 'k:', 'LineWidth', 1.2, 'DisplayName', 'Hill');
plot(x, res.ReHill(:, 2), 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot([x(1) x(end)], [0 0], 'k--', 'HandleVisibility', 'off');
title('Real Part (Damping) $\sigma = Re(s) = \frac{1}{T}\ln(|\mu|)$', 'Interpreter', 'latex', 'FontSize', fs+2);
ylabel('Re($s_R$) = $\sigma$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
grid on; legend('Location', 'NorthEast', 'Interpreter', 'latex');

h(3) = subplot(3, 1, 3);
plot(x, res.omega_winding, 'LineWidth', 1.4, 'Color', cl(1, :), 'DisplayName', '$\omega$ rotation number'); hold on;
plot(x, res.omega_hill, '-.', 'LineWidth', 1.1, 'Color', cl(5, :), 'DisplayName', '$\omega$ Hill matrix');
plot(x, sqrt(x), 'k--', 'LineWidth', 1.0, 'DisplayName', '$\sqrt{\nu_0^2}$');
title('Imaginary Part (Frequency) $\omega = Im(s) = \frac{1}{T} (\arg(\mu) + 2\pi m)$', ...
    'Interpreter', 'latex', 'FontSize', fs+2);
ylabel('Im($s_R$) = $\omega$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
xlabel('Parameter $\nu_0^2$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
grid on; legend('Location', 'SouthEast', 'Interpreter', 'latex');

linkaxes(h, 'x');
for k = 1:numel(h)
    set(h(k), 'TickLabelInterpreter', 'latex', 'FontSize', fs);
end
print(hf, fullfile(fDir, [baseName, '_Exponents']), '-dpng', '-r300');

% =====================================================================
% 4) Figure 2: addition factor
% =====================================================================
hf2 = figure;
plot(x, res.m_bubble,  '-',  'LineWidth', 1.6); hold on;
plot(x, res.m_winding, 'k:', 'LineWidth', 1.3);
plot(x, res.m_hill,    '-.', 'LineWidth', 1.1, 'Color', cl(5, :));
grid on;
ylabel('addition factor $m$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
xlabel('Parameter $\nu_0^2$ $[-]$', 'Interpreter', 'latex', 'FontSize', fs+2);
legend('classical construction (bubble counting)', 'rotation number', 'Hill matrix', ...
    'Interpreter', 'latex', 'FontSize', fs+2, 'Location', 'southeast');
print(hf2, fullfile(fDir, [baseName, '_AdditionFactor']), '-dpng', '-r300');