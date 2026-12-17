function hFig = fig06_compare_char_exp_mathieu_damped(figNo, fDirOutStr, titleOff, useLatex, fs, D, loadMat, printSVG)
% FIG06_COMPARE_CHAR_EXP_MATHIEU_DAMPED Characteristic exponents of the damped
% Mathieu equation x'' + 2D x' + (nu0^2 + nuc^2 cos(t)) x = 0 with nu0^2 = nuc^2 = nu,
% comparing Peters' composite frequency (modal participation) with the
% classical construction (bubble counting, "Arnold").
%
%   fig06_compare_char_exp_mathieu_damped
%   fig06_compare_char_exp_mathieu_damped(figNo)
%   fig06_compare_char_exp_mathieu_damped(figNo, fDirOutStr, titleOff, useLatex, fs, D, loadMat, printSVG)
%   hFig = fig06_compare_char_exp_mathieu_damped(...)
%
%   Creates four figures:
%     figNo     (Fig. 6)  : Im/Re of the exponent (Peters vs. Arnold), difference,
%                           frequency branches, modal participation
%     figNo + 1 (Fig. 7a) : real vs. imaginary part, Peters' method
%     figNo + 2 (Fig. 7b) : real vs. imaginary part, Arnold's method
%     figNo + 3 (Fig. 8)  : branch tracking and addition factor m
%
%   All inputs are optional; [] keeps the default.
%   figNo      : number of the first figure                                 (default 1)
%   fDirOutStr : subfolder name for plots (in figureFolder) and data (in dataFolder),
%                created if needed                             (default 'figureFolderPeters_SVG')
%   titleOff   : 1 no titles and no legends outside the axes, 0 with both (default 1)
%   useLatex   : 1 LaTeX interpreter, 0 TeX interpreter                     (default 1)
%   fs         : font size                                                  (default 16)
%   D          : damping                                                    (default 0.15)
%   loadMat    : 1 load the results if the .mat file exists, 0 always recompute (default 1)
%   printSVG   : 1 also save the figures as .svg (default 0: .png and .eps only)
%
%   hFig       : the four figure handles
%
%   Exponents, bubble flag, addition factor by bubble counting and modal
%   participation come from floquetSweep / FloquetSystem.mathieuDamped (same
%   folder). The results are saved as .csv and .mat
%   (compare_char_exp_freq_participation_D<D>) in dataFolder/<fDirOutStr>, the
%   figures as .png and .eps (and .svg) in figureFolder/<fDirOutStr>.
%   Figure 8 uses findpeaks (Signal Processing Toolbox).

% --- Optional inputs ---
if nargin < 1 || isempty(figNo),      figNo      = 1;                        end
if nargin < 2 || isempty(fDirOutStr), fDirOutStr = 'figureFolderPeters_SVG'; end
if nargin < 3 || isempty(titleOff),   titleOff   = 1;                        end
if nargin < 4 || isempty(useLatex),   useLatex   = 1;                        end
if nargin < 5 || isempty(fs),         fs         = 16;                       end
if nargin < 6 || isempty(D),          D          = 0.15;                     end
if nargin < 7 || isempty(loadMat),    loadMat    = 1;                        end
if nargin < 8 || isempty(printSVG),   printSVG   = 0;                        end

% --- Setup for figure and data saving ---
fDirOut = fullfile('figureFolder', fDirOutStr);
if ~isfolder(fDirOut), mkdir(fDirOut); end   % mkdir also creates missing parent folders
dDir = fullfile('dataFolder', fDirOutStr);
if ~isfolder(dDir), mkdir(dDir); end

if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517];              % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition');
end

if useLatex, interp = 'latex'; else, interp = 'tex'; end
L = @(latexStr, texStr) pick(useLatex, latexStr, texStr);   % label in LaTeX or TeX

cl = lines(7);
cl = [cl; 0 0 0; 0.5 0.5 0.5];                   % 7 line colors, black and grey
lsCell = {'-', '--', '-.', ':', '--'};

% -----------------------------------------------------------------------
% --- Parameters ---
% -----------------------------------------------------------------------
Omega   = 1;
nu_vals = linspace(0, 9, 500)';
m_range = -4:4;
N_FFT   = 2048;
optsFloquet = struct('nT', N_FFT + 1);           % grid incl. both ends -> N_FFT samples on [0, T)

dStr = strrep(num2str(D), '.', 'p');
dataFileName = sprintf('compare_char_exp_freq_participation_D%s', dStr);

% Column names of the data table
mStr = cell(1, numel(m_range));
for i = 1:numel(m_range)
    if m_range(i) < 0
        mStr{i} = sprintf('m_neg_%d', abs(m_range(i)));
    else
        mStr{i} = sprintf('m_pos_%d', m_range(i));
    end
end
namesFreq = strcat('freq_branch_', mStr);
namesPhi  = strcat('harm_part_', mStr);

% -----------------------------------------------------------------------
% --- Load existing results or compute them ---
% -----------------------------------------------------------------------
matFile  = fullfile(dDir, [dataFileName, '.mat']);
haveData = false;
if loadMat && isfile(matFile)
    Ld = load(matFile, 'dataTable', 'D');
    haveData = isfield(Ld, 'dataTable') && isfield(Ld, 'D') && Ld.D == D ...
        && height(Ld.dataTable) == numel(nu_vals) ...
        && max(abs(Ld.dataTable.nu_vals - nu_vals)) < 1e-12;
    if ~haveData
        fprintf('%s does not match D or the nu grid, recomputing.\n', matFile);
    end
end

if haveData
    dataTable = Ld.dataTable;
    fprintf('Loaded results from %s\n', matFile);
else
    res = floquetSweep(@(nu) FloquetSystem.mathieuDamped(nu, nu, D, Omega, optsFloquet), ...
        nu_vals, {'participation'}, 'nRange', m_range);

    % Imaginary part after the classical construction ("Arnold")
    frequency_imag = zeros(numel(nu_vals), 1);
    buffer.Pos = 0; buffer.Neg = 0;
    for k = 1:numel(nu_vals)
        Eig.Imag = res.omegaPrincipal(k, :).';
        [Eig, buffer] = correctImagValues(Eig, buffer);
        frequency_imag(k) = mod(Eig.ImagCorrected, 0.5);
    end
    omega_arnold = frequency_imag + res.m_bubble;

    % Peters: branch frequencies |m Omega + omega_1| and composite frequency
    branch_freqs_all = abs(m_range * Omega + res.omegaPrincipal(:, 1));
    composite_freq   = sum(branch_freqs_all .* res.phi, 2);

    dataTable = array2table([nu_vals, res.sigma(:, 1), res.sigma(:, 2), omega_arnold, ...
        composite_freq, composite_freq - omega_arnold, res.m_bubble, branch_freqs_all, res.phi], ...
        'VariableNames', [{'nu_vals', 'char_exp_real1', 'char_exp_real2', 'char_exp_imag1_arnold', ...
        'char_exp_imag1_peters', 'diff_peters_arnold', 'm_bubble'}, namesFreq, namesPhi]);
    writetable(dataTable, fullfile(dDir, [dataFileName, '.csv']));
    save(matFile, 'dataTable', 'D');
end

real_all           = [dataTable.char_exp_real1, dataTable.char_exp_real2];
omega_arnold       = dataTable.char_exp_imag1_arnold;
composite_freq     = dataTable.char_exp_imag1_peters;
m_bubble           = dataTable.m_bubble;
branch_freqs_all   = dataTable{:, namesFreq};
participation_data = dataTable{:, namesPhi};

legM = arrayfun(@(m) sprintf(L('$m = %+d$', 'm = %+d'), m), m_range, 'UniformOutput', false);
xlab = L('Amplification factor $\nu_c^2$', 'Amplification factor \nu_c^2');
eqStr = L(sprintf('$\\ddot{x} + 2D\\dot{x} + (\\nu_0^2 + \\nu_c^2 \\cos t)\\,x = 0$, $D = %.2f$, $\\nu_0 = \\nu_c$', D), ...
          sprintf('x''''(t) + 2Dx''(t) + (\\nu_0^2 + \\nu_c^2 cos t) x(t) = 0, D = %.2f, \\nu_0 = \\nu_c', D));

hFig = gobjects(1, 4);

% =======================================================================
% Fig. 6: Peters vs. Arnold, difference, frequency branches, participation
% =======================================================================
hFig(1) = figure(figNo); clf(hFig(1));
set(hFig(1), 'Color', 'w', 'Name', 'Characteristic exponent: Peters vs Arnold');
hFig(1).Position = [pos0(1:2), pos0(3), 1.5*pos0(4)];
tiledlayout(4, 1, 'TileSpacing', 'tight');

% Tile 1: characteristic exponent, imaginary part (Peters, Arnold) and real part
nexttile;
yyaxis left
hP = plot(nu_vals, composite_freq, '-.', 'LineWidth', 1.3, 'Color', cl(1,:), ...
    'DisplayName', L('$\omega$ (Peters)', '\omega (Peters)'));
hold on;
hA = plot(nu_vals, omega_arnold, '-', 'LineWidth', 1.3, 'Color', 'k', ...
    'DisplayName', L('$\omega$ (Arnold)', '\omega (Arnold)'));
ylabel('Char. exp.');
set(gca, 'YColor', 'k');
yyaxis right
hS = plot(nu_vals, real_all(:, 1), '-.', 'LineWidth', 1.3, 'Color', cl(2,:), ...
    'DisplayName', L('$\sigma$ (Arnold \& Peters)', '\sigma (Arnold & Peters)'));
ylabel(L('$\sigma$', '\sigma'));
set(gca, 'YColor', cl(2,:));
if ~titleOff
    title({eqStr, L('Real and imaginary part of the characteristic exponent $s_R$', ...
                    'Real and imaginary part of the characteristic exponent s_R')});
end
legend([hP, hA, hS], 'Location', 'best', 'NumColumns', 2);   % column 1: omega, column 2: sigma
grid on;

% Tile 2: difference Peters - Arnold
nexttile;
plot(nu_vals, composite_freq - omega_arnold, 'Color', cl(1,:), 'LineWidth', 1.3, ...
    'DisplayName', L('Peters $-$ Arnold', 'Peters - Arnold'));
ylabel(L('Diff. $\Delta\omega$', 'Diff. \Delta\omega'));
if ~titleOff
    title('Difference of the imaginary part of the characteristic exponent');
end
legend('Location', 'best');
grid on;

% Tile 3: frequency branches
nexttile;
for i = 1:numel(m_range)
    plot(nu_vals, branch_freqs_all(:, i), 'LineWidth', 1.3, 'Color', cl(mod(i-1, size(cl,1)) + 1, :), ...
        'LineStyle', lsCell{mod(i-1, numel(lsCell)) + 1});
    hold on;
end
ylabel(L('Freq. $\omega_m/\Omega$', 'Freq. \omega_m/\Omega'));
if ~titleOff
    title('Individual frequency branches');
    legend(legM, 'Location', 'northeastoutside');
end
grid on;

% Tile 4: modal participation
nexttile;
for i = 1:numel(m_range)
    plot(nu_vals, participation_data(:, i), 'LineWidth', 1, 'Color', cl(mod(i-1, size(cl,1)) + 1, :), ...
        'LineStyle', lsCell{mod(i-1, numel(lsCell)) + 1});
    hold on;
end
xlabel(xlab);
ylabel(L('Modal part. $\phi_m$', 'Modal part. \phi_m'));
if ~titleOff
    title('Modal participation');
    legend(legM, 'Location', 'northeastoutside');
end
grid on;

finishFigure(hFig(1), fs, interp);
saveFigure(hFig(1), fDirOut, sprintf('compare_char_exp_freq_participation_D%s', dStr), printSVG);

% =======================================================================
% Fig. 7a/7b: real vs. imaginary part, Peters' and Arnold's method
% =======================================================================
omegaPlot = {composite_freq, omega_arnold};
nameStr   = {'Peters', 'Arnold'};
titleStr  = {'Peters'' method', 'Arnold''s method'};
for j = 1:2
    hFig(1+j) = figure(figNo + j); clf(hFig(1+j));
    set(hFig(1+j), 'Color', 'w', 'Name', ['Characteristic exponent, ', titleStr{j}]);
    hFig(1+j).Position = [pos0(1:2), pos0(3), 1.15*pos0(4)];

    scatter(real_all(:, 2), omegaPlot{j}, 40, nu_vals, 'o', ...
        'DisplayName', L('$\sigma_1 + i|\omega_1|$', '\sigma_1 + i|\omega_1|'));
    hold on;
    scatter(real_all(:, 1), omegaPlot{j}, 40, nu_vals, '*', ...
        'DisplayName', L('$\sigma_2 + i|\omega_2|$', '\sigma_2 + i|\omega_2|'));
    grid on;
    xlabel(L('Real part of the characteristic exponent $\sigma$', 'Real part of the characteristic exponent \sigma'));
    ylabel(L('Imaginary part of the characteristic exponent $\omega$', 'Imaginary part of the characteristic exponent \omega'));
    if ~titleOff
        title(['Real vs. imaginary part of the characteristic exponents (', titleStr{j}, ')']);
    end
    cb = colorbar;
    cb.Label.String = xlab;
    cb.Label.Interpreter  = interp;              % colorbar label and ticks are not found by findall
    cb.Label.FontSize     = fs;
    cb.TickLabelInterpreter = interp;
    cb.FontSize = fs;
    legend('Location', 'southoutside', 'Orientation', 'horizontal');
    legend boxoff

    finishFigure(hFig(1+j), fs, interp);
    saveFigure(hFig(1+j), fDirOut, ['real_vs_imaginary_exponents_Mathieu_', nameStr{j}], printSVG);
end

% =======================================================================
% Fig. 8: branch tracking and addition factor m
% =======================================================================
peak_prominence = 0.01;

% Two dominant participations per nu
sortedM     = sort(participation_data, 2, 'descend');
sortedIndex = sortedM(:, 1:2);

% Branch transitions: peaks of Peters' composite frequency and of the
% change of the gap between the two dominant participations
[pksC, locsC] = findpeaks(composite_freq);
diffSorted = [0; diff(sortedIndex(:, 2) - sortedIndex(:, 1))];
[~, locsD] = findpeaks(diffSorted, 'MinPeakProminence', peak_prominence);
idx_m_change = [false; diff(m_bubble) ~= 0];

% Addition factor from the modal participation
m_modpart_raw = zeros(size(m_bubble));
if ~isempty(locsD)
    m_modpart_raw(locsD(1)) = 0.5;               % first shift from the participation
end
m_modpart_raw(locsC) = 0.5;                      % further shifts from the frequency peaks
m_modpart = cumsum(m_modpart_raw);

hFig(4) = figure(figNo + 3); clf(hFig(4));
set(hFig(4), 'Color', 'w', 'Name', 'Floquet branch tracking');
hFig(4).Position = [pos0(1:2), pos0(3), 1.6*pos0(4)];
tiledlayout(4, 1, 'TileSpacing', 'tight');

% Tile 1: frequency and peak detection
nexttile;
plot(nu_vals, composite_freq, 'Color', cl(1,:), 'DisplayName', L('$\omega$ (Peters)', '\omega (Peters)'));
hold on;
plot(nu_vals(locsC), pksC, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'Frequency peaks');
plot(nu_vals(idx_m_change), composite_freq(idx_m_change), 'ro', 'DisplayName', L('Change of $m$ (bubble)', 'Change of m (bubble)'));
ylabel(L('Frequency $\omega$', 'Frequency \omega')); grid on; axis tight;
legend('Location', 'best');
if ~titleOff
    title({eqStr, 'Floquet branch tracking'});
end

% Tile 2: modal participation
nexttile;
for i = 1:numel(m_range)
    plot(nu_vals, participation_data(:, i), 'Color', cl(mod(i-1, size(cl,1)) + 1, :), ...
        'LineStyle', lsCell{mod(i-1, numel(lsCell)) + 1});
    hold on;
end
plot(nu_vals, sortedIndex(:, 1), 'r--', 'LineWidth', 1.3);
plot(nu_vals, sortedIndex(:, 2), 'b--', 'LineWidth', 1.3);
ylabel(L('Modal part. $\phi_m$', 'Modal part. \phi_m')); grid on; axis tight;
if ~titleOff
    legend([legM, {'Largest', 'Second largest'}], 'Location', 'northeastoutside');
end

% Tile 3: participation gap and transitions
nexttile;
plot(nu_vals, sortedIndex(:, 1), 'r--', 'DisplayName', 'Largest');
hold on;
plot(nu_vals, sortedIndex(:, 2), 'b--', 'DisplayName', 'Second largest');
plot(nu_vals, diffSorted, 'k', 'DisplayName', L('Change of gap $\Delta$', 'Change of gap \Delta'));
plot(nu_vals(locsD), diffSorted(locsD), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', L('Peaks of $\Delta$', 'Peaks of \Delta'));
ylabel(L('Max. $\phi_m$', 'Max. \phi_m')); grid on; axis tight;
legend('Location', 'best', 'NumColumns', 2);

% Tile 4: addition factor
nexttile;
plot(nu_vals, m_bubble, 'Color', cl(1,:), 'LineWidth', 1.3, 'DisplayName', L('$m$ (bubble counting)', 'm (bubble counting)'));
hold on;
plot(nu_vals, m_modpart, '--', 'Color', cl(2,:), 'LineWidth', 1.3, 'DisplayName', L('$m$ (Peters)', 'm (Peters)'));
ylabel(L('Add. factor $m$', 'Add. factor m')); grid on; axis tight;
xlabel(xlab);
legend('Location', 'best');

finishFigure(hFig(4), fs, interp);
saveFigure(hFig(4), fDirOut, sprintf('winding_Mathieu_Arnold_D%s', dStr), printSVG);

if nargout == 0
    clear hFig
end
end

% -------------------------------------------------------------------------
function s = pick(useLatex, latexStr, texStr)
% Label in LaTeX or TeX syntax
if useLatex, s = latexStr; else, s = texStr; end
end

% -------------------------------------------------------------------------
function finishFigure(hF, fs, interp)
% Font size and interpreter for all texts, legends, colorbars and tick labels
set(findall(hF, '-property', 'FontSize'), 'FontSize', fs);
set(findall(hF, '-property', 'Interpreter'), 'Interpreter', interp);
set(findall(hF, '-property', 'TickLabelInterpreter'), 'TickLabelInterpreter', interp);
end

% -------------------------------------------------------------------------
function saveFigure(hF, fDirOut, figName, printSVG)
print(hF, fullfile(fDirOut, [figName, '.png']), '-dpng');
print(hF, fullfile(fDirOut, [figName, '.eps']), '-depsc');
if printSVG
    print(hF, fullfile(fDirOut, [figName, '.svg']), '-dsvg');
end
end

% -------------------------------------------------------------------------
function [Eig, buffer] = correctImagValues(Eig, buffer)
% CORRECTIMAGVALUES Corrects the imaginary parts for a continuous course.
% Inputs
% - Eig   : struct with Eig.Imag, the two imaginary parts of the exponent pair
% - buffer: struct with the last maximum (Pos) and minimum (Neg)
% Outputs
% - Eig   : struct with the corrected imaginary parts added
% - buffer: struct overwritten with the new maximum and minimum
if nargin ~= 2
    error('Two inputs are expected: the current imaginary parts and the buffer with the last values');
end
if max(size(Eig.Imag)) ~= 2 || min(size(Eig.Imag)) ~= 1
    error('The imaginary parts of one eigenvalue pair are expected');
end
Eig.ImagSort = sort(Eig.Imag);
tmp    = Eig.ImagSort(2);
tmpNeg = Eig.ImagSort(1);
if ~isfield(buffer, 'Pos'), buffer.Pos = 0; end
if ~isfield(buffer, 'Neg'), buffer.Neg = 0; end

if buffer.Pos <= tmp || (abs(tmp) < 1e-5)       % take the value
    Eig.ImagCorrected    = tmp;                  % increasing positive value
    Eig.ImagCorrectedNeg = tmpNeg;               % decreasing negative value
    buffer.Pos = 0;
    buffer.Neg = 0;
else                                             % corrected value for a continuous course
    Eig.ImagCorrected    = 2*buffer.Pos + tmpNeg;
    Eig.ImagCorrectedNeg = 2*buffer.Neg + tmp;
end
buffer.Pos = max(tmp, buffer.Pos);
buffer.Neg = min(tmpNeg, buffer.Neg);
end