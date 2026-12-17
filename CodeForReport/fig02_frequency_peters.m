function hFig = fig02_frequency_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, w_values, loadMat, printSVG)
% FIG02_FREQUENCY_PETERS Floquet frequency branches of the Mathieu equation
% x'' + (w^2 + eps*sin(Omega*t)) x = 0 over eps, following Peters' convention
% (Figure 2 appearance). The branches are separated by the integer multiple m.
%
%   fig02_frequency_peters
%   fig02_frequency_peters(figNo)
%   fig02_frequency_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, w_values, loadMat, printSVG)
%   hFig = fig02_frequency_peters(...)
%
%   All inputs are optional; [] keeps the default.
%   figNo      : figure number; with several w the figures are figNo, figNo+1, ...   (default 1)
%   fDirOutStr : subfolder name for plots (in figureFolder) and data (in dataFolder),
%                created if needed                                  (default 'figureFolderPeters_SVG')
%   K          : 'ColoredLines' or 'BlackLines'                    (default 'ColoredLines')
%   titleOff   : 1 no title and legend, 0 with title and legend    (default 1)
%   fs         : font size for axes and labels                     (default 16)
%   fs1        : font size for the branch labels [+m], [-m]        (default 14)
%   line_style : line style of the branches                        (default '-')
%   lw         : line width                                        (default 1.5)
%   mPl        : factor on the default figure height               (default 0.8)
%   w_values   : unperturbed frequencies w, one figure each        (default 0.3)
%   loadMat    : 1 load the results if the .mat file exists, 0 always recompute (default 1)
%   printSVG   : 1 also save the figure as .svg (default 0: .png and .eps only)
%
%   hFig       : figure handles, one per w
%
%   The monodromy matrix and the characteristic exponents are computed by
%   FloquetSystem (same folder). Per w, the branches are saved as .csv and
%   .mat (Peters_Mathieu_ODE_w_<w>) in dataFolder/<fDirOutStr> and the figure
%   as .png and .eps (and .svg) (PetersFrequency<K>_w<w>) in figureFolder/<fDirOutStr>.
%
%   Based on: D. A. Peters, S. M. Lieb, L. A. Ahaus, "Interpretation of Floquet
%   Eigenvalues and Eigenvectors for Periodic Systems", JAHS 56, 032001 (2011).

% --- Optional inputs ---
if nargin < 1  || isempty(figNo),      figNo      = 1;                                             end
if nargin < 2  || isempty(fDirOutStr), fDirOutStr = 'figureFolderPeters_SVG'; end
if nargin < 3  || isempty(K),          K          = 'ColoredLines';                                end
if nargin < 4  || isempty(titleOff),   titleOff   = 1;                                             end
if nargin < 5  || isempty(fs),         fs         = 16;                                            end
if nargin < 6  || isempty(fs1),        fs1        = 14;                                            end
if nargin < 7  || isempty(line_style), line_style = '-';                                           end
if nargin < 8  || isempty(lw),         lw         = 1.5;                                           end
if nargin < 9  || isempty(mPl),        mPl        = 0.8;                                           end
if nargin < 10 || isempty(w_values),   w_values   = 0.3;                                           end
if nargin < 11 || isempty(loadMat),    loadMat    = 1;                                             end
if nargin < 12 || isempty(printSVG),   printSVG   = 0;                                             end

% --- Setup for figure and data saving ---
fDirOut = fullfile('figureFolder', fDirOutStr);
if ~isfolder(fDirOut), mkdir(fDirOut); end   % mkdir also creates missing parent folders
dDir = fullfile('dataFolder', fDirOutStr);
if ~isfolder(dDir), mkdir(dDir); end

useK = strcmp(K, 'BlackLines');

if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517];              % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition');
end

color_map = lines;
color_map = [0*ones(1,3); color_map(1:7,:); 0.5*ones(1,3)];

% -----------------------------------------------------------------------
% --- Parameters ---
% -----------------------------------------------------------------------
Omega   = 1;                                     % Fundamental frequency (rad/s)
m_range = (-4:4);                                % Integer multiple range
optsFloquet = struct('dense', false);            % monodromy matrix only

hFig = gobjects(1, numel(w_values));

for iw = 1:numel(w_values)
    w = w_values(iw);

    % --- Basis frequency omega0 (Peters' convention, unperturbed) ---
    omega0 = mod(w, Omega);
    if omega0 > Omega/2
        omega0 = Omega - omega0;
    end

    dataFileName = strrep(sprintf('Peters_Mathieu_ODE_w_%1.1f', w), '.', 'p');

    % Range of epsilon (x-axis limit)
    if abs(w - 0.3) < 0.001
        eps_end = 5;   eps_no = 1000;           % high resolution for w = 0.3
    else
        eps_end = 3.5; eps_no = 150;            % w = 0.5, 0.7 and others
    end
    eps_vals = linspace(0, eps_end, eps_no)';

    % -------------------------------------------------------------------
    % --- Load existing results or compute them ---
    % -------------------------------------------------------------------
    matFile  = fullfile(dDir, [dataFileName, '.mat']);
    haveData = false;
    if loadMat && isfile(matFile)
        L = load(matFile, 'dataTable');
        haveData = isfield(L, 'dataTable') && height(L.dataTable) == eps_no ...
            && max(abs(L.dataTable.Epsilon - eps_vals)) < 1e-12;
        if ~haveData
            fprintf('%s does not match the current eps grid, recomputing.\n', matFile);
        end
    end

    if haveData
        dataTable = L.dataTable;
        fprintf('Loaded results from %s\n', matFile);
        basis_freq_r = dataTable.m_0;            % branch m = 0 is the basis frequency
    else
        % --- Floquet exponents (FloquetSystem) ---
        % Basis frequency per eps: principal value of Im(eta)/Omega of the
        % exponent with the largest imaginary part (Eqs. 7-10 in Peters et al.)
        basis_freq_r = zeros(eps_no, 1);
        for k = 1:eps_no
            S = FloquetSystem.mathieuUndamped(w, eps_vals(k), Omega, optsFloquet);
            s = S.exponents();                   % sorted by descending Im(eta)
            basis_freq_r(k) = imag(s(1)) / Omega;
        end
    end

    % Branches: m >= 0: m*Omega + omega_r,  m < 0: |m|*Omega - omega_r
    branches = zeros(eps_no, numel(m_range));
    names    = cell(1, numel(m_range));
    for i = 1:numel(m_range)
        m = m_range(i);
        if m >= 0
            branches(:, i) = m*Omega + basis_freq_r;
            names{i} = ['m_', num2str(m)];
        else
            branches(:, i) = abs(m)*Omega - basis_freq_r;
            names{i} = ['m_neg_', num2str(abs(m))];
        end
    end

    % --- Save .csv and .mat files (only after a new computation) ---
    if ~haveData
        dataTable = array2table([eps_vals, branches], 'VariableNames', [{'Epsilon'}, names]);
        writetable(dataTable, fullfile(dDir, [dataFileName, '.csv']));
        save(matFile, 'dataTable');
    end

    % -------------------------------------------------------------------
    % --- Plotting ---
    % -------------------------------------------------------------------
    hFig(iw) = figure(figNo + iw - 1); clf(hFig(iw));
    hFig(iw).Position = [pos0(1:2), pos0(3), pos0(4)*mPl];
    hold on;

    ode_str = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str   = num2str(w, '%1.1f');
    if titleOff == 0
        title(['Frequency: ', ode_str, ', $w = ', w_str, '$, $\Omega = 1$\,rad/s'], ...
            'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Amplification factor $\epsilon$', 'FontSize', fs, 'Interpreter', 'latex');
    ylabel('Frequency $\omega_m/\Omega$', 'FontSize', fs, 'Interpreter', 'latex');

    for i = 1:numel(m_range)
        m = m_range(i);
        if m >= 0
            freq_normalized = omega0/Omega + m;
        else
            freq_normalized = abs(m) - omega0/Omega;
        end
        freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, freq_normalized);
        if useK
            col = 'k';
        else
            col = color_map(i, :);
        end
        plot(eps_vals, branches(:, i), line_style, 'Color', col, 'MarkerSize', 8, ...
            'DisplayName', freq_str, 'LineWidth', lw);
    end
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    if ~useK && ~titleOff
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', fs);
    end

    % --- Branch label annotations ---
    negY = 0.1;
    text(0.02, 0.08 + 0.05, '[+0]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 0.55 - 0.05, '[-1]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 1.08 + 0.05, '[+1]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 1.55 - 0.05, '[-2]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 2.08 + 0.05, '[+2]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 2.55 - 0.05, '[-3]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 3.08 + 0.05, '[+3]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(0.02, 3.55 - 0.05, '[-4]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(1.2, 0.35 - negY, '[-1/+0]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(1.2, 1.35 - negY, '[-2/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(1.2, 2.35 - negY, '[-3/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
    text(1.2, 3.35 - negY, '[-4/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
    if abs(w - 0.3) < 0.001
        xLab = 4.0;
    elseif abs(w - 0.7) < 0.001
        xLab = 3.0;
    else
        xLab = [];
    end
    if ~isempty(xLab)
        text(xLab, 0.20, '[+0]',    'FontSize', fs1, 'Interpreter', 'latex');
        text(xLab, 1.20, '[-1/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(xLab, 2.20, '[-2/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(xLab, 3.20, '[-3/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(xLab, 4.20, '[-4/+4]', 'FontSize', fs1, 'Interpreter', 'latex');
    end
    set(gca, 'Ylim', [-0.01, max(m_range) + 0.501]);

    % --- Save figure ---
    figName = strrep(sprintf('PetersFrequency%s_w%1.1f', K, w), '.', 'dot');
    print(hFig(iw), fullfile(fDirOut, [figName, '.png']), '-dpng');
    print(hFig(iw), fullfile(fDirOut, [figName, '.eps']), '-depsc');
    if printSVG
        print(hFig(iw), fullfile(fDirOut, [figName, '.svg']), '-dsvg');
    end
end

if nargout == 0
    clear hFig
end
end