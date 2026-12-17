function hFig = fig03_harmonic_participation_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, w_values, loadMat, printSVG)
% FIG03_HARMONIC_PARTICIPATION_PETERS Normalised harmonic (modal) participation
% of the Mathieu equation x'' + (w^2 + eps*sin(Omega*t)) x = 0 over eps,
% following Peters' convention (Figure 3 appearance).
%
%   fig03_harmonic_participation_peters
%   fig03_harmonic_participation_peters(figNo)
%   fig03_harmonic_participation_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, w_values, loadMat, printSVG)
%   hFig = fig03_harmonic_participation_peters(...)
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
%   The monodromy matrix, the characteristic exponents and the periodic part
%   of the mode with the largest imaginary part are computed by FloquetSystem
%   (same folder); its FFT gives the participation phi_m = |c_m| / sum |c_m|
%   over m = -3..3. Per w, the participation is saved as .csv and .mat
%   (Peters_HarmonicParticipation_w_<w>) in dataFolder/<fDirOutStr> and the
%   figure as .png and .eps (and .svg) (PetersHarmonicparticipatio<K>_w<w>)
%   in figureFolder/<fDirOutStr>.
%
%   Based on: D. A. Peters, S. M. Lieb, L. A. Ahaus, "Interpretation of Floquet
%   Eigenvalues and Eigenvectors for Periodic Systems", JAHS 56, 032001 (2011).

% --- Optional inputs ---
if nargin < 1  || isempty(figNo),      figNo      = 1;                                             end
if nargin < 2  || isempty(fDirOutStr), fDirOutStr = 'figureFolderPeters_SVG';                      end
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

% -----------------------------------------------------------------------
% --- Parameters ---
% -----------------------------------------------------------------------
Omega   = 1;                                     % Fundamental frequency (rad/s)
m_range = (-3:3);                                % Harmonic branches
colors  = lines(length(m_range));
N_FFT   = 4092;                                  % samples of the periodic part over one period
N_eps   = 400;                                   % number of eps values
optsFloquet = struct('nT', N_FFT + 1);           % grid incl. both ends -> N_FFT samples on [0, T)
jump_threshold = 0.2;                            % break curves at jumps larger than this

hFig = gobjects(1, numel(w_values));

for iw = 1:numel(w_values)
    w = w_values(iw);

    % --- Basis frequency omega0 (Peters' convention, unperturbed, Eq. 10) ---
    omega0 = mod(w, Omega);
    if omega0 > Omega/2
        omega0 = Omega - omega0;
    end

    dataFileName = strrep(sprintf('Peters_HarmonicParticipation_w_%1.1f', w), '.', 'p');

    % Range of epsilon (x-axis limit)
    if abs(w - 0.7) < 1e-6
        eps_end = 3.5;
    else
        eps_end = 5.0;
    end
    eps_vals = linspace(0, eps_end, N_eps)';

    % Column names of the data table
    names = cell(1, numel(m_range));
    for i = 1:numel(m_range)
        m = m_range(i);
        if m < 0
            names{i} = ['m_neg_', num2str(abs(m))];
        else
            names{i} = ['m_pos_', num2str(m)];
        end
    end

    % -------------------------------------------------------------------
    % --- Load existing results or compute them ---
    % -------------------------------------------------------------------
    matFile  = fullfile(dDir, [dataFileName, '.mat']);
    haveData = false;
    if loadMat && isfile(matFile)
        L = load(matFile, 'dataTable');
        haveData = isfield(L, 'dataTable') && height(L.dataTable) == N_eps ...
            && max(abs(L.dataTable.Epsilon - eps_vals)) < 1e-12;
        if ~haveData
            fprintf('%s does not match the current eps grid, recomputing.\n', matFile);
        end
    end

    if haveData
        dataTable = L.dataTable;
        fprintf('Loaded results from %s\n', matFile);
        participation_matrix = dataTable{:, names};
    else
        % --- Participation per eps (FloquetSystem) ---
        % Periodic part A(t) = Phi(t) v exp(-eta t) of the mode with the
        % largest Im(eta) (Eq. 11), FFT and normalisation over m_range (Eq. 17b)
        participation_matrix = zeros(N_eps, numel(m_range));
        for k = 1:N_eps
            S = FloquetSystem.mathieuUndamped(w, eps_vals(k), Omega, optsFloquet);
            participation_matrix(k, :) = S.participation(m_range, 1, 1);
        end

        % --- Save .csv and .mat files ---
        dataTable = array2table([eps_vals, participation_matrix], 'VariableNames', [{'Epsilon'}, names]);
        writetable(dataTable, fullfile(dDir, [dataFileName, '.csv']));
        save(matFile, 'dataTable');
    end

    % -------------------------------------------------------------------
    % --- Plotting ---
    % -------------------------------------------------------------------
    hFig(iw) = figure(figNo + iw - 1); clf(hFig(iw));
    set(hFig(iw), 'Color', 'w', 'Units', 'pixels');
    hFig(iw).Position = [pos0(1:2), pos0(3), pos0(4)*mPl];
    hold on;

    ode_str = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str   = num2str(w, '%1.1f');
    if titleOff == 0
        title(['Harmonic participation: ', ode_str, ', $w = ', w_str, '$, $\Omega = 1$\,rad/s'], ...
            'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Amplification factor $\epsilon$', 'FontSize', fs, 'Interpreter', 'latex');
    ylabel('Modal participation $\phi_m$', 'FontSize', fs, 'Interpreter', 'latex');

    for i = 1:numel(m_range)
        m = m_range(i);
        phi_for_m = participation_matrix(:, i);

        % Insert NaN to break the curve where the participation jumps (w = 0.5)
        [eps_nan, phi_nan] = insertNanAtJumps(eps_vals, phi_for_m, jump_threshold);

        if m >= 0
            freq_normalized = omega0/Omega + m;
        else
            freq_normalized = abs(m) - omega0/Omega;
        end
        freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, freq_normalized);
        if useK
            col = 'k';
        else
            col = colors(i, :);
        end
        plot(eps_nan, phi_nan, line_style, 'Color', col, 'LineWidth', lw, 'DisplayName', freq_str);
    end
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    axis([0 eps_end 0 1.0]);
    set(gca, 'YTick', 0:0.2:1);
    if ~useK && ~titleOff
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', fs);
    end

    % --- Branch label annotations ---
    lab = {'Interpreter', 'latex', 'FontSize', fs1, 'FontWeight', 'bold'};
    if abs(w - 0.3) < 1e-6
        text(0.25, 0.8,  '[+0]',    lab{:});
        text(0.35, 0.3,  '[-1]',    lab{:});
        text(1.3,  0.45, '[-1/+0]', lab{:});
        text(1.3,  0.15, '[-2/+1]', lab{:});
        text(1.7,  0.07, '[-3/+2]', lab{:});
        text(4.5,  0.18, '[-1/+1]', lab{:});
        text(4.5,  0.30, '[+0]',    lab{:});
        text(4.0,  0.07, '[-3/+3]', lab{:});
        text(4.0,  0.15, '[-2/+2]', lab{:});
    elseif abs(w - 0.7) < 1e-6
        text(0.25, 0.8,  '[-1]',    lab{:});
        text(0.50, 0.3,  '[+0]',    lab{:});
        text(1.3,  0.45, '[-1/+0]', lab{:});
        text(1.3,  0.20, '[-2/+1]', lab{:});
        text(1.7,  0.07, '[-3/+2]', lab{:});
        text(2.9,  0.3,  '[-1/+1]', lab{:});
        text(2.7,  0.23, '[+0]',    lab{:});
        text(3.0,  0.07, '[-3/+3]', lab{:});
        text(3.0,  0.15, '[-2/+2]', lab{:});
    end
    hold off;

    % --- Save figure ---
    figName = strrep(sprintf('PetersHarmonicparticipatio%s_w%2.1f', K, w), '.', 'dot');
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

% -------------------------------------------------------------------------
function [x_out, y_out] = insertNanAtJumps(x, y, threshold)
% Insert NaN between samples where |diff(y)| > threshold (breaks plot lines)
x_out = x(:);
y_out = y(:);
jumps = find(abs(diff(y_out)) > threshold);
for jj = flip(jumps')
    x_out = [x_out(1:jj); NaN; x_out(jj+1:end)];
    y_out = [y_out(1:jj); NaN; y_out(jj+1:end)];
end
end