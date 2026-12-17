function hFig = fig05_rotorblade_harmonic_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, gamma_values, loadMat, printSVG)
% FIG05_ROTORBLADE_HARMONIC_PETERS Normalised harmonic (modal) participation of
% the rotor-blade flapping equation beta'' + C(t) beta' + K(t) beta = 0 over the
% advance ratio mu, following Peters' convention, with Peters' full coefficients
%   C = gamma/8 (1 + 4mu/3 sin t),  K = p^2 + gamma/8 (4mu/3 cos t + mu^2 sin 2t),  p = 1.
%
%   fig05_rotorblade_harmonic_peters
%   fig05_rotorblade_harmonic_peters(figNo)
%   fig05_rotorblade_harmonic_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, gamma_values, loadMat, printSVG)
%   hFig = fig05_rotorblade_harmonic_peters(...)
%
%   All inputs are optional; [] keeps the default.
%   figNo        : figure number; with several gamma the figures are figNo, figNo+1, ... (default 1)
%   fDirOutStr   : subfolder name for plots (in figureFolder) and data (in dataFolder),
%                  created if needed                                (default 'figureFolderPeters_SVG')
%   K            : 'ColoredLines' or 'BlackLines'                  (default 'ColoredLines')
%   titleOff     : 1 no title and legend, 0 with title and legend  (default 1)
%   fs           : font size for axes and labels                   (default 16)
%   fs1          : font size for the branch labels [+m], [-m]      (default 14)
%   line_style   : line style of the branches                      (default '-')
%   lw           : line width                                      (default 1.5)
%   mPl          : factor on the default figure height             (default 0.8)
%   gamma_values : Lock numbers, one figure each (12.0 and 9.6 have labels) (default 12.0)
%   loadMat      : 1 load the results if the .mat file exists, 0 always recompute (default 1)
%   printSVG     : 1 also save the figure as .svg (default 0: .png and .eps only)
%
%   hFig         : figure handles, one per gamma
%
%   The flapping mode is followed over mu by continuation: at each mu the
%   exponent closest to the previous one is taken (start value -p*gamma).
%   Its periodic part and Fourier coefficients come from FloquetSystem.flapPeters
%   (same folder); phi_m = |c_m| / sum |c_m| over m = -4..4. Per gamma, the
%   participation is saved as .csv and .mat (PetersRotorParticipation_p1p0_gamma<gamma>)
%   in dataFolder/<fDirOutStr> and the figure as .png and .eps (and .svg) in
%   figureFolder/<fDirOutStr>.
%
%   Based on: D. A. Peters, S. M. Lieb, L. A. Ahaus, "Interpretation of Floquet
%   Eigenvalues and Eigenvectors for Periodic Systems", JAHS 56, 032001 (2011).

% --- Optional inputs ---
if nargin < 1  || isempty(figNo),        figNo        = 1;                         end
if nargin < 2  || isempty(fDirOutStr),   fDirOutStr   = 'figureFolderPeters_SVG';  end
if nargin < 3  || isempty(K),            K            = 'ColoredLines';            end
if nargin < 4  || isempty(titleOff),     titleOff     = 1;                         end
if nargin < 5  || isempty(fs),           fs           = 16;                        end
if nargin < 6  || isempty(fs1),          fs1          = 14;                        end
if nargin < 7  || isempty(line_style),   line_style   = '-';                       end
if nargin < 8  || isempty(lw),           lw           = 1.5;                       end
if nargin < 9  || isempty(mPl),          mPl          = 0.8;                       end
if nargin < 10 || isempty(gamma_values), gamma_values = 12.0;                      end
if nargin < 11 || isempty(loadMat),      loadMat      = 1;                         end
if nargin < 12 || isempty(printSVG),     printSVG     = 0;                         end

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

color_map = [lines(7); 0 0 0; 0.5 0.5 0.5];      % first 7 from 'lines', then black, then gray

% -----------------------------------------------------------------------
% --- Parameters ---
% -----------------------------------------------------------------------
pFlap   = 1.0;                                   % non-dimensional flap frequency
mu_end  = 3.0;
mu_no   = 400;
m_range = (-4:4);
N_fft   = 1024;                                  % samples of the periodic part over one period
optsFloquet = struct('nT', N_fft + 1);           % grid incl. both ends -> N_fft samples on [0, T)
jump_threshold = 0.2;                            % break curves at jumps larger than this
mu_vals = linspace(0, mu_end, mu_no)';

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

hFig = gobjects(1, numel(gamma_values));

for ig = 1:numel(gamma_values)
    gamma = gamma_values(ig);
    fprintf('Processing gamma = %.1f...\n', gamma);

    gStr = strrep(num2str(gamma), '.', 'p');
    dataFileName = sprintf('PetersRotorParticipation_p1p0_gamma%s', gStr);

    % -------------------------------------------------------------------
    % --- Load existing results or compute them ---
    % -------------------------------------------------------------------
    matFile  = fullfile(dDir, [dataFileName, '.mat']);
    haveData = false;
    if loadMat && isfile(matFile)
        L = load(matFile, 'dataTable');
        haveData = isfield(L, 'dataTable') && height(L.dataTable) == mu_no ...
            && max(abs(L.dataTable.Mu - mu_vals)) < 1e-12;
        if ~haveData
            fprintf('%s does not match the current mu grid, recomputing.\n', matFile);
        end
    end

    if haveData
        dataTable = L.dataTable;
        fprintf('Loaded results from %s\n', matFile);
        participation_matrix = dataTable{:, names};
    else
        % --- Participation per mu (FloquetSystem), mode tracking by continuation ---
        participation_matrix = zeros(mu_no, numel(m_range));
        eta_mode_prev = -pFlap * gamma;
        for k = 1:mu_no
            S = FloquetSystem.flapPeters(pFlap, gamma, mu_vals(k), optsFloquet);
            s = S.exponents();
            [~, mode_idx] = min(abs(s - eta_mode_prev));   % exponent closest to the previous one
            eta_mode_prev = s(mode_idx);
            participation_matrix(k, :) = S.participation(m_range, mode_idx, 1);
        end

        % --- Save .csv and .mat files ---
        dataTable = array2table([mu_vals, participation_matrix], 'VariableNames', [{'Mu'}, names]);
        writetable(dataTable, fullfile(dDir, [dataFileName, '.csv']));
        save(matFile, 'dataTable');
    end

    % -------------------------------------------------------------------
    % --- Plotting ---
    % -------------------------------------------------------------------
    hFig(ig) = figure(figNo + ig - 1); clf(hFig(ig));
    set(hFig(ig), 'Color', 'w', 'Name', sprintf('Gamma %.1f', gamma));
    hFig(ig).Position = [pos0(1:2), pos0(3), pos0(4)*mPl];
    hold on;

    if titleOff == 0
        title(sprintf('Harmonic participation, rotor blade flapping: $p = 1.0$, $\\gamma = %.1f$', gamma), ...
            'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Advance ratio $\mu$', 'FontSize', fs, 'Interpreter', 'latex');
    ylabel('Modal participation $\phi_m$', 'FontSize', fs, 'Interpreter', 'latex');

    for i = 1:numel(m_range)
        % Insert NaN to break the curve where the participation jumps
        [mu_nan, phi_nan] = insertNanAtJumps(mu_vals, participation_matrix(:, i), jump_threshold);
        if useK
            col = 'k';
        else
            col = color_map(i, :);
        end
        plot(mu_nan, phi_nan, line_style, 'Color', col, 'LineWidth', lw, ...
            'DisplayName', sprintf('$m = %+d$', m_range(i)));
    end
    grid on; box on;
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    axis([0 mu_end 0 0.5]);
    if ~useK && ~titleOff
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', fs);
    end

    % --- Branch label annotations ---
    lab  = {'Interpreter', 'latex', 'FontSize', fs1,     'FontWeight', 'bold'};
    labS = {'Interpreter', 'latex', 'FontSize', fs1 - 2, 'FontWeight', 'bold'};
    if abs(gamma - 12.0) < 1e-6
        text(1.51, 0.05, '$[-4/+4]$', lab{:});
        text(1.22, 0.09, '$[-3/+3]$', lab{:});
        text(1.19, 0.15, '$[-2/+2]$', lab{:});
        text(1.6,  0.2,  '$[-1/+1]$', lab{:});
        text(0.15, 0.26, '$[+0]$',    lab{:});
        text(0.6,  0.03, '$[-4/+3]$', labS{:});
        text(0.5,  0.07, '$[-3/+2]$', labS{:});
        text(0.5,  0.20, '$[-2/+1]$', labS{:});
        text(0.60, 0.31, '$[-1/+0]$', labS{:});
        text(0.21, 0.46, '$[-1]$',    labS{:});
    elseif abs(gamma - 9.6) < 1e-6
        text(1.5, 0.04, '$[-4/+4]$', lab{:});
        text(1.4, 0.08, '$[-3/+3]$', lab{:});
        text(1.7, 0.17, '$[-2/+2]$', lab{:});
        text(1.5, 0.23, '$[-1/+1]$', lab{:});
        text(0.4, 0.2,  '$[+0]$',    lab{:});
        text(1.9, 0.12, '$[+0]$',    lab{:});
        text(0.6, 0.45, '$[-1]$',    labS{:});
        text(0.7, 0.23, '$[+1]$',    labS{:});
        text(0.3, 0.07, '$[+1]$',    labS{:});
        text(0.6, 0.14, '$[-2]$',    labS{:});
        text(0.7, 0.09, '$[+2]$',    labS{:});
    end
    hold off;

    % --- Save figure ---
    figName = sprintf('PetersRotorParticipation_p1p0_gamma%s', gStr);
    print(hFig(ig), fullfile(fDirOut, [figName, '.png']), '-dpng');
    print(hFig(ig), fullfile(fDirOut, [figName, '.eps']), '-depsc');
    if printSVG
        print(hFig(ig), fullfile(fDirOut, [figName, '.svg']), '-dsvg');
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