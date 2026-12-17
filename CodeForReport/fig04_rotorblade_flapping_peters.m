function hFig = fig04_rotorblade_flapping_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, gamma_values, loadMat, printSVG)
% FIG04_ROTORBLADE_FLAPPING_PETERS Floquet frequency branches of the rotor-blade
% flapping equation beta'' + C(t) beta' + K(t) beta = 0 over the advance ratio mu,
% following Peters' convention, with Peters' full flapping coefficients
%   C = gamma/8 (1 + 4mu/3 sin t),  K = p^2 + gamma/8 (4mu/3 cos t + mu^2 sin 2t),  p = 1.
%
%   fig04_rotorblade_flapping_peters
%   fig04_rotorblade_flapping_peters(figNo)
%   fig04_rotorblade_flapping_peters(figNo, fDirOutStr, K, titleOff, fs, fs1, line_style, lw, mPl, gamma_values, loadMat, printSVG)
%   hFig = fig04_rotorblade_flapping_peters(...)
%
%   All inputs are optional; [] keeps the default.
%   figNo        : figure number; with several gamma the figures are figNo, figNo+1, ... (default 1)
%   fDirOutStr   : subfolder name for plots (in figureFolder) and data (in dataFolder),
%                  created if needed                                (default 'figureFolderPeters_SVG')
%   K            : 'ColoredLines' or 'BlackLines'                  (default 'ColoredLines')
%   titleOff     : 1 no title and legend, 0 with title and legend  (default 1)
%   fs           : font size for axes and labels                   (default 16)
%   fs1          : font size for the branch labels [+m], [-m]      (default 14)
%   line_style   : line style or marker of the branches            (default '.')
%   lw           : line width                                      (default 1.5)
%   mPl          : factor on the default figure height             (default 0.8)
%   gamma_values : Lock numbers, one figure each (12.0 and 9.6 have labels) (default 12.0)
%   loadMat      : 1 load the results if the .mat file exists, 0 always recompute (default 1)
%   printSVG     : 1 also save the figure as .svg (default 0: .png and .eps only)
%
%   hFig         : figure handles, one per gamma
%
%   The monodromy matrix and the characteristic exponents are computed by
%   FloquetSystem.flapPeters (same folder). Per gamma, the branches are saved
%   as .csv and .mat (PetersRotorFlapping_p1p0_gamma<gamma>) in
%   dataFolder/<fDirOutStr> and the figure as .png and .eps (and .svg) in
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
if nargin < 7  || isempty(line_style),   line_style   = '.';                       end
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
Omega = 1;                                       % rotor frequency (normalised)
pFlap = 1.0;                                     % non-dimensional flap frequency
mu_no = 1100;                                    % number of advance ratios
optsFloquet = struct('dense', false);            % monodromy matrix only

hFig = gobjects(1, numel(gamma_values));

for ig = 1:numel(gamma_values)
    gamma = gamma_values(ig);
    fprintf('Processing gamma = %.1f...\n', gamma);

    % Range as in the paper figures
    if abs(gamma - 12.0) < 1e-6
        mu_end = 3; m_range = (-4:4); yMax = 4.5;
    else
        mu_end = 2; m_range = (-3:3); yMax = 3.5;
    end
    mu_vals = linspace(0, mu_end, mu_no)';

    gStr = strrep(num2str(gamma), '.', 'p');
    dataFileName = sprintf('PetersRotorFlapping_p1p0_gamma%s', gStr);

    % Column names of the data table
    names = cell(1, numel(m_range));
    for i = 1:numel(m_range)
        m = m_range(i);
        if m < 0
            names{i} = ['m_neg_', num2str(abs(m))];
        else
            names{i} = ['m_', num2str(m)];
        end
    end

    % -------------------------------------------------------------------
    % --- Load existing results or compute them ---
    % -------------------------------------------------------------------
    matFile  = fullfile(dDir, [dataFileName, '.mat']);
    haveData = false;
    if loadMat && isfile(matFile)
        L = load(matFile, 'dataTable');
        haveData = isfield(L, 'dataTable') && height(L.dataTable) == mu_no ...
            && all(ismember(names, L.dataTable.Properties.VariableNames)) ...
            && max(abs(L.dataTable.Mu - mu_vals)) < 1e-12;
        if ~haveData
            fprintf('%s does not match the current mu grid, recomputing.\n', matFile);
        end
    end

    if haveData
        dataTable = L.dataTable;
        fprintf('Loaded results from %s\n', matFile);
        branches = dataTable{:, names};
    else
        % --- Floquet exponents (FloquetSystem) ---
        % Basis frequency: absolute imaginary part of the exponent
        % (prevents double-plotting and keeps the basis positive)
        basis_freq = zeros(mu_no, 1);
        for k = 1:mu_no
            S = FloquetSystem.flapPeters(pFlap, gamma, mu_vals(k), optsFloquet);
            s = S.exponents();
            basis_freq(k) = abs(imag(s(1))) / Omega;
        end

        % Branches: m >= 0: |m + omega_r|,  m < 0: ||m| - omega_r|
        branches = zeros(mu_no, numel(m_range));
        for i = 1:numel(m_range)
            m = m_range(i);
            if m >= 0
                branches(:, i) = abs(m + basis_freq);
            else
                branches(:, i) = abs(abs(m) - basis_freq);
            end
        end

        % --- Save .csv and .mat files ---
        dataTable = array2table([mu_vals, branches], 'VariableNames', [{'Mu'}, names]);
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
        title(['Frequency branches, rotor blade flapping, $p = 1.0$, $\gamma = ', num2str(gamma), '$'], ...
            'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Advance ratio $\mu$', 'FontSize', fs, 'Interpreter', 'latex');
    ylabel('Frequency $\omega_m/\Omega$', 'FontSize', fs, 'Interpreter', 'latex');

    for i = 1:numel(m_range)
        if useK
            col = 'k';
        else
            col = color_map(i, :);
        end
        plot(mu_vals, branches(:, i), line_style, 'Color', col, 'MarkerSize', 6, ...
            'LineWidth', lw, 'DisplayName', sprintf('$m = %+d$', m_range(i)));
    end
    grid on; box on;
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    axis([0 mu_end 0 yMax]);
    if ~useK && ~titleOff
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', fs);
    end

    % --- Branch label annotations ---
    lab  = {'Interpreter', 'latex', 'FontSize', fs1,     'FontWeight', 'bold'};
    labS = {'Interpreter', 'latex', 'FontSize', fs1 - 2, 'FontWeight', 'bold'};
    if abs(gamma - 12.0) < 1e-6
        text(0.07, 3.8, '[-4]',    labS{:});
        text(0.07, 3.3, '[+3]',    labS{:});
        text(0.54, 3.8, '[-4/+3]', labS{:});
        text(0.07, 2.8, '[-3]',    labS{:});
        text(0.07, 2.3, '[+2]',    labS{:});
        text(0.54, 2.8, '[-3/+2]', labS{:});
        text(0.07, 1.8, '[-2]',    labS{:});
        text(0.07, 1.3, '[+1]',    labS{:});
        text(0.54, 1.8, '[-2/+1]', labS{:});
        text(0.07, 0.8, '[-1]',    labS{:});
        text(0.07, 0.3, '[+0]',    labS{:});
        text(0.54, 0.8, '[-1/+0]', labS{:});
        text(2.7,  4.3, '[-4/+4]', labS{:});
        text(2.7,  3.3, '[-3/+3]', labS{:});
        text(2.7,  2.3, '[-2/+2]', labS{:});
        text(2.7,  1.3, '[-1/+1]', labS{:});
        text(2.7,  0.3, '[+0]',    labS{:});
    elseif abs(gamma - 9.6) < 1e-6
        text(1.4, 3.2,  '$[-3/+3]$', lab{:});
        text(1.4, 2.2,  '$[-2/+2]$', lab{:});
        text(1.4, 1.2,  '$[-1/+1]$', lab{:});
        text(0.4, 0.2,  '$[+0]$',    lab{:});
        text(0.6, 0.80, '$[-1]$',    labS{:});
        text(0.4, 1.22, '$[+1]$',    labS{:});
        text(0.6, 1.80, '$[-2]$',    labS{:});
        text(0.4, 2.22, '$[+2]$',    labS{:});
        text(0.6, 2.80, '$[-3]$',    labS{:});
        text(0.4, 3.22, '$[+3]$',    labS{:});
    end
    hold off;

    % --- Save figure ---
    figName = sprintf('PetersRotorFlapping_p1p0_gamma%s', gStr);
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