% Floquet Frequency Plot for Mathieu's Equation using Hill's Matrix
% (Combines Hill eigenvalue calculation with previous plotting style)

clear; clc; close all;

% --- Setup for Figure & Data Saving ---
fDir = 'figureFolder';
if ~isfolder(fDir), mkdir(fDir); end
fDirPeters = fullfile(fDir, 'figureFolderPeters_Hill_SVG');
if ~isfolder(fDirPeters), mkdir(fDirPeters); end
dDir = fDirPeters;

% Plotting style selection
K_style = 'ColoredLines'; % Change to 'BlackLines' for monochrome paper style
useK = strcmp(K_style, 'BlackLines');

if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517]; % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition');
end

color_map = lines;
color_map = [0*ones(1,3); color_map(1:7,:); 0.5*ones(1,3)];

titleOff = 1;
fs = 16;   % Font size for plots
fs1 = 14;  % Font size for branch annotations
line_style = '-';
lw = 1.5;

% -----------------------------------------------------------------------
% --- Parameters and Initialization ---
% -----------------------------------------------------------------------
Omega = 1;                  % Fundamental excitation frequency (rad/s)
w_values = [0.3, 0.5, 0.7]; % Natural frequencies w
N = 15;                     % Number of harmonics (2N+1 equations)
dim = 2*N + 1;              % Hill matrix dimension
m_range = (-4:4);           % Integer multiples m for frequency branches

% -----------------------------------------------------------------------
% --- Build Invariant Hill Matrices G and K_eps ---
% -----------------------------------------------------------------------
G = zeros(dim, dim);
for n = 1:N
    idx_a = 2*n;
    idx_b = 2*n + 1;
    G(idx_a, idx_b) =  2*n;
    G(idx_b, idx_a) = -2*n;
end

K_eps = zeros(dim, dim);
K_eps(1, 3) = 0.5;
K_eps(3, 1) = 1.0;

for n = 1:(N-1)
    idx_an  = 2*n;
    idx_bn  = 2*n + 1;
    idx_an1 = 2*(n+1);
    idx_bn1 = 2*(n+1) + 1;
    
    K_eps(idx_an,  idx_bn1) =  0.5;
    K_eps(idx_bn1, idx_an)  =  0.5;
    
    K_eps(idx_bn,  idx_an1) = -0.5;
    K_eps(idx_an1, idx_bn)  = -0.5;
end

I_dim = eye(dim);
Z_dim = zeros(dim);

% =========================================================================
% --- Outer Loop over w_values ---
% =========================================================================
for w = w_values
    w_sq = w^2;
    
    % Nominal basis frequency omega0 in [0, Omega/2] for legend estimates
    basis_freq0 = mod(w, Omega);
    if basis_freq0 > Omega/2
        basis_freq0 = Omega - basis_freq0;
    end
    
    if abs(w - 0.3) < 1e-3
        eps_end = 5.0;
        eps_no  = 500;
    else
        eps_end = 3.5;
        eps_no  = 350;
    end
    eps_vals = linspace(0, eps_end, eps_no)';
    
    % Base diagonal stiffness matrix K_base
    K_base = zeros(dim, dim);
    K_base(1, 1) = w_sq;
    for n = 1:N
        idx_a = 2*n;
        idx_b = 2*n + 1;
        K_base(idx_a, idx_a) = w_sq - n^2;
        K_base(idx_b, idx_b) = w_sq - n^2;
    end
    
    results_by_branch = struct();
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        results_by_branch.(fname) = zeros(eps_no, 1);
    end
    
    % -----------------------------------------------------------------------
    % --- Hill Eigenvalue Calculation & Branch Separation ---
    % -----------------------------------------------------------------------
    for k = 1:eps_no
        K = K_base + eps_vals(k) * K_eps;
        A_comp = [Z_dim, I_dim; -K, -G];
        eta = eig(A_comp);
        
        % Fold imaginary parts into [0, Omega/2] and take median
        imag_freqs = abs(imag(eta)) / Omega;
        folded = mod(imag_freqs, Omega);
        folded(folded > Omega/2) = Omega - folded(folded > Omega/2);
        basis_freq_r = median(folded);
        
        for m = m_range
            if m >= 0
                fname = ['m_', num2str(m)];
                results_by_branch.(fname)(k) = m*Omega + basis_freq_r;
            else
                fname = ['m_neg_', num2str(abs(m))];
                results_by_branch.(fname)(k) = abs(m)*Omega - basis_freq_r;
            end
        end
    end
    
    % --- Export Table (.xlsx and .mat) ---
    dataFileName = strrep(sprintf('Peters_Hill_Mathieu_w_%1.1f', w), '.', 'p');
    dataTable = table(eps_vals, 'VariableNames', {'Epsilon'});
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        dataTable.(fname) = results_by_branch.(fname);
    end
    writetable(dataTable, fullfile(dDir, [dataFileName, '.xlsx']));
    save(fullfile(dDir, [dataFileName, '.mat']), 'dataTable');
    
    % --- Plotting ---
    aFig = figure;
    aFig.Position = [pos0(1:2), pos0(3), pos0(4)];
    hold on;
    
    ode_str = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str = num2str(w, '%1.1f');
    new_title = ['Hill Matrix ($N=', num2str(N), '$): ', ode_str, ', $w = ', w_str, '$, $\Omega = 1$\,rad/s'];
    if titleOff == 0
        title(new_title, 'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Amplification factor $\epsilon$', 'FontSize', fs, 'Interpreter', 'latex');
    ylabel('Frequency $\omega/\Omega$', 'FontSize', fs, 'Interpreter', 'latex');
    
    idx = 1;
    for m = m_range
        if m >= 0
            fname = ['m_', num2str(m)];
            f_norm = basis_freq0/Omega + m;
        else
            fname = ['m_neg_', num2str(abs(m))];
            f_norm = abs(m) - basis_freq0/Omega;
        end
        freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, f_norm);
        
        if useK == 1
            plot(eps_vals, results_by_branch.(fname), line_style, 'Color', 'k', ...
                'MarkerSize', 8, 'DisplayName', freq_str, 'LineWidth', lw);
        else
            plot(eps_vals, results_by_branch.(fname), line_style, 'Color', color_map(idx,:), ...
                'MarkerSize', 8, 'DisplayName', freq_str, 'LineWidth', lw);
        end
        idx = idx + 1;
    end
    
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    if ~useK && ~titleOff
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', fs);
    end
    
    % --- Branch Label Annotations ---
    if abs(w - 0.3) < 1e-3 || abs(w - 0.7) < 1e-3
        text(0.05, 0.15, '[+0]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 0.80, '[-1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 1.15, '[+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 1.80, '[-2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 2.15, '[+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 2.80, '[-3]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 3.15, '[+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 3.80, '[-4]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(0.05, 4.15, '[+4]', 'FontSize', fs1, 'Interpreter', 'latex');
        
        text(1.20, 0.62, '[-1/+0]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.20, 1.62, '[-2/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.20, 2.62, '[-3/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.20, 3.62, '[-4/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        
        if abs(w - 0.3) < 1e-3
            x_int = 4.00;
        else
            x_int = 2.95;
        end
        text(x_int, 0.15, '[+0]',    'FontSize', fs1, 'Interpreter', 'latex');
        text(x_int, 1.15, '[-1/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(x_int, 2.15, '[-2/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(x_int, 3.15, '[-3/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(x_int, 4.15, '[-4/+4]', 'FontSize', fs1, 'Interpreter', 'latex');
        
    elseif abs(w - 0.5) < 1e-3
        text(1.40, 0.62, '[-1/+0]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.40, 1.62, '[-2/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.40, 2.62, '[-3/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(1.40, 3.62, '[-4/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        
        text(3.32, 0.15, '[+0]',    'FontSize', fs1, 'Interpreter', 'latex');
        text(3.32, 1.15, '[-1/+1]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(3.32, 2.15, '[-2/+2]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(3.32, 3.15, '[-3/+3]', 'FontSize', fs1, 'Interpreter', 'latex');
        text(3.32, 4.15, '[-4/+4]', 'FontSize', fs1, 'Interpreter', 'latex');
    end
    
    set(gca, 'YLim', [-0.01, max(m_range) + 0.501]);
    
    % Save SVG and EPS
    svgname = strrep(sprintf('PetersHillFrequency%s_w%1.1f', K_style, w), '.', 'dot');
    svgfile = fullfile(fDirPeters, [svgname, '.svg']);
    print(svgfile, '-dsvg');
    
    epsfile = fullfile(fDirPeters, [svgname, '.eps']);
    print(epsfile, '-depsc');
end