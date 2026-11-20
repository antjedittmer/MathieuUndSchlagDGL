% Floquet Frequency Plot for Mathieu's Equation using Hill's Infinite Determinant
% Separates branches according to the integer multiple 'm' used.
%
% Based on:
% 1) David A. Peters, Sydnie M. Lieb, Loren A. Ahaus
%    "Interpretation of Floquet Eigenvalues and Eigenvectors for Periodic Systems"
%    JOURNAL OF THE AMERICAN HELICOPTER SOCIETY 56, 032001 (2011)  [JAHS 2011]
% 2) David A. Peters & Sydnie M. Lieb
%    "Significance of Floquet Eigenvalues and Eigenvectors for the Dynamics of Time-Varying Systems"
%    AHS 65th Annual Forum Proceedings (2009)                       [AHS 2009]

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

% -----------------------------------------------------------------------
% --- Parameters and Initialization ---
% -----------------------------------------------------------------------
Omega = 1;                  % Fundamental excitation frequency, Omega = 2*pi/T (rad/s)
w_values = [0.3, 0.5, 0.7]; % Unperturbed natural frequencies w (Eq. 1 in JAHS 2011 & AHS 2009)
N = 15;                     % Number of harmonics in Hill's truncated Fourier series (2N+1 equations)
dim = 2*N + 1;              % Size of Hill harmonic-balance matrix (JAHS 2011 p. 032001-2; AHS 2009 p. 3)
m_range = (-4:4);           % Integer multiple range for frequency branches (+/- m*Omega)

% -----------------------------------------------------------------------
% --- Build Invariant Hill Matrices G and K_eps ---
% Governing ODE (Eq. 1 in JAHS 2011 & AHS 2009):
%   ddot(x)(t) + [w^2 + epsilon*sin(Omega*t)] * x(t) = 0
%
% Hill's Fourier-Floquet expansion (Eq. 5 in JAHS 2011 & AHS 2009):
%   x(t) = exp(eta*t) * [a0 + sum_{n=1}^N (a_n*cos(n*Omega*t) + b_n*sin(n*Omega*t))]
%
% Substituting into Eq. 1 and balancing harmonics yields the (2N+1)x(2N+1)
% quadratic eigenvalue problem (Eq. 6 in JAHS 2011 & AHS 2009):
%   (eta^2 * I + eta * G + K_base + epsilon * K_eps) * {v} = {0}
%   where {v} = [a0, a1, b1, a2, b2, ..., aN, bN]^T
% -----------------------------------------------------------------------
G = zeros(dim, dim);
for n = 1:N
    idx_a = 2*n;       % Row/col index for cosine coefficient a_n
    idx_b = 2*n + 1;   % Row/col index for sine coefficient b_n
    % First-derivative cross-terms (+2n and -2n) from d^2/dt^2[exp(eta*t)*cos/sin(nt)]
    % (Eq. 6 in JAHS 2011 & AHS 2009)
    G(idx_a, idx_b) =  2*n;
    G(idx_b, idx_a) = -2*n;
end

K_eps = zeros(dim, dim);
% Coupling between a0 (index 1) and b1 (index 3) via epsilon*sin(t)
% (Eq. 6 in JAHS 2011 & AHS 2009)
K_eps(1, 3) = 0.5;
K_eps(3, 1) = 1.0;

for n = 1:(N-1)
    idx_an  = 2*n;
    idx_bn  = 2*n + 1;
    idx_an1 = 2*(n+1);
    idx_bn1 = 2*(n+1) + 1;
    
    % Coupling between a_n and b_{n+1} (+epsilon/2) (Eq. 6 in JAHS 2011 & AHS 2009)
    K_eps(idx_an,  idx_bn1) =  0.5;
    K_eps(idx_bn1, idx_an)  =  0.5;
    
    % Coupling between b_n and a_{n+1} (-epsilon/2) (Eq. 6 in JAHS 2011 & AHS 2009)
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
    
    % --- Basis Frequency omega0 Calculation (Peters' Convention: 0 <= omega0 <= Omega/2) ---
    % Defined in JAHS 2011 (Nomenclature & p. 032001-6) and AHS 2009 (Notation & p. 10)
    basis_freq0 = mod(w, Omega);
    if basis_freq0 > Omega/2
        basis_freq0 = Omega - basis_freq0;
    end
    
    % Determine epsilon axis range matching paper figures:
    %   w = 0.3 -> eps in [0, 5.0] (Fig. 6 in AHS 2009)
    %   w = 0.5 -> eps in [0, 3.5] (Fig. 10 in AHS 2009)
    %   w = 0.7 -> eps in [0, 3.5] (Fig. 2 in JAHS 2011; Fig. 8 in AHS 2009)
    if abs(w - 0.3) < 1e-3
        eps_end = 5.0;
        eps_no  = 500;
    else
        eps_end = 3.5;
        eps_no  = 350;
    end
    eps_vals = linspace(0, eps_end, eps_no)';
    
    % Build Base Diagonal of Stiffness Matrix K_base (w^2 - n^2)
    % (Eq. 6 in JAHS 2011 & AHS 2009)
    K_base = zeros(dim, dim);
    K_base(1, 1) = w_sq;
    for n = 1:N
        idx_a = 2*n;
        idx_b = 2*n + 1;
        K_base(idx_a, idx_a) = w_sq - n^2;
        K_base(idx_b, idx_b) = w_sq - n^2;
    end
    
    % Preallocate storage struct organized by branch 'm'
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
        eps_val = eps_vals(k);
        K = K_base + eps_val * K_eps;
        
        % Linearize quadratic Hill system (Eq. 6 in JAHS 2011 & AHS 2009)
        % into standard 2*(2N+1) companion eigenvalue problem:
        %   [0, I; -K, -G] * [v; eta*v] = eta * [v; eta*v]
        A_comp = [Z_dim, I_dim; -K, -G];
        
        % Characteristic exponents eta = sigma + i*omega
        % (JAHS 2011 Nomenclature & Eq. 6; AHS 2009 Notation & Eq. 6)
        eta = eig(A_comp);
        
        % Hill's theorem (JAHS 2011 p. 032001-3; AHS 2009 p. 3):
        % All admissible exponents share identical real parts (+/- sigma) and
        % imaginary parts differing by integer multiples of Omega: omega = +/- omega0 +/- m*Omega
        imag_freqs = abs(imag(eta)) / Omega;
        
        % Extract basis frequency omega0 in [0, Omega/2] via folding + median
        % (Median filters finite-truncation boundary distortion near n = +/- N)
        folded = mod(imag_freqs, Omega);
        folded(folded > Omega/2) = Omega - folded(folded > Omega/2);
        basis_freq_r = median(folded);
        
        % Reconstruct all integer-multiple branches 'm' per Peters' convention
        % (JAHS 2011 p. 032001-6; AHS 2009 pp. 10-11):
        %   [+0, +1, +2, ...] -> m*Omega + omega0  (m >= 0)
        %   [-1, -2, -3, ...] -> |m|*Omega - omega0 (m < 0)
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
    pos0 = get(0, 'defaultFigurePosition');
    aFig.Position = [pos0(1:2), 1.4*pos0(3), pos0(4)];
    hold on;
    
    color_map = [lines(7); 0 0 0; 0.5 0.5 0.5];
    ode_str = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str = num2str(w, '%1.1f');
    title(['Hill Matrix ($N=', num2str(N), '$): ', ode_str, ', $w = ', w_str, '$, $\Omega = 1$\,rad/s'], ...
        'FontSize', 13, 'Interpreter', 'latex');
    xlabel('$\epsilon$', 'FontSize', 14, 'Interpreter', 'latex');
    ylabel('Frequency $\omega/\Omega$', 'FontSize', 14, 'Interpreter', 'latex');
    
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
        
        if useK
            plot(eps_vals, results_by_branch.(fname), '.', 'Color', 'k', ...
                'MarkerSize', 8, 'DisplayName', freq_str);
        else
            plot(eps_vals, results_by_branch.(fname), '.', 'Color', color_map(idx,:), ...
                'MarkerSize', 8, 'DisplayName', freq_str);
        end
        idx = idx + 1;
    end
    
    ylim([0, 4.5]);
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex');
    if ~useK
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 11);
    end
    
    % --- Branch Label Annotations (Complete & Case-Specific for m = -4:4) ---
    % Matches branch labels in Fig. 2 (JAHS 2011) & Figs. 6, 8, 10 (AHS 2009)
    if abs(w - 0.3) < 1e-3 || abs(w - 0.7) < 1e-3
        text(0.05, 0.15, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 0.80, '[-1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 1.15, '[+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 1.80, '[-2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 2.15, '[+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 2.80, '[-3]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 3.15, '[+3]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 3.80, '[-4]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.05, 4.15, '[+4]', 'FontSize', 10, 'Interpreter', 'latex');
        
        text(1.20, 0.62, '[-1/+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.20, 1.62, '[-2/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.20, 2.62, '[-3/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.20, 3.62, '[-4/+3]', 'FontSize', 10, 'Interpreter', 'latex');
        
        if abs(w - 0.3) < 1e-3
            x_int = 4.00; % Integer lock-in occurs at eps = 3.65 (AHS 2009 p. 11, Fig. 6)
        else
            x_int = 2.95; % Integer lock-in occurs at eps = 2.60 (JAHS 2011 p. 032001-7, Fig. 2)
        end
        text(x_int, 0.15, '[+0]',    'FontSize', 10, 'Interpreter', 'latex');
        text(x_int, 1.15, '[-1/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(x_int, 2.15, '[-2/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(x_int, 3.15, '[-3/+3]', 'FontSize', 10, 'Interpreter', 'latex');
        text(x_int, 4.15, '[-4/+4]', 'FontSize', 10, 'Interpreter', 'latex');
        
    elseif abs(w - 0.5) < 1e-3
        % Starts on subharmonics 0.5, 1.5, ...; splits at eps = 3.1; integer lock-in at eps = 3.3
        % (AHS 2009 p. 12, Fig. 10)
        text(1.40, 0.62, '[-1/+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.40, 1.62, '[-2/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.40, 2.62, '[-3/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.40, 3.62, '[-4/+3]', 'FontSize', 10, 'Interpreter', 'latex');
        
        text(3.32, 0.15, '[+0]',    'FontSize', 10, 'Interpreter', 'latex');
        text(3.32, 1.15, '[-1/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.32, 2.15, '[-2/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.32, 3.15, '[-3/+3]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.32, 4.15, '[-4/+4]', 'FontSize', 10, 'Interpreter', 'latex');
    end
    
    % Save SVG
    svgname = strrep(sprintf('PetersHillFrequency%s_w%1.1f', K_style, w), '.', 'dot');
    print(fullfile(fDirPeters, [svgname, '.svg']), '-dsvg');
end