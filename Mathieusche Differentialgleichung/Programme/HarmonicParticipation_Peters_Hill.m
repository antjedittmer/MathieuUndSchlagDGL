% Computes and plots Harmonic Modal Participation (phi_n) using Hill's Matrix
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
fDirPeters = fullfile(fDir, 'figureFolderPeters_Participation_SVG');
if ~isfolder(fDirPeters), mkdir(fDirPeters); end
dDir = fDirPeters;

% Plotting style selection
K_style = 'ColoredLines'; % Change to 'BlackLines' for monochrome paper style
useK = strcmp(K_style, 'BlackLines');

% -----------------------------------------------------------------------
% --- Global Parameters ---
% -----------------------------------------------------------------------
Omega = 1;                  % Fundamental frequency, Omega = 2*pi/T (rad/s)
w_values = [0.3, 0.5, 0.7]; % Unperturbed natural frequencies w (Eq. 1 in JAHS 2011 & AHS 2009)
N = 15;                     % Number of harmonics in Hill's truncated series (2N+1 equations)
dim = 2*N + 1;              % Dimension of Hill matrix (Eq. 6 in JAHS 2011 & AHS 2009)
m_range = (-4:4);           % Harmonics to plot: [-4 ... +4]

% -----------------------------------------------------------------------
% --- Build Invariant Hill Matrices G and K_eps (Eq. 6 in JAHS 2011 & AHS 2009) ---
% -----------------------------------------------------------------------
G = zeros(dim, dim);
for n = 1:N
    idx_a = 2*n;
    idx_b = 2*n + 1;
    G(idx_a, idx_b) =  2*n; % Eq. 6 (JAHS 2011 & AHS 2009)
    G(idx_b, idx_a) = -2*n; % Eq. 6 (JAHS 2011 & AHS 2009)
end

K_eps = zeros(dim, dim);
K_eps(1, 3) = 0.5;          % Eq. 6: a0-b1 coupling (JAHS 2011 & AHS 2009)
K_eps(3, 1) = 1.0;          % Eq. 6: b1-a0 coupling (JAHS 2011 & AHS 2009)
for n = 1:(N-1)
    idx_an  = 2*n;
    idx_bn  = 2*n + 1;
    idx_an1 = 2*(n+1);
    idx_bn1 = 2*(n+1) + 1;
    
    K_eps(idx_an,  idx_bn1) =  0.5; % Eq. 6 (JAHS 2011 & AHS 2009)
    K_eps(idx_bn1, idx_an)  =  0.5;
    K_eps(idx_bn,  idx_an1) = -0.5; % Eq. 6 (JAHS 2011 & AHS 2009)
    K_eps(idx_an1, idx_bn)  = -0.5;
end

I_dim = eye(dim);
Z_dim = zeros(dim);

% =========================================================================
% --- Outer Loop over w_values ---
% =========================================================================
for w = w_values
    w_sq = w^2;
    
    if abs(w - 0.3) < 1e-3
        eps_end = 5.0; % Fig. 7 (AHS 2009)
        eps_no  = 500;
    else
        eps_end = 3.5; % Fig. 3 (JAHS 2011); Figs. 9 & 11 (AHS 2009)
        eps_no  = 350;
    end
    eps_vals = linspace(0, eps_end, eps_no)';
    
    % Build Base Diagonal of K (w^2 - n^2) (Eq. 6 in JAHS 2011 & AHS 2009)
    K_base = zeros(dim, dim);
    K_base(1, 1) = w_sq;
    for n = 1:N
        idx_a = 2*n;
        idx_b = 2*n + 1;
        K_base(idx_a, idx_a) = w_sq - n^2;
        K_base(idx_b, idx_b) = w_sq - n^2;
    end
    
    % Preallocate participation storage for m in [-4:4]
    part_by_branch = struct();
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        part_by_branch.(fname) = zeros(eps_no, 1);
    end
    
    % -----------------------------------------------------------------------
    % --- Solve Hill Eigenproblem & Extract Modal Participation Factors ---
    % -----------------------------------------------------------------------
    for k = 1:eps_no
        eps_val = eps_vals(k);
        K = K_base + eps_val * K_eps;
        
        % Linearized companion eigenvalue problem for Eq. 6 (JAHS 2011 & AHS 2009):
        %   A_comp * [v; eta*v] = eta * [v; eta*v]
        % Eigenvector v = [a0, a1, b1, ..., aN, bN]^T gives the real Fourier
        % coefficients of periodic modulator A(t) (Eq. 5 in JAHS 2011 & AHS 2009)
        A_comp = [Z_dim, I_dim; -K, -G];
        [V_comp, D_comp] = eig(A_comp);
        eta = diag(D_comp);
        
        % 1. Identify converged basis frequency omega0 in [0, Omega/2]
        %    (JAHS 2011 p. 032001-6; AHS 2009 p. 10)
        imag_all = imag(eta) / Omega;
        folded = mod(abs(imag_all), Omega);
        folded(folded > Omega/2) = Omega - folded(folded > Omega/2);
        omega0 = median(folded);
        
        % 2. Select positive basis root eta = +sigma + i*omega0 (0 <= omega0 <= Omega/2)
        %    (JAHS 2011 p. 032001-6; AHS 2009 pp. 10-11: both stable/unstable roots
        %     share identical harmonic magnitudes |c_n|)
        valid_idx = find(imag_all >= -1e-7 & imag_all <= (Omega/2 + 1e-7) & real(eta) >= -1e-7);
        if isempty(valid_idx)
            valid_idx = find(imag_all >= -1e-7 & imag_all <= (Omega/2 + 1e-7));
        end
        [~, best_sub] = min(abs(imag_all(valid_idx) - omega0));
        chosen_idx = valid_idx(best_sub);
        
        % Top half of companion eigenvector contains {a0, a1, b1, ..., aN, bN}^T
        % (Eq. 5 & Eq. 6 in JAHS 2011 & AHS 2009)
        v = V_comp(1:dim, chosen_idx);
        
        % 3. Convert real Fourier coefficients (a_n, b_n) (Eq. 5) into complex
        %    Fourier coefficients c_n of A(t) = sum_{n=-N}^N c_n * exp(i*n*Omega*t)
        %    (Eq. 16 in JAHS 2011; Eq. 29 in AHS 2009)
        c_neg = zeros(N, 1); % n = -1, -2, ..., -N
        c_pos = zeros(N, 1); % n = +1, +2, ..., +N
        c_0   = v(1);        % n = 0 (a0)
        
        for n = 1:N
            a_n = v(2*n);
            b_n = v(2*n + 1);
            c_pos(n) = 0.5 * (a_n - 1i * b_n); % Coefficient of exp(+i*n*Omega*t)
            c_neg(n) = 0.5 * (a_n + 1i * b_n); % Coefficient of exp(-i*n*Omega*t)
        end
        
        % 4. Compute normalized modal participation factors phi_n so sum(phi_n) = 1.0
        %    (Eq. 17 & p. 032001-6 in JAHS 2011; Eq. 30 & p. 10 in AHS 2009)
        total_mag = abs(c_0) + sum(abs(c_pos)) + sum(abs(c_neg));
        phi_0   = abs(c_0)   / total_mag;
        phi_pos = abs(c_pos) / total_mag;
        phi_neg = abs(c_neg) / total_mag;
        
        % Store participation factors by integer label [n]
        % (JAHS 2011 p. 032001-6; AHS 2009 pp. 10-11)
        for m = m_range
            if m == 0
                part_by_branch.m_0(k) = phi_0;
            elseif m > 0
                fname = ['m_', num2str(m)];
                part_by_branch.(fname)(k) = phi_pos(m);
            else
                fname = ['m_neg_', num2str(abs(m))];
                part_by_branch.(fname)(k) = phi_neg(abs(m));
            end
        end
    end
    
    % --- Export Table (.xlsx and .mat) ---
    dataFileName = strrep(sprintf('Peters_Hill_Participation_w_%1.1f', w), '.', 'p');
    dataTable = table(eps_vals, 'VariableNames', {'Epsilon'});
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        dataTable.(fname) = part_by_branch.(fname);
    end
    writetable(dataTable, fullfile(dDir, [dataFileName, '.xlsx']));
    save(fullfile(dDir, [dataFileName, '.mat']), 'dataTable');
    
    % --- Plotting ---
    aFig = figure;
    pos0 = get(0, 'defaultFigurePosition');
    aFig.Position = [pos0(1:2), 1.4*pos0(3), pos0(4)];
    hold on;
    
    color_map = [lines(7); 0 0 0; 0.5 0.5 0.5];
    w_str = num2str(w, '%1.1f');
    title(['Harmonic Participation (Hill Matrix, $N=', num2str(N), '$): $w = ', w_str, '$, $\Omega = 1$\,rad/s'], ...
        'FontSize', 13, 'Interpreter', 'latex');
    xlabel('$\epsilon$', 'FontSize', 14, 'Interpreter', 'latex');
    ylabel('Modal Participation $\phi_n$', 'FontSize', 14, 'Interpreter', 'latex');
    
    idx = 1;
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        lbl = sprintf('$[%+d]$', m);
        
        if useK
            plot(eps_vals, part_by_branch.(fname), 'LineWidth', 1.4, ...
                'Color', 'k', 'DisplayName', lbl);
        else
            plot(eps_vals, part_by_branch.(fname), 'LineWidth', 1.6, ...
                'Color', color_map(idx,:), 'DisplayName', lbl);
        end
        idx = idx + 1;
    end
    
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex');
    if ~useK
        legend('Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 11);
    end
    
    % --- Case-Specific Y-Limits & Branch Annotations ---
    % Note: Combined branches (e.g. [-1/+0]) are plotted at half value per arm
    %       (JAHS 2011 p. 032001-7; AHS 2009 p. 12)
    if abs(w - 0.3) < 1e-3
        % Matches Fig. 7 (AHS 2009, p. 20)
        ylim([0, 1.0]);
        text(0.12, 0.85, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.18, 0.12, '[-1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.50, 0.40, '[-1/+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.80, 0.14, '[-2/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(2.50, 0.05, '[-3/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(4.30, 0.28, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(4.30, 0.20, '[-1/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(4.30, 0.13, '[-2/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(4.30, 0.04, '[-3/+3]', 'FontSize', 10, 'Interpreter', 'latex');
    elseif abs(w - 0.5) < 1e-3
        % Matches Fig. 11 (AHS 2009, p. 22)
        ylim([0, 0.55]);
        text(1.20, 0.40, '[-1/+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.50, 0.14, '[-2/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(2.20, 0.04, '[-3/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.25, 0.30, '[-1/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.35, 0.19, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.35, 0.11, '[-2/+2]', 'FontSize', 10, 'Interpreter', 'latex');
    elseif abs(w - 0.7) < 1e-3
        % Matches Fig. 3 (JAHS 2011, p. 032001-7) & Fig. 9 (AHS 2009, p. 21)
        ylim([0, 1.0]);
        text(0.18, 0.78, '[-1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(0.22, 0.16, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.20, 0.40, '[-1/+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.50, 0.15, '[-2/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(1.80, 0.04, '[-3/+2]', 'FontSize', 10, 'Interpreter', 'latex');
        text(2.90, 0.30, '[-1/+1]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.10, 0.20, '[+0]', 'FontSize', 10, 'Interpreter', 'latex');
        text(3.10, 0.12, '[-2/+2]', 'FontSize', 10, 'Interpreter', 'latex');
    end
    
    % Save SVG
    svgname = strrep(sprintf('PetersHillParticipation%s_w%1.1f', K_style, w), '.', 'dot');
    print(fullfile(fDirPeters, [svgname, '.svg']), '-dsvg');
end