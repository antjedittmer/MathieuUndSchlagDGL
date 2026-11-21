% Combined Hill's Matrix Solver for Mathieu's Equation:
%   ddot(x)(t) + [w^2 + epsilon*sin(Omega*t)] * x(t) = 0
% Computes & plots side-by-side for each w in [0.3, 0.5, 0.7] with exact axis
% limits matching Frequency_Peters.m and HarmonicParticipation_Peters.m:
%   Left  (Subplot 1): Floquet Frequency Branches (omega / Omega)
%   Right (Subplot 2): Harmonic Modal Participation Factors (phi_n)

clear; clc; close all;

% --- Setup for Figure & Data Saving ---
fDir = 'figureFolder';
if ~isfolder(fDir), mkdir(fDir); end
fDirHill = fullfile(fDir, 'figureFolderPeters_Hill_Combined');
if ~isfolder(fDirHill), mkdir(fDirHill); end
dDir = fDirHill;

% Plotting style selection
K_style = 'ColoredLines'; % Change to 'BlackLines' for monochrome paper style
useK = strcmp(K_style, 'BlackLines');

% -----------------------------------------------------------------------
% --- Global Parameters ---
% -----------------------------------------------------------------------
Omega    = 1;                  % Fundamental excitation frequency, Omega = 2*pi/T (rad/s)
w_values = [0.3, 0.5, 0.7];    % Unperturbed natural frequencies w
N        = 15;                 % Number of harmonics in Hill's truncated series (2N+1 equations)
dim      = 2*N + 1;            % Dimension of Hill matrix
m_range  = (-4:4);             % Harmonic branches to plot: [-4 ... +4]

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
    fprintf('Processing Hill Matrix (Frequency + Participation) for w = %.1f...\n', w);

    % Unperturbed principal basis frequency omega0 in [0, Omega/2]
    basis_freq0 = mod(w, Omega);
    if basis_freq0 > Omega/2
        basis_freq0 = Omega - basis_freq0;
    end

    % Match exact x-axis upper limits from normal codes:
    %   Frequency_Peters.m:             eps_end = 5.0 (w=0.3), 3.5 (w=0.5, 0.7)
    %   HarmonicParticipation_Peters.m: eps_end = 5.0 (w=0.3, 0.5), 3.5 (w=0.7)
    if abs(w - 0.3) < 1e-3
        eps_end_freq = 5.0;
        eps_end_part = 5.0;
    elseif abs(w - 0.5) < 1e-3
        eps_end_freq = 3.5;
        eps_end_part = 5.0;
    else % w == 0.7
        eps_end_freq = 3.5;
        eps_end_part = 3.5;
    end

    eps_max  = max(eps_end_freq, eps_end_part);
    eps_no   = round(eps_max * 100);
    eps_vals = linspace(0, eps_max, eps_no)';

    % Build Base Diagonal of Stiffness Matrix K_base (w^2 - n^2)
    K_base = zeros(dim, dim);
    K_base(1, 1) = w_sq;
    for n = 1:N
        idx_a = 2*n;
        idx_b = 2*n + 1;
        K_base(idx_a, idx_a) = w_sq - n^2;
        K_base(idx_b, idx_b) = w_sq - n^2;
    end

    % Preallocate storage for both Frequency Branches & Participation Factors
    freq_by_branch = struct();
    part_by_branch = struct();
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        freq_by_branch.(fname) = zeros(eps_no, 1);
        part_by_branch.(fname) = zeros(eps_no, 1);
    end

    % ---------------------------------------------------------------------
    % --- Single Hill Eigenproblem Loop for Both Frequency & Participation ---
    % ---------------------------------------------------------------------
    for k = 1:eps_no
        eps_val = eps_vals(k);
        K = K_base + eps_val * K_eps;

        % Linearized companion eigenvalue problem:
        %   [0, I; -K, -G] * [v; eta*v] = eta * [v; eta*v]
        A_comp = [Z_dim, I_dim; -K, -G];
        [V_comp, D_comp] = eig(A_comp);
        eta = diag(D_comp);

        % 1. Extract converged basis frequency omega0 in [0, Omega/2]
        imag_all = imag(eta) / Omega;
        folded   = mod(abs(imag_all), Omega);
        folded(folded > Omega/2) = Omega - folded(folded > Omega/2);
        omega0 = median(folded);

        % 2. Reconstruct all integer-multiple frequency branches 'm'
        for m = m_range
            if m >= 0
                fname = ['m_', num2str(m)];
                freq_by_branch.(fname)(k) = m*Omega + omega0;
            else
                fname = ['m_neg_', num2str(abs(m))];
                freq_by_branch.(fname)(k) = abs(m)*Omega - omega0;
            end
        end

        % 3. Select basis eigenvector for Modal Participation
        valid_idx = find(imag_all >= -1e-7 & imag_all <= (Omega/2 + 1e-7) & real(eta) >= -1e-7);
        if isempty(valid_idx)
            valid_idx = find(imag_all >= -1e-7 & imag_all <= (Omega/2 + 1e-7));
        end
        [~, best_sub] = min(abs(imag_all(valid_idx) - omega0));
        chosen_idx = valid_idx(best_sub);

        v = V_comp(1:dim, chosen_idx);

        % 4. Convert real Fourier coefficients (a_n, b_n) to complex c_n
        c_neg = zeros(N, 1);
        c_pos = zeros(N, 1);
        c_0   = v(1);

        for n = 1:N
            a_n = v(2*n);
            b_n = v(2*n + 1);
            c_pos(n) = 0.5 * (a_n - 1i * b_n);
            c_neg(n) = 0.5 * (a_n + 1i * b_n);
        end

        % 5. Normalize modal participation factors phi_n so sum(phi_n) = 1.0
        total_mag = abs(c_0) + sum(abs(c_pos)) + sum(abs(c_neg));
        phi_0   = abs(c_0)   / total_mag;
        phi_pos = abs(c_pos) / total_mag;
        phi_neg = abs(c_neg) / total_mag;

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

    % --- Export Multi-Sheet Excel (.xlsx) & MAT File ---
    baseName  = strrep(sprintf('Peters_Hill_Combined_w_%1.1f', w), '.', 'p');
    freqTable = table(eps_vals, 'VariableNames', {'Epsilon'});
    partTable = table(eps_vals, 'VariableNames', {'Epsilon'});
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        freqTable.(fname) = freq_by_branch.(fname);
        partTable.(fname) = part_by_branch.(fname);
    end
    writetable(freqTable, fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Frequency_Branches');
    writetable(partTable, fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Modal_Participation');
    save(fullfile(dDir, [baseName, '.mat']), 'eps_vals', 'freqTable', 'partTable');

    % =====================================================================
    % --- Side-by-Side Plotting (1x2 Subplots) ---
    % =====================================================================
    aFig = figure('Color', 'w', 'Position', [50 100 1650 620]);
    color_map = [lines(7); 0 0 0; 0.5 0.5 0.5];
    ode_str   = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str     = num2str(w, '%1.1f');

    % ---------------------------------------------------------------------
    % SUBPLOT 1 (LEFT): Frequency Branches (Exact Frequency_Peters.m axes)
    % ---------------------------------------------------------------------
    ax1 = subplot(1, 2, 1);
    hold(ax1, 'on');

    idx = 1;
    for m = m_range
        if m >= 0
            fname  = ['m_', num2str(m)];
            f_norm = basis_freq0/Omega + m;
        else
            fname  = ['m_neg_', num2str(abs(m))];
            f_norm = abs(m) - basis_freq0/Omega;
        end
        freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, f_norm);

        if useK
            plot(ax1, eps_vals, freq_by_branch.(fname), '.', 'Color', 'k', ...
                'MarkerSize', 7, 'DisplayName', freq_str);
        else
            plot(ax1, eps_vals, freq_by_branch.(fname), '.', 'Color', color_map(idx,:), ...
                'MarkerSize', 7, 'DisplayName', freq_str);
        end
        idx = idx + 1;
    end

    axis(ax1, [0 eps_end_freq 0 4.5]);
    grid(ax1, 'on'); box(ax1, 'on');
    title(ax1, sprintf('Frequency Branches (Hill Matrix, $N=%d$), $w = %s$', N, w_str), ...
        'FontSize', 12, 'Interpreter', 'latex');
    xlabel(ax1, '$\epsilon$', 'FontSize', 13, 'Interpreter', 'latex');
    ylabel(ax1, 'Frequency $\omega/\Omega$', 'FontSize', 13, 'Interpreter', 'latex');
    set(ax1, 'TickLabelInterpreter', 'latex');
    if ~useK
        legend(ax1, 'Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 9.5);
    end

    % Frequency Branch Annotations
    if abs(w - 0.3) < 1e-3 || abs(w - 0.7) < 1e-3
        text(ax1, 0.05, 0.15, '[+0]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 0.80, '[-1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 1.15, '[+1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 1.80, '[-2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 2.15, '[+2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 2.80, '[-3]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 3.15, '[+3]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 3.80, '[-4]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 0.05, 4.15, '[+4]', 'FontSize', 9.5, 'Interpreter', 'latex');

        text(ax1, 1.20, 0.62, '[-1/+0]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.20, 1.62, '[-2/+1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.20, 2.62, '[-3/+2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.20, 3.62, '[-4/+3]', 'FontSize', 9.5, 'Interpreter', 'latex');

        if abs(w - 0.3) < 1e-3, x_int = 4.00; else, x_int = 2.95; end
        text(ax1, x_int, 0.15, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, x_int, 1.15, '[-1/+1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, x_int, 2.15, '[-2/+2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, x_int, 3.15, '[-3/+3]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, x_int, 4.15, '[-4/+4]', 'FontSize', 9.5, 'Interpreter', 'latex');
    elseif abs(w - 0.5) < 1e-3
        text(ax1, 1.40, 0.62, '[-1/+0]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.40, 1.62, '[-2/+1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.40, 2.62, '[-3/+2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 1.40, 3.62, '[-4/+3]', 'FontSize', 9.5, 'Interpreter', 'latex');

        text(ax1, 3.32, 0.15, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 3.32, 1.15, '[-1/+1]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 3.32, 2.15, '[-2/+2]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 3.32, 3.15, '[-3/+3]', 'FontSize', 9.5, 'Interpreter', 'latex');
        text(ax1, 3.32, 4.15, '[-4/+4]', 'FontSize', 9.5, 'Interpreter', 'latex');
    end

    % ---------------------------------------------------------------------
    % SUBPLOT 2 (RIGHT): Modal Participation (Exact HarmonicParticipation_Peters.m axes)
    % ---------------------------------------------------------------------
    ax2 = subplot(1, 2, 2);
    hold(ax2, 'on');

    jump_threshold = 0.2;
    idx = 1;
    for m = m_range
        if m < 0
            fname = ['m_neg_', num2str(abs(m))];
        else
            fname = ['m_', num2str(m)];
        end
        lbl = sprintf('$[%+d]$', m);

        % Insert NaN on discontinuities (matching HarmonicParticipation_Peters.m for w = 0.5)
        phi_for_m = part_by_branch.(fname);
        big_jumps = find(abs(diff(phi_for_m)) > jump_threshold);
        eps_nan   = eps_vals;
        phi_nan   = phi_for_m;
        for jj = flip(big_jumps')
            eps_nan = [eps_nan(1:jj); NaN; eps_nan(jj+1:end)];
            phi_nan = [phi_nan(1:jj); NaN; phi_nan(jj+1:end)];
        end

        if useK
            plot(ax2, eps_nan, phi_nan, 'LineWidth', 1.4, ...
                'Color', 'k', 'DisplayName', lbl);
        else
            plot(ax2, eps_nan, phi_nan, 'LineWidth', 1.6, ...
                'Color', color_map(idx,:), 'DisplayName', lbl);
        end
        idx = idx + 1;
    end

    axis(ax2, [0 eps_end_part 0 1.0]);
    set(ax2, 'YTick', 0:0.2:1);
    grid(ax2, 'on'); box(ax2, 'on');
    title(ax2, sprintf('Modal Participation (Hill Matrix, $N=%d$), $w = %s$', N, w_str), ...
        'FontSize', 12, 'Interpreter', 'latex');
    xlabel(ax2, '$\epsilon$', 'FontSize', 13, 'Interpreter', 'latex');
    ylabel(ax2, 'Modal Participation $\phi_n$', 'FontSize', 13, 'Interpreter', 'latex');
    set(ax2, 'TickLabelInterpreter', 'latex');
    if ~useK
        legend(ax2, 'Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 9.5);
    end

    % Participation Annotations (Exact positions from HarmonicParticipation_Peters.m)
    if abs(w - 0.3) < 1e-3
        text(ax2, 0.25, 0.80, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 0.35, 0.30, '[-1]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.30, 0.45, '[-1/+0]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.30, 0.15, '[-2/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.70, 0.07, '[-3/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 4.50, 0.18, '[-1/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 4.50, 0.30, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 4.00, 0.07, '[-3/+3]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 4.00, 0.15, '[-2/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
    elseif abs(w - 0.5) < 1e-3
        text(ax2, 1.20, 0.40, '[-1/+0]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.50, 0.14, '[-2/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 2.20, 0.04, '[-3/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 3.25, 0.30, '[-1/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 3.35, 0.19, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 3.35, 0.11, '[-2/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
    elseif abs(w - 0.7) < 1e-3
        text(ax2, 0.25, 0.80, '[-1]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 0.50, 0.30, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.30, 0.45, '[-1/+0]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.30, 0.20, '[-2/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 1.70, 0.07, '[-3/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 2.90, 0.30, '[-1/+1]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 2.70, 0.23, '[+0]',    'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 3.00, 0.07, '[-3/+3]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
        text(ax2, 3.00, 0.15, '[-2/+2]', 'FontSize', 9.5, 'Interpreter', 'latex', 'FontWeight', 'bold');
    end

    sgtitle(sprintf('Hill Matrix Analysis: %s, $w = %s$, $\\Omega = 1$\\,rad/s', ode_str, w_str), ...
        'Interpreter', 'latex', 'FontSize', 14);

    % --- Save PNG & SVG ---
    outName = strrep(sprintf('PetersHill_FreqAndParticipation_%s_w%1.1f', K_style, w), '.', 'dot');
    print(aFig, fullfile(fDirHill, [outName, '.png']), '-dpng', '-r300');
    print(aFig, fullfile(fDirHill, [outName, '.svg']), '-dsvg');
end