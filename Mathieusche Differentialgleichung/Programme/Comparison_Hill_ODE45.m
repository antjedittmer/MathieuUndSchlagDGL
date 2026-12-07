% Numerical & CPU-Time Benchmark: Floquet (ode45 + FFT) vs. Hill's Matrix
% Governing Equation: ddot(x)(t) + [w^2 + epsilon*sin(Omega*t)] * x(t) = 0
% Measures:
%   1) Maximum absolute difference in Frequency Branches (Delta f_max)
%   2) Maximum absolute difference in Modal Participation (Delta phi_max)
%   3) CPU execution time (via cputime) and Speedup Factor (CPU_ode / CPU_hill)

clear; clc; close all;

% --- Setup for Figure & Data Saving ---
fDir = 'figureFolder';
if ~isfolder(fDir), mkdir(fDir); end
fDirComp = fullfile(fDir, 'figureFolderMathieu_All4_Comparison');
if ~isfolder(fDirComp), mkdir(fDirComp); end
dDir = fullfile(fDir, 'dataFolderMathieu_All4');
if ~isfolder(dDir), mkdir(dDir); end

% Plotting style selection
K_style = 'ColoredLines'; % Change to 'BlackLines' for monochrome paper style
useK = strcmp(K_style, 'BlackLines');

% -----------------------------------------------------------------------
% --- Global Parameters ---
% -----------------------------------------------------------------------
Omega    = 1;                  % Fundamental excitation frequency (rad/s)
T        = 2*pi / Omega;       % Period
w_values = [0.3, 0.5, 0.7];    % Unperturbed natural frequencies
m_range  = (-4:4);             % Harmonic branches [-4 ... +4]
N_harm   = 15;                 % Hill Fourier truncation order (2N+1 equations)
dim      = 2*N_harm + 1;       % Dimension of Hill matrix
N_FFT    = 4096;               % FFT points for Floquet participation
eps_no   = 400;                % Shared epsilon grid resolution

% Summary array to store benchmark metrics across all w_values:
% Columns: [w, max_freq_diff, max_part_diff, cpu_time_ode, cpu_time_hill, speedup]
benchmark_summary = zeros(length(w_values), 6);

% =========================================================================
% --- Outer Loop over w_values ---
% =========================================================================
% k = 1:eps_no %

eta_H_cell = cell(eps_no,length(w_values));
H_cell = cell(eps_no,length(w_values));
m_hill_k = nan(eps_no,length(w_values));

for w_idx = 1 %:length(w_values)
    w    = w_values(w_idx);
    w_sq = w^2;
    fprintf('=================================================================\n');
    fprintf('Benchmarking Floquet (ode45 + FFT) vs. Hill Matrix for w = %.1f\n', w);
    fprintf('=================================================================\n');

    % Unperturbed principal basis frequency omega0 in [0, Omega/2]
    basis_freq0 = mod(w, Omega);
    if basis_freq0 > Omega/2
        basis_freq0 = Omega - basis_freq0;
    end

    % Case-specific epsilon range matching Peters' figures
    if abs(w - 0.3) < 1e-3
        eps_end = 5.0;
    else
        eps_end = 3.5;
    end
    eps_vals = linspace(0, eps_end, eps_no)';

    % Preallocate storage matrices (eps_no x 9 branches)
    freq_floquet = zeros(eps_no, length(m_range));
    part_floquet = zeros(eps_no, length(m_range));
    freq_hill    = zeros(eps_no, length(m_range));
    part_hill    = zeros(eps_no, length(m_range));

    % =====================================================================
    % BENCHMARK BLOCK 1: Floquet Transition Matrix (ode45 + FFT)
    % =====================================================================
    t_start_ode = cputime;

    x0           = eye(2);
    opts_ode     = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);
    t_fft        = linspace(0, T, N_FFT + 1);
    t_fft(end)   = [];
    freq_indices = (-N_FFT/2 : N_FFT/2 - 1);
    fft_freqs    = freq_indices / T;



    for k = 1:eps_no
        eps_val = eps_vals(k);

        D_func  = @(t) [0, 1; -(w_sq + eps_val*sin(Omega*t)), 0];
        sol_ode = ode45(@(t, x) reshape(D_func(t) * reshape(x, 2, 2), 4, 1), [0, T], reshape(x0, 4, 1), opts_ode);
        Phi_T   = reshape(deval(sol_ode, T), 2, 2);

        [V_F, Lambda_mat] = eig(Phi_T);
        eta_F             = log(diag(Lambda_mat)) / T;

        % Frequency branches
        norm_omega_F = abs(imag(eta_F)) / Omega;
        folded_F     = mod(norm_omega_F, Omega);
        folded_F(folded_F > Omega/2) = Omega - folded_F(folded_F > Omega/2);
        basis_F      = max(folded_F);

        for idx = 1:length(m_range)
            m = m_range(idx);
            if m >= 0
                freq_floquet(k, idx) = m*Omega + basis_F;
            else
                freq_floquet(k, idx) = abs(m)*Omega - basis_F;
            end
        end

        % Periodic Modulator A(t) + FFT for Modal Participation
        [~, mode_idx_F] = max(imag(eta_F));
        eta_mode_F      = eta_F(mode_idx_F);
        v_mode_F        = V_F(:, mode_idx_F);

        Phi_t_interp = deval(sol_ode, t_fft);
        Q_t_disp     = zeros(1, N_FFT);
        for j = 1:N_FFT
            Phi_t       = reshape(Phi_t_interp(:, j), 2, 2);
            A_t         = Phi_t * v_mode_F * exp(-eta_mode_F * t_fft(j));
            Q_t_disp(j) = A_t(1);
        end

        C_fft = fftshift(fft(Q_t_disp) / N_FFT);
        raw_F = zeros(1, length(m_range));
        for idx = 1:length(m_range)
            target_freq = m_range(idx) * (1 / T);
            [~, idxMin] = min(abs(fft_freqs - target_freq));
            raw_F(idx)  = abs(C_fft(idxMin));
        end
        if sum(raw_F) > 1e-12
            part_floquet(k, :) = raw_F / sum(raw_F);
        end
    end

    cpu_time_ode = cputime - t_start_ode;

    % =====================================================================
    % BENCHMARK BLOCK 2: Hill's Infinite Determinant / Companion Matrix
    % =====================================================================
    t_start_hill = cputime;

    % Build invariant Hill matrices G, K_eps, and K_base
    G = zeros(dim, dim);
    for n = 1:N_harm
        idx_a = 2*n;
        idx_b = 2*n + 1;
        G(idx_a, idx_b) =  2*n;
        G(idx_b, idx_a) = -2*n;
    end

    K_eps = zeros(dim, dim);
    K_eps(1, 3) = 0.5;
    K_eps(3, 1) = 1.0;
    for n = 1:(N_harm - 1)
        idx_an  = 2*n;
        idx_bn  = 2*n + 1;
        idx_an1 = 2*(n+1);
        idx_bn1 = 2*(n+1) + 1;

        K_eps(idx_an,  idx_bn1) =  0.5;
        K_eps(idx_bn1, idx_an)  =  0.5;
        K_eps(idx_bn,  idx_an1) = -0.5;
        K_eps(idx_an1, idx_bn)  = -0.5;
    end

    K_base = zeros(dim, dim);
    K_base(1, 1) = w_sq;
    for n = 1:N_harm
        idx_a = 2*n;
        idx_b = 2*n + 1;
        K_base(idx_a, idx_a) = w_sq - n^2;
        K_base(idx_b, idx_b) = w_sq - n^2;
    end

    I_dim = eye(dim);
    Z_dim = zeros(dim);

    for k = 1:eps_no %  eta_H_cell{k,w_idx} = eta_H;
        eps_val = eps_vals(k);

        K      = K_base + eps_val * K_eps;
        A_comp = [Z_dim, I_dim; -K, -G];
        [V_comp, D_comp] = eig(A_comp);

        eta_H  = diag(D_comp);
        eta_H_cell{k,w_idx} = eta_H;

        [m_H, ~] = hill_m_factor_cs(eta_H, V_comp, N_harm, Omega);
        central  = abs(imag(eta_H)) <= 3*Omega;                  % ignore truncation edges
        m_hill_k(k,w_idx) = mode(abs(m_H(central)));

        H_cell{k,w_idx} = A_comp;

        % Frequency branches
        imag_all_H = imag(eta_H) / Omega;
        folded_H   = mod(abs(imag_all_H), Omega);
        folded_H(folded_H > Omega/2) = Omega - folded_H(folded_H > Omega/2);
        basis_H    = median(folded_H);

        for idx = 1:length(m_range)
            m = m_range(idx);
            if m >= 0
                freq_hill(k, idx) = m*Omega + basis_H;
            else
                freq_hill(k, idx) = abs(m)*Omega - basis_H;
            end
        end

        % Hill Eigenvector Fourier Coefficients for Modal Participation
        valid_idx = find(imag_all_H >= -1e-7 & imag_all_H <= (Omega/2 + 1e-7) & real(eta_H) >= -1e-7);
        if isempty(valid_idx)
            valid_idx = find(imag_all_H >= -1e-7 & imag_all_H <= (Omega/2 + 1e-7));
        end
        [~, best_sub] = min(abs(imag_all_H(valid_idx) - basis_H));
        chosen_idx    = valid_idx(best_sub);

        v_H   = V_comp(1:dim, chosen_idx);
        c_0   = v_H(1);
        c_pos = zeros(N_harm, 1);
        c_neg = zeros(N_harm, 1);
        for n = 1:N_harm
            a_n      = v_H(2*n);
            b_n      = v_H(2*n + 1);
            c_pos(n) = 0.5 * (a_n - 1i * b_n);
            c_neg(n) = 0.5 * (a_n + 1i * b_n);
        end

        total_mag = abs(c_0) + sum(abs(c_pos)) + sum(abs(c_neg));
        raw_H = zeros(1, length(m_range));
        for idx = 1:length(m_range)
            m = m_range(idx);
            if m == 0
                raw_H(idx) = abs(c_0) / total_mag;
            elseif m > 0
                raw_H(idx) = abs(c_pos(m)) / total_mag;
            else
                raw_H(idx) = abs(c_neg(abs(m))) / total_mag;
            end
        end
        if sum(raw_H) > 1e-12
            part_hill(k, :) = raw_H / sum(raw_H);
        end
    end

    cpu_time_hill = cputime - t_start_hill;

    % =====================================================================
    % ACCURACY & EFFICIENCY METRICS
    % =====================================================================
    max_freq_diff = max(abs(freq_floquet(:) - freq_hill(:)));
    max_part_diff = max(abs(part_floquet(:) - part_hill(:)));
    speedup       = cpu_time_ode / max(cpu_time_hill, eps);

    benchmark_summary(w_idx, :) = [w, max_freq_diff, max_part_diff, cpu_time_ode, cpu_time_hill, speedup];

    fprintf('  Max Frequency Diff      : %.4e\n', max_freq_diff);
    fprintf('  Max Participation Diff  : %.4e\n', max_part_diff);
    fprintf('  CPU Time (ode45 + FFT)  : %.4f s\n', cpu_time_ode);
    fprintf('  CPU Time (Hill Matrix)  : %.4f s\n', cpu_time_hill);
    fprintf('  Speedup (ODE / Hill)    : %.2fx faster\n\n', speedup);

    % =====================================================================
    % --- 2x2 Side-by-Side Figure ---
    % =====================================================================
    fig = figure('Color', 'w', 'Position', [40 40 1650 980]);
    color_map = [lines(7); 0 0 0; 0.5 0.5 0.5];
    ode_str   = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str     = num2str(w, '%1.1f');

    % --- TOP ROW: Frequency Branches (Floquet vs Hill) ---
    freq_datasets = {freq_floquet, freq_hill};
    freq_titles   = {
        sprintf('1. Frequency: Floquet ($\\texttt{ode45}$, CPU $= %.2f\\,\\mathrm{s}$), $w = %s$', cpu_time_ode, w_str), ...
        sprintf('2. Frequency: Hill Matrix ($N=%d$, CPU $= %.2f\\,\\mathrm{s}$), $w = %s$', N_harm, cpu_time_hill, w_str)
        };

    for s = 1:2
        ax = subplot(2, 2, s);
        hold(ax, 'on');
        F_mat = freq_datasets{s};

        for idx = 1:length(m_range)
            m = m_range(idx);
            if m >= 0
                f_norm = basis_freq0/Omega + m;
            else
                f_norm = abs(m) - basis_freq0/Omega;
            end
            freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, f_norm);
            col = color_map(idx, :);
            if useK, col = 'k'; end

            plot(ax, eps_vals, F_mat(:, idx), '.', 'Color', col, 'MarkerSize', 6, 'DisplayName', freq_str);
        end

        ylim(ax, [0, 4.5]);
        xlim(ax, [0, eps_end]);
        grid(ax, 'on'); box(ax, 'on');
        title(ax, freq_titles{s}, 'FontSize', 11.5, 'Interpreter', 'latex');
        xlabel(ax, '$\epsilon$', 'FontSize', 12, 'Interpreter', 'latex');
        ylabel(ax, 'Frequency $\omega/\Omega$', 'FontSize', 12, 'Interpreter', 'latex');
        set(ax, 'TickLabelInterpreter', 'latex');

        if abs(w - 0.3) < 1e-3 || abs(w - 0.7) < 1e-3
            text(ax, 0.05, 0.15, '[+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 0.80, '[-1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 1.15, '[+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 1.80, '[-2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 2.15, '[+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 2.80, '[-3]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 3.15, '[+3]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 3.80, '[-4]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.05, 4.15, '[+4]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.20, 0.62, '[-1/+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.20, 1.62, '[-2/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.20, 2.62, '[-3/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.20, 3.62, '[-4/+3]', 'FontSize', 9, 'Interpreter', 'latex');
            if abs(w - 0.3) < 1e-3, x_int = 4.00; else, x_int = 2.95; end
            text(ax, x_int, 0.15, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, x_int, 1.15, '[-1/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, x_int, 2.15, '[-2/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, x_int, 3.15, '[-3/+3]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, x_int, 4.15, '[-4/+4]', 'FontSize', 9, 'Interpreter', 'latex');
        else
            text(ax, 1.40, 0.62, '[-1/+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.40, 1.62, '[-2/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.40, 2.62, '[-3/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.40, 3.62, '[-4/+3]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.32, 0.15, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.32, 1.15, '[-1/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.32, 2.15, '[-2/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.32, 3.15, '[-3/+3]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.32, 4.15, '[-4/+4]', 'FontSize', 9, 'Interpreter', 'latex');
        end

        if s == 2 && ~useK
            legend(ax, 'Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 9);
        end
    end

    % --- BOTTOM ROW: Modal Participation (Floquet + FFT vs Hill Matrix) ---
    part_datasets = {part_floquet, part_hill};
    part_titles   = {
        sprintf('3. Participation: Floquet + FFT, $w = %s$', w_str), ...
        sprintf('4. Participation: Hill Matrix ($N=%d$), $w = %s$', N_harm, w_str)
        };
    jump_threshold = 0.2;

    for s = 1:2
        ax = subplot(2, 2, s + 2);
        hold(ax, 'on');
        P_mat = part_datasets{s};

        for idx = 1:length(m_range)
            m_val     = m_range(idx);
            phi_for_m = P_mat(:, idx);

            big_jumps = find(abs(diff(phi_for_m)) > jump_threshold);
            eps_nan   = eps_vals;
            phi_nan   = phi_for_m;
            for jj = flip(big_jumps')
                eps_nan = [eps_nan(1:jj); NaN; eps_nan(jj+1:end)];
                phi_nan = [phi_nan(1:jj); NaN; phi_nan(jj+1:end)];
            end

            lbl = sprintf('$[%+d]$', m_val);
            col = color_map(idx, :);
            if useK, col = 'k'; end

            plot(ax, eps_nan, phi_nan, '-', 'Color', col, 'LineWidth', 1.6, 'DisplayName', lbl);
        end

        xlim(ax, [0, eps_end]);
        grid(ax, 'on'); box(ax, 'on');
        title(ax, part_titles{s}, 'FontSize', 11.5, 'Interpreter', 'latex');
        xlabel(ax, '$\epsilon$', 'FontSize', 12, 'Interpreter', 'latex');
        ylabel(ax, 'Modal Participation $\phi_m$', 'FontSize', 12, 'Interpreter', 'latex');
        set(ax, 'TickLabelInterpreter', 'latex');

        if abs(w - 0.3) < 1e-3
            ylim(ax, [0, 1.0]);
            text(ax, 0.12, 0.85, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.18, 0.12, '[-1]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.50, 0.40, '[-1/+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.80, 0.14, '[-2/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 2.50, 0.05, '[-3/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 4.30, 0.28, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 4.30, 0.20, '[-1/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 4.30, 0.13, '[-2/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 4.30, 0.04, '[-3/+3]', 'FontSize', 9, 'Interpreter', 'latex');
        elseif abs(w - 0.5) < 1e-3
            ylim(ax, [0, 0.55]);
            text(ax, 1.20, 0.40, '[-1/+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.50, 0.14, '[-2/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 2.20, 0.04, '[-3/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.25, 0.30, '[-1/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.35, 0.19, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.35, 0.11, '[-2/+2]', 'FontSize', 9, 'Interpreter', 'latex');
        elseif abs(w - 0.7) < 1e-3
            ylim(ax, [0, 1.0]);
            text(ax, 0.18, 0.78, '[-1]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 0.22, 0.16, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.20, 0.40, '[-1/+0]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.50, 0.15, '[-2/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 1.80, 0.04, '[-3/+2]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 2.90, 0.30, '[-1/+1]', 'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.10, 0.20, '[+0]',    'FontSize', 9, 'Interpreter', 'latex');
            text(ax, 3.10, 0.12, '[-2/+2]', 'FontSize', 9, 'Interpreter', 'latex');
        end

        if s == 2 && ~useK
            legend(ax, 'Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 9);
        end
    end

    sgtitle(sprintf('Mathieu (%s, $w=%s$): $\\Delta f_{\\max}=%.1e$, $\\Delta\\phi_{\\max}=%.1e$ | CPU: ODE $=%.2f\\,\\mathrm{s}$, Hill $=%.2f\\,\\mathrm{s}$ ($%.1f\\times$)', ...
        ode_str, w_str, max_freq_diff, max_part_diff, cpu_time_ode, cpu_time_hill, speedup), ...
        'Interpreter', 'latex', 'FontSize', 13);

    % --- Export Figures (.png and .svg) & Multi-Sheet Excel / MAT ---
    baseName = strrep(sprintf('Mathieu_All4_Floquet_vs_Hill_%s_w%1.1f', K_style, w), '.', 'p');
    print(fig, fullfile(fDirComp, [baseName, '.png']), '-dpng', '-r300');
    print(fig, fullfile(fDirComp, [baseName, '.svg']), '-dsvg');

    colNames = {'Epsilon', 'm_neg_4', 'm_neg_3', 'm_neg_2', 'm_neg_1', 'm_0', 'm_1', 'm_2', 'm_3', 'm_4'};
    writetable(array2table([eps_vals, freq_floquet], 'VariableNames', colNames), fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Freq_Floquet');
    writetable(array2table([eps_vals, freq_hill],    'VariableNames', colNames), fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Freq_Hill');
    writetable(array2table([eps_vals, part_floquet], 'VariableNames', colNames), fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Part_Floquet');
    writetable(array2table([eps_vals, part_hill],    'VariableNames', colNames), fullfile(dDir, [baseName, '.xlsx']), 'Sheet', 'Part_Hill');
    save(fullfile(dDir, [baseName, '.mat']), 'eps_vals', 'm_range', 'freq_floquet', 'freq_hill', 'part_floquet', 'part_hill', ...
        'max_freq_diff', 'max_part_diff', 'cpu_time_ode', 'cpu_time_hill', 'speedup');
end

% Scatter plot of Hill matrix eigenvalues
etaMat = cell2mat(eta_H_cell(:,1)');      % 62 x 400
[nEig, nEta] = size(etaMat);

etaVec  = 1:nEta;                         % replace with your actual eta values if you have them
etaGrid = repmat(etaVec(:).', nEig, 1);   % 62 x 400, same eta for every eigenvalue in a column

% 1) Complex plane, coloured by eta
figure(100); clf
scatter(real(etaMat(:)), imag(etaMat(:)), 12, etaGrid(:), '*');
colorbar; xlabel('Re(s)'); ylabel('Im(s)'); grid on

% 2) Frequency and decay rate over eta (easier for following branches)
figure(101); clf
subplot(2,1,1)
plot(etaVec, imag(etaMat).', 'k.', 'MarkerSize', 4); ylabel('Im(s)'); grid on
ylim([-3 3])                              % edges of the Hill spectrum are truncation artefacts
subplot(2,1,2)
plot(etaVec, real(etaMat).', 'k.', 'MarkerSize', 4); ylabel('Re(s)'); xlabel('\eta'); grid on


mMat = zeros(size(etaMat));                          % 62 x 400
for k = 1:size(etaMat,2)
    [V, S] = eig(H_cell{k});
    [mMat(:,k), ~] = hill_m_factor(diag(S), V, N, 2, Omega);
end


% =========================================================================
% --- Print & Export Overall Benchmark Summary Table ---
% =========================================================================
summaryTable = array2table(benchmark_summary, 'VariableNames', ...
    {'w', 'Max_Freq_Diff', 'Max_Part_Diff', 'CPU_Time_ODE_s', 'CPU_Time_Hill_s', 'Speedup_Factor'});

disp('=== OVERALL BENCHMARK SUMMARY (Floquet ode45+FFT vs. Hill Matrix) ===');
disp(summaryTable);

writetable(summaryTable, fullfile(dDir, 'Benchmark_Summary_ODE_vs_Hill.xlsx'));
save(fullfile(dDir, 'Benchmark_Summary_ODE_vs_Hill.mat'), 'summaryTable');


function [m, omega] = hill_m_factor_cs(eta, V, N_harm, Omega, nSamp)
% m in steps of 0.5 for each Hill eigenvector, cos/sin layout:
% q = [a0; a1; b1; a2; b2; ...], x(t) = exp(eta t) * (a0 + sum a_n cos(n Omega t) + b_n sin(n Omega t))
if nargin < 5 || isempty(nSamp), nSamp = 64*(2*N_harm+1); end
dim = 2*N_harm + 1;
T   = 2*pi/Omega;
t   = linspace(0, T, nSamp+1);
n   = (1:N_harm).';
C   = cos(Omega*n*t);
S   = sin(Omega*n*t);
eta = eta(:);
omega = zeros(numel(eta),1);
for i = 1:numel(eta)
    q  = V(1:dim, i);
    qt = q(1) + q(2:2:end).'*C + q(3:2:end).'*S;      % periodic part q(t)
    z  = exp(1i*imag(eta(i))*t) .* qt;               % Floquet solution, decay removed
    mu = exp(eta(i)*T);
    if abs(imag(mu)) < 1e-6*abs(mu)                  % real multiplier (bubble)
        [~, k] = max(abs(z));
        x  = real(z*exp(-1i*angle(z(k))));
        x  = x(1:end-1);
        sx = sign(x); sx(sx==0) = 1;
        omega(i) = sum(sx(1:end-1) ~= sx(2:end))*pi/T;
    else                                             % complex multiplier
        th = unwrap(angle(z));
        omega(i) = (th(end) - th(1))/T;
    end
end
m = sign(omega) .* floor(2*abs(omega)/Omega + 1e-6)/2;
end





function [m, omega] = hill_m_factor(s, V, N, nx, Omega, posIdx, nSamp)
% HILL_M_FACTOR  Multiplication factor m (steps of 0.5) for each Hill eigenvector.
%
%   [m, omega] = hill_m_factor(s, V, N, nx, Omega)
%   [m, omega] = hill_m_factor(s, V, N, nx, Omega, posIdx, nSamp)
%
%   s      : Hill eigenvalues, vector (e.g. s = diag(S) from [V,S] = eig(H))
%   V      : Hill eigenvectors, one per column
%   N      : truncation order, harmonics j = -N..N
%   nx     : number of states (2 for the damped Mathieu equation)
%   Omega  : fundamental frequency of the periodicity (T = 2*pi/Omega)
%   posIdx : state index of the position coordinate (default 1)
%   nSamp  : time samples per period (default 64*(2N+1))
%
%   m      : sign(omega) * floor(2*|omega|/Omega)/2, i.e. steps of 0.5
%   omega  : rotation frequency of the reconstructed Floquet solution
%
%   Assumed layout of each eigenvector: blocks of nx states ordered by
%   harmonic j = -N, ..., N, with x(t) = exp(s t) * sum_j c_j exp(1i*j*Omega*t).
%   If your H uses the opposite sign (A0 + 1i*j*Omega*I on the diagonal),
%   set js = +(-N:N) to js = -(-N:N) below.
%
%   Valid for scalar (damped) Hill/Mathieu equations. For multi-DOF systems
%   the result is a heuristic.

if nargin < 6 || isempty(posIdx), posIdx = 1; end
if nargin < 7 || isempty(nSamp),  nSamp  = 64*(2*N+1); end

s   = s(:);
T   = 2*pi/Omega;
js  = (-N:N);                                    % harmonic indices
t   = linspace(0, T, nSamp+1);                   % one period incl. endpoint
E   = exp(1i*Omega*js.' * t);                    % (2N+1) x (nSamp+1)
tolReal = 1e-6;                                  % real-multiplier detection
tolFloor = 1e-6;                                 % protects exact k/2 values

nEig  = numel(s);
omega = zeros(nEig,1);

for i = 1:nEig
    c  = V(posIdx:nx:end, i).';                  % position coefficients c_j
    z  = exp(1i*imag(s(i))*t) .* (c * E);        % Floquet solution (decay removed)
    mu = exp(s(i)*T);                            % characteristic multiplier

    if abs(imag(mu)) < tolReal*abs(mu)
        % real multiplier (bubble): count zeros of the real solution on [0,T)
        [~, k] = max(abs(z));
        x = real(z * exp(-1i*angle(z(k))));      % remove constant phase
        x = x(1:end-1);                          % [0,T), no wrap-around
        sx = sign(x); sx(sx == 0) = 1;
        nZeros  = sum(sx(1:end-1) ~= sx(2:end));
        omega(i) = nZeros*pi/T;
    else
        % complex multiplier: winding of z over one period
        th = unwrap(angle(z));
        omega(i) = (th(end) - th(1))/T;
    end
end

m = sign(omega) .* floor(2*abs(omega)/Omega + tolFloor)/2;
end