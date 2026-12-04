% Numerical & CPU-Time Benchmark: Floquet (ode45 + FFT) vs. Hill's Matrix
% Governing Equation: ddot(x)(t) + [w^2 + epsilon*sin(Omega*t)] * x(t) = 0
% Measures:
%   1) Maximum absolute difference in Frequency Branches (Delta f_max)
%   2) Maximum absolute difference in Modal Participation (Delta phi_max)
%   3) CPU execution time (via cputime) and Speedup Factor (CPU_ode / CPU_hill)
%   4) Multiplication factor m (steps of 0.5) per epsilon from the Hill eigenvectors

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

eta_H_cell = cell(eps_no, length(w_values));
H_cell     = cell(eps_no, length(w_values));
m_hill_k   = nan(eps_no, length(w_values));
eps_cell   = cell(1, length(w_values));

% =========================================================================
% --- Outer Loop over w_values ---
% =========================================================================
for w_idx = 1 %:length(w_values)
    w    = w_values(w_idx);
    w_sq = w^2;
    fprintf('=================================================================\n');
    fprintf('Benchmarking Floquet (ode45 + FFT) vs. Hill Matrix for w = %.1f\n', w);
    fprintf('=================================================================\n');

    % Unperturbed principal basis frequency omega0 in [0, Omega/2]
    basis_freq0 = fold_frequency(w, Omega);

    % Case-specific epsilon range matching Peters' figures
    if abs(w - 0.3) < 1e-3
        eps_end = 5.0;
    else
        eps_end = 3.5;
    end
    eps_vals = linspace(0, eps_end, eps_no)';
    eps_cell{w_idx} = eps_vals;

    % Preallocate storage matrices (eps_no x 9 branches)
    freq_floquet = zeros(eps_no, length(m_range));
    part_floquet = zeros(eps_no, length(m_range));
    freq_hill    = zeros(eps_no, length(m_range));
    part_hill    = zeros(eps_no, length(m_range));

    % =====================================================================
    % BENCHMARK BLOCK 1: Floquet Transition Matrix (ode45 + FFT)
    % =====================================================================
    t_start_ode = cputime;

    opts_ode   = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);
    t_fft      = linspace(0, T, N_FFT + 1);
    t_fft(end) = [];
    fft_freqs  = (-N_FFT/2 : N_FFT/2 - 1) / T;

    for k = 1:eps_no
        [eta_F, V_F, sol_ode] = floquet_monodromy(w_sq, eps_vals(k), Omega, T, opts_ode);

        basis_F            = floquet_basis(eta_F, Omega, 'max');
        freq_floquet(k, :) = frequency_branches(basis_F, m_range, Omega);
        part_floquet(k, :) = floquet_participation(eta_F, V_F, sol_ode, t_fft, fft_freqs, m_range, T);
    end

    cpu_time_ode = cputime - t_start_ode;

    % =====================================================================
    % BENCHMARK BLOCK 2: Hill's Infinite Determinant / Companion Matrix
    % =====================================================================
    t_start_hill = cputime;

    [G, K_eps, K_base] = hill_matrices(w_sq, N_harm, Omega);

    for k = 1:eps_no
        [eta_H, V_comp, A_comp] = hill_eig(G, K_base, K_eps, eps_vals(k));
        eta_H_cell{k, w_idx} = eta_H;
        H_cell{k, w_idx}     = A_comp;

        % Multiplication factor m (steps of 0.5), one value per epsilon
        [m_H, ~] = hill_m_factor_cs(eta_H, V_comp, N_harm, Omega);
        central  = abs(imag(eta_H)) <= 3*Omega;                  % ignore truncation edges
        m_hill_k(k, w_idx) = mode(abs(m_H(central)));

        basis_H         = floquet_basis(eta_H, Omega, 'median');
        freq_hill(k, :) = frequency_branches(basis_H, m_range, Omega);
        part_hill(k, :) = hill_participation(eta_H, V_comp, basis_H, N_harm, m_range, Omega);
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
            [eps_nan, phi_nan] = insert_nan_at_jumps(eps_vals, P_mat(:, idx), jump_threshold);

            lbl = sprintf('$[%+d]$', m_range(idx));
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
        'max_freq_diff', 'max_part_diff', 'cpu_time_ode', 'cpu_time_hill', 'speedup', 'm_hill_k');
end

% =========================================================================
% --- Hill eigenvalues and multiplication factor m over epsilon (first w) ---
% =========================================================================
w_plot   = 1;
etaMat   = cell2mat(eta_H_cell(:, w_plot)');   % (2*dim) x eps_no
epsPlot  = eps_cell{w_plot};
keep     = abs(imag(etaMat)) <= 3*Omega;       % ignore truncation edges
ImMat    = imag(etaMat); ImMat(~keep) = NaN;
ReMat    = real(etaMat); ReMat(~keep) = NaN;

figure(101); clf
subplot(3,1,1)
plot(epsPlot, ImMat.', 'k.', 'MarkerSize', 4); ylabel('Im(\eta)'); grid on
title(sprintf('Hill eigenvalues, w = %.1f', w_values(w_plot)))
subplot(3,1,2)
plot(epsPlot, ReMat.', 'k.', 'MarkerSize', 4); ylabel('Re(\eta)'); grid on
subplot(3,1,3)
stairs(epsPlot, m_hill_k(:, w_plot), 'b-', 'LineWidth', 1.4); ylabel('m'); xlabel('\epsilon'); grid on

% =========================================================================
% --- Print & Export Overall Benchmark Summary Table ---
% =========================================================================
summaryTable = array2table(benchmark_summary, 'VariableNames', ...
    {'w', 'Max_Freq_Diff', 'Max_Part_Diff', 'CPU_Time_ODE_s', 'CPU_Time_Hill_s', 'Speedup_Factor'});

disp('=== OVERALL BENCHMARK SUMMARY (Floquet ode45+FFT vs. Hill Matrix) ===');
disp(summaryTable);

writetable(summaryTable, fullfile(dDir, 'Benchmark_Summary_ODE_vs_Hill.xlsx'));
save(fullfile(dDir, 'Benchmark_Summary_ODE_vs_Hill.mat'), 'summaryTable');


% #########################################################################
% #########################  LOCAL FUNCTIONS  #############################
% #########################################################################

function f = fold_frequency(f, Omega)
% Fold frequencies into [0, Omega/2]
    f = mod(abs(f), Omega);
    f(f > Omega/2) = Omega - f(f > Omega/2);
end

% -------------------------------------------------------------------------
function basis = floquet_basis(eta, Omega, method)
% Principal (folded) basis frequency from a set of characteristic exponents.
%   method = 'max'    : largest folded value (used for the 2x2 Floquet result)
%   method = 'median' : median of all folded values (used for the Hill spectrum)
    folded = fold_frequency(imag(eta) / Omega, Omega);
    switch method
        case 'max',    basis = max(folded);
        case 'median', basis = median(folded);
        otherwise,     error('floquet_basis: unknown method "%s"', method);
    end
end

% -------------------------------------------------------------------------
function freq = frequency_branches(basis, m_range, Omega)
% Frequency branches omega_m = |m|*Omega +/- basis (row vector over m_range)
    freq = zeros(1, numel(m_range));
    for idx = 1:numel(m_range)
        m = m_range(idx);
        if m >= 0
            freq(idx) = m*Omega + basis;
        else
            freq(idx) = abs(m)*Omega - basis;
        end
    end
end

% -------------------------------------------------------------------------
function [eta_F, V_F, sol_ode] = floquet_monodromy(w_sq, eps_val, Omega, T, opts_ode)
% Monodromy matrix of x'' + (w^2 + eps*sin(Omega t)) x = 0 by ode45,
% characteristic exponents (principal log) and multiplier eigenvectors.
    D_func  = @(t) [0, 1; -(w_sq + eps_val*sin(Omega*t)), 0];
    sol_ode = ode45(@(t, x) reshape(D_func(t) * reshape(x, 2, 2), 4, 1), [0, T], reshape(eye(2), 4, 1), opts_ode);
    Phi_T   = reshape(deval(sol_ode, T), 2, 2);
    [V_F, Lambda_mat] = eig(Phi_T);
    eta_F   = log(diag(Lambda_mat)) / T;
end

% -------------------------------------------------------------------------
function part = floquet_participation(eta_F, V_F, sol_ode, t_fft, fft_freqs, m_range, T)
% Modal participation from the FFT of the periodic modulator
% A(t) = Phi(t) * v * exp(-eta t) of the mode with the largest Im(eta).
    [~, mode_idx] = max(imag(eta_F));
    eta_mode      = eta_F(mode_idx);
    v_mode        = V_F(:, mode_idx);

    N_FFT        = numel(t_fft);
    Phi_t_interp = deval(sol_ode, t_fft);
    Q_t_disp     = zeros(1, N_FFT);
    for j = 1:N_FFT
        Phi_t       = reshape(Phi_t_interp(:, j), 2, 2);
        A_t         = Phi_t * v_mode * exp(-eta_mode * t_fft(j));
        Q_t_disp(j) = A_t(1);
    end

    C_fft = fftshift(fft(Q_t_disp) / N_FFT);
    raw   = zeros(1, numel(m_range));
    for idx = 1:numel(m_range)
        [~, idxMin] = min(abs(fft_freqs - m_range(idx) / T));
        raw(idx)    = abs(C_fft(idxMin));
    end

    part = zeros(1, numel(m_range));
    if sum(raw) > 1e-12
        part = raw / sum(raw);
    end
end

% -------------------------------------------------------------------------
function [G, K_eps, K_base] = hill_matrices(w_sq, N_harm, Omega)
% Hill matrices in cos/sin layout q = [a0; a1; b1; a2; b2; ...] for
% x(t) = exp(eta t) * (a0 + sum a_n cos(n Omega t) + b_n sin(n Omega t)),
% equation x'' + (w^2 + eps*sin(Omega t)) x = 0:
%   (eta^2 I + eta G + K_base + eps K_eps) q = 0
    dim = 2*N_harm + 1;

    G = zeros(dim, dim);
    for n = 1:N_harm
        idx_a = 2*n;
        idx_b = 2*n + 1;
        G(idx_a, idx_b) =  2*n*Omega;
        G(idx_b, idx_a) = -2*n*Omega;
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
        K_base(idx_a, idx_a) = w_sq - (n*Omega)^2;
        K_base(idx_b, idx_b) = w_sq - (n*Omega)^2;
    end
end

% -------------------------------------------------------------------------
function [eta_H, V_comp, A_comp] = hill_eig(G, K_base, K_eps, eps_val)
% Companion linearisation of the quadratic Hill eigenvalue problem.
% Eigenvectors: V_comp(1:dim,:) = q, V_comp(dim+1:end,:) = eta*q
    dim    = size(G, 1);
    K      = K_base + eps_val * K_eps;
    A_comp = [zeros(dim), eye(dim); -K, -G];
    [V_comp, D_comp] = eig(A_comp);
    eta_H  = diag(D_comp);
end

% -------------------------------------------------------------------------
function part = hill_participation(eta_H, V_comp, basis_H, N_harm, m_range, Omega)
% Modal participation from the Fourier coefficients of the Hill eigenvector
% whose folded frequency is closest to basis_H.
    dim        = 2*N_harm + 1;
    imag_all_H = imag(eta_H) / Omega;

    valid_idx = find(imag_all_H >= -1e-7 & imag_all_H <= (Omega/2 + 1e-7) & real(eta_H) >= -1e-7);
    if isempty(valid_idx)
        valid_idx = find(imag_all_H >= -1e-7 & imag_all_H <= (Omega/2 + 1e-7));
    end
    [~, best_sub] = min(abs(imag_all_H(valid_idx) - basis_H));
    chosen_idx    = valid_idx(best_sub);

    v_H   = V_comp(1:dim, chosen_idx);
    c_0   = v_H(1);
    a_n   = v_H(2:2:end);
    b_n   = v_H(3:2:end);
    c_pos = 0.5 * (a_n - 1i * b_n);
    c_neg = 0.5 * (a_n + 1i * b_n);

    raw = zeros(1, numel(m_range));
    for idx = 1:numel(m_range)
        m = m_range(idx);
        if m == 0
            raw(idx) = abs(c_0);
        elseif m > 0
            raw(idx) = abs(c_pos(m));
        else
            raw(idx) = abs(c_neg(-m));
        end
    end

    part = zeros(1, numel(m_range));
    if sum(raw) > 1e-12
        part = raw / sum(raw);
    end
end

% -------------------------------------------------------------------------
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
            x  = real(z*exp(-1i*angle(z(k))));           % closed grid [0,T]
            sx = sign(x); sx(sx==0) = 1;
            omega(i) = sum(sx(1:end-1) ~= sx(2:end))*pi/T;
        else                                             % complex multiplier
            th = unwrap(angle(z));
            omega(i) = (th(end) - th(1))/T;
        end
    end
    m = sign(omega) .* floor(2*abs(omega)/Omega + 1e-6)/2;
end

% -------------------------------------------------------------------------
function [x_out, y_out] = insert_nan_at_jumps(x, y, threshold)
% Insert NaN between samples where |diff(y)| > threshold (breaks plot lines)
    x_out = x(:);
    y_out = y(:);
    jumps = find(abs(diff(y_out)) > threshold);
    for jj = flip(jumps')
        x_out = [x_out(1:jj); NaN; x_out(jj+1:end)];
        y_out = [y_out(1:jj); NaN; y_out(jj+1:end)];
    end
end
