% Side-by-Side Comparison of Harmonic Modal Participation for Rotor-Blade Flapping
% Compares:
%   Left  (Subplot 1): Floquet Transition Matrix (ode45 + FFT) [RotorbladeHarmonic_Peters]
%   Right (Subplot 2): Hill's Harmonic-Balance Matrix             [RotorbladeHarmonic_Hill]
% Covers gamma = 12.0 and gamma = 9.6
clear; clc; close all;

% --- Setup for Saving ---
fDir = 'figureFolder';
if ~isfolder(fDir)
    mkdir(fDir);
end
fDirComp = fullfile(fDir, 'figureFolderComparison');
if ~isfolder(fDirComp)
    mkdir(fDirComp);
end

dDir = 'dataFolder';
if ~isfolder(dDir)
    mkdir(dDir);
end

% --- Global Parameters ---
p_sq    = 1.0^2;
p       = 1.0;
Omega   = 1;
T       = 2*pi / Omega;
mu_no   = 400;
m_range = -4:4;
N_fft   = 1024;

% Hill Matrix Truncation Order (-N_harm : +N_harm)
N_harm    = 16;
harmonics = -N_harm:N_harm;
M         = length(harmonics);
N_shift   = kron(diag(1i * harmonics * Omega), eye(2));

% Indices of central harmonics (-4:+4) used to reject truncation-edge modes
center_mask = false(2 * M, 1);
for n_c = -4:4
    idx_c = find(harmonics == n_c, 1);
    center_mask(2*idx_c - 1 : 2*idx_c) = true;
end

% Map m_range indices directly into the displacement entries (odd rows) of Hill eigenvectors
disp_idx_m = zeros(size(m_range));
for i = 1:length(m_range)
    h_idx = find(harmonics == m_range(i), 1);
    disp_idx_m(i) = 2 * h_idx - 1;
end

% --- Array of Gamma values to process ---
gamma_list = [12.0, 9.6];

for g_idx = 1:length(gamma_list)
    gamma = gamma_list(g_idx);
    fprintf('Processing Side-by-Side Comparison for gamma = %.1f...\n', gamma);

    % Set advance-ratio range matching Peters' figures (3.0 for 12.0, 2.0 for 9.6)
    if abs(gamma - 12.0) < 1e-6
        mu_end = 3.0;
    else
        mu_end = 2.0;
    end
    mu_vals = linspace(0, mu_end, mu_no);

    part_floquet = zeros(length(mu_vals), length(m_range));
    part_hill    = zeros(length(mu_vals), length(m_range));

    t_fft        = linspace(0, T, N_fft + 1);
    t_fft(end)   = [];
    freq_indices = (-N_fft/2 : N_fft/2 - 1);
    freqs        = freq_indices / T;

    % --- Main Loop over advance ratio (mu) ---
    for k = 1:length(mu_vals)
        mu = mu_vals(k);

        if k == 1
            eta_prev_floquet = -p * gamma;
            eta_prev_hill    = -p * gamma;
        end

        % =================================================================
        % METHOD 1: Floquet Transition Matrix (ode45 + FFT)
        % =================================================================
        D_func = @(t) [0, 1;
            -( p_sq + (gamma/8)*( (4*mu/3)*cos(t) + (mu^2)*sin(2*t) ) ), ...
            -( (gamma/8)*(1 + (4*mu/3)*sin(t)) )];

        x0      = eye(2);
        rhs     = @(t, x) reshape(D_func(t) * reshape(x, 2, 2), 4, 1);
        opts    = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
        sol_ode = ode45(rhs, [0, T], reshape(x0, 4, 1), opts);

        Phi_T = reshape(deval(sol_ode, T), 2, 2);
        [V_F, L_F] = eig(Phi_T);
        eta_all_F  = log(diag(L_F)) / T;

        % Match real-axis split tracking convention so both methods track identical branch
        imag_F = imag(eta_all_F) / Omega;
        real_split_F = find(abs(imag_F) < 1e-6 & real(eta_all_F) <= (-gamma/16 + 1e-6));
        if ~isempty(real_split_F)
            [~, sub_F] = min(real(eta_all_F(real_split_F)));
            mode_idx_F = real_split_F(sub_F);
        else
            [~, mode_idx_F] = min(abs(eta_all_F - eta_prev_floquet));
        end

        eta_mode_F       = eta_all_F(mode_idx_F);
        v_mode_F         = V_F(:, mode_idx_F);
        eta_prev_floquet = eta_mode_F;

        A_t_disp = zeros(N_fft, 1);
        for j = 1:N_fft
            Phi_t       = reshape(deval(sol_ode, t_fft(j)), 2, 2);
            modulator   = Phi_t * v_mode_F * exp(-eta_mode_F * t_fft(j));
            A_t_disp(j) = modulator(1);
        end

        C_coeffs = fftshift(fft(A_t_disp) / N_fft);
        raw_F = zeros(size(m_range));
        for i = 1:length(m_range)
            target_freq = m_range(i) * (1/T);
            [~, idx]    = min(abs(freqs - target_freq));
            raw_F(i)    = abs(C_coeffs(idx));
        end

        if sum(raw_F) > 1e-12
            part_floquet(k, :) = raw_F / sum(raw_F);
        end

        % =================================================================
        % METHOD 2: Hill's Harmonic-Balance Matrix
        % =================================================================
        D0  = [0, 1; -p_sq, -gamma/8];
        D1  = [0, 0; -(gamma*mu)/12, 1i*(gamma*mu)/12];
        Dm1 = conj(D1);
        D2  = [0, 0; 1i*(gamma*mu^2)/16, 0];
        Dm2 = conj(D2);

        D_H = kron(eye(M), D0) ...
            + kron(diag(ones(M-1, 1), -1), D1) ...
            + kron(diag(ones(M-1, 1),  1), Dm1) ...
            + kron(diag(ones(M-2, 1), -2), D2) ...
            + kron(diag(ones(M-2, 1),  2), Dm2);

        H = D_H - N_shift;

        [V_H, D_H_eig] = eig(H);
        eta_all_H      = diag(D_H_eig);

        imag_H        = imag(eta_all_H) / Omega;
        center_energy = sum(abs(V_H(center_mask, :)).^2, 1).' ./ sum(abs(V_H).^2, 1).';
        valid_idx_H   = find(imag_H >= -1e-6 & imag_H <= (Omega/2 + 1e-6) & center_energy > 0.5);

        real_split_H = valid_idx_H(abs(imag_H(valid_idx_H)) < 1e-6 & real(eta_all_H(valid_idx_H)) <= (-gamma/16 + 1e-6));
        if ~isempty(real_split_H)
            [~, sub_H] = min(real(eta_all_H(real_split_H)));
            mode_idx_H = real_split_H(sub_H);
        else
            [~, sub_H] = min(abs(eta_all_H(valid_idx_H) - eta_prev_hill));
            mode_idx_H = valid_idx_H(sub_H);
        end

        eta_mode_H    = eta_all_H(mode_idx_H);
        v_mode_H      = V_H(:, mode_idx_H);
        eta_prev_hill = eta_mode_H;

        raw_H = abs(v_mode_H(disp_idx_m)).';
        if sum(raw_H) > 1e-12
            part_hill(k, :) = raw_H / sum(raw_H);
        end
    end

    max_diff = max(abs(part_floquet(:) - part_hill(:)));
    fprintf('  Max absolute difference (Floquet vs Hill) for gamma = %.1f: %.3e\n', gamma, max_diff);

    % =====================================================================
    % Side-by-Side Plotting (1x2 Subplots)
    % =====================================================================
    fig = figure('Color', 'w', 'Position', [50 100 1650 620]);
    color_map = lines(length(m_range));
    color_map = [color_map(1:7,:); 0 0 0; 0.5 0.5 0.5];
    jump_threshold = 0.2;

    methods_data   = {part_floquet, part_hill};
    methods_titles = {
        sprintf('Floquet + FFT ($\\texttt{ode45}$): $p=1.0, \\gamma=%.1f$', gamma), ...
        sprintf('Hill Matrix ($N=%d$): $p=1.0, \\gamma=%.1f$', N_harm, gamma)
    };

    for s = 1:2
        ax = subplot(1, 2, s);
        hold(ax, 'on');
        part_mat = methods_data{s};

        for i = 1:length(m_range)
            phi_for_m = part_mat(:, i);
            big_jumps = find(abs(diff(phi_for_m)) > jump_threshold);
            mu_nan  = mu_vals(:);
            phi_nan = phi_for_m(:);
            for jj = flip(big_jumps')
                mu_nan  = [mu_nan(1:jj);  NaN; mu_nan(jj+1:end)];
                phi_nan = [phi_nan(1:jj); NaN; phi_nan(jj+1:end)];
            end

            plot(ax, mu_nan, phi_nan, '-', 'Color', color_map(i,:), 'LineWidth', 2, ...
                'DisplayName', sprintf('$m = %+d$', m_range(i)));
        end

        % Apply Gamma-Specific Branch Labels
        if abs(gamma - 12.0) < 1e-6
            text(ax, 1.51, 0.05, '$[-4/+4]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.22, 0.09, '$[-3/+3]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.19, 0.15, '$[-2/+2]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.60, 0.20, '$[-1/+1]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 0.15, 0.26, '$[+0]$',    'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 0.60, 0.03, '$[-4/+3]$', 'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.50, 0.07, '$[-3/+2]$', 'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.50, 0.20, '$[-2/+1]$', 'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.60, 0.31, '$[-1/+0]$', 'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.21, 0.46, '$[-1]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
        elseif abs(gamma - 9.6) < 1e-6
            text(ax, 1.50, 0.04,  '$[-4/+4]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.40, 0.08,  '$[-3/+3]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.70, 0.17,  '$[-2/+2]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.50, 0.23,  '$[-1/+1]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 0.40, 0.20,  '$[+0]$',    'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 1.75, 0.125, '$[+0]$',    'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
            text(ax, 0.55, 0.45,  '$[-1]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.70, 0.23,  '$[+1]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.30, 0.07,  '$[+1]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.60, 0.14,  '$[-2]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
            text(ax, 0.70, 0.09,  '$[+2]$',    'Interpreter', 'latex', 'FontSize', 11, 'FontWeight', 'bold');
        end

        title(ax, methods_titles{s}, 'Interpreter', 'latex', 'FontSize', 13);
        xlabel(ax, '$\mu$', 'Interpreter', 'latex', 'FontSize', 12);
        ylabel(ax, 'Modal Participation $\phi_m$', 'Interpreter', 'latex', 'FontSize', 12);
        grid(ax, 'on');
        box(ax, 'on');
        axis(ax, [0 mu_end 0 0.5]);
        set(ax, 'TickLabelInterpreter', 'latex');

        if s == 2
            legend(ax, 'Location', 'northeastoutside', 'Interpreter', 'latex', 'FontSize', 10);
        end
    end

    sgtitle(sprintf('Side-by-Side Comparison: Floquet vs. Hill Matrix ($\\gamma = %.1f$, Max Diff $= %.2e$)', ...
        gamma, max_diff), 'Interpreter', 'latex', 'FontSize', 15);

    % --- File Naming and Saving ---
    gStr = strrep(num2str(gamma), '.', 'p');
    pngname = sprintf('Compare_Floquet_vs_Hill_gamma%s', gStr);

    print(fig, fullfile(fDirComp, [pngname, '.png']), '-dpng', '-r300');

    % Save Combined Data (.xlsx with two sheets and .mat)
    idx_col = (0:length(mu_vals)-1)';
    writematrix([idx_col, mu_vals(:), part_floquet], fullfile(dDir, [pngname, '.xlsx']), 'Sheet', 'Floquet_FFT');
    writematrix([idx_col, mu_vals(:), part_hill],    fullfile(dDir, [pngname, '.xlsx']), 'Sheet', 'Hill_Matrix');
    save(fullfile(dDir, [pngname, '.mat']), 'mu_vals', 'part_floquet', 'part_hill', 'm_range', 'max_diff');

    fprintf('Done with gamma = %.1f\n\n', gamma);
end