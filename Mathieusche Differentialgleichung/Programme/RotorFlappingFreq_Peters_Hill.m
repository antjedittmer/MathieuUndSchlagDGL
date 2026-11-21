% Damped Flapping Frequency Plot using Hill's Matrix (Peters' full flapping coefficients)
clear; clc; close all;

% --- Setup for Figure Saving ---
fDir = 'figureFolder'; % Folder for figures
if ~isfolder(fDir)
    mkdir(fDir);
end
fDirHill = fullfile(fDir, 'figureFolderHill'); % Subfolder specific to Hill matrix plots
if ~isfolder(fDirHill)
    mkdir(fDirHill);
end

% --- Parameters ---
p_sq = 1.0^2;
gamma_list = [12.0, 9.6];
Omega = 1;
mu_no = 1100;
N_harm = 10; % Number of Fourier harmonics (-N_harm : +N_harm)

harmonics = -N_harm:N_harm;
M = length(harmonics);
N_shift = kron(diag(1i * harmonics * Omega), eye(2));

for g_val = gamma_list
    gamma = g_val;
    fprintf('Processing gamma = %.1f using Hill matrix (N = %d)...\n', gamma, N_harm);
    
    % Define range based on paper figures
    if gamma == 12.0
        mu_end = 3;
        m_range = (-4:4);
    else
        mu_end = 2;
        m_range = (-3:3);
    end
    mu_vals = linspace(0, mu_end, mu_no);

    results_by_branch = struct();
    for m = m_range
        fname = matlab.lang.makeValidName(['m_' num2str(m)]);
        results_by_branch.(fname) = zeros(length(mu_vals), 2);
    end

    for k = 1:length(mu_vals)
        mu = mu_vals(k);

        % Complex Fourier blocks D_k of D(t) = sum_{k=-2}^2 D_k * exp(i*k*Omega*t)
        % C(t) = (gamma/8)*(1 + (4*mu/3)*sin(t))
        % K(t) = p^2 + (gamma/8)*((4*mu/3)*cos(t) + mu^2*sin(2*t))
        D0  = [0, 1; -p_sq, -gamma/8];
        D1  = [0, 0; -(gamma*mu)/12, 1i*(gamma*mu)/12];
        Dm1 = conj(D1);
        D2  = [0, 0; 1i*(gamma*mu^2)/16, 0];
        Dm2 = conj(D2);

        % Assemble 2*(2N+1) x 2*(2N+1) Block-Toeplitz Hill Matrix
        D_H = kron(eye(M), D0) ...
            + kron(diag(ones(M-1, 1), -1), D1) ...
            + kron(diag(ones(M-1, 1),  1), Dm1) ...
            + kron(diag(ones(M-2, 1), -2), D2) ...
            + kron(diag(ones(M-2, 1),  2), Dm2);

        H = D_H - N_shift;

        % Eigenvalues of Hill Matrix directly give characteristic exponents eta
        eta_all = eig(H);

        % Extract fundamental basis frequency with smallest |Im(eta)| in [0, Omega/2]
        [~, idx_sort] = sort(abs(imag(eta_all)));
        basis_freq = abs(imag(eta_all(idx_sort(1)))) / Omega;

        for m = m_range
            % Peters' branch convention
            branch_freq = abs(m + basis_freq);
            if m < 0
                branch_freq = abs(abs(m) - basis_freq);
            end

            fname = matlab.lang.makeValidName(['m_' num2str(m)]);
            results_by_branch.(fname)(k, :) = [mu, branch_freq];
        end
    end

    % --- Plotting ---
    aFig = figure('Color', 'w', 'Name', sprintf('Hill Matrix Gamma %.1f', gamma));
    pos0 = get(0, 'defaultFigurePosition');
    aFig.Position = [pos0(1:2), 1.4*pos0(3), pos0(4)];
    hold on;

    % Define the color map: first 7 from 'lines', then black, then gray
    base_colors = lines(7);
    color_map = [base_colors; 0 0 0; 0.5 0.5 0.5];
    if length(m_range) > size(color_map, 1)
        color_map = lines(length(m_range));
    end

    for i = 1:length(m_range)
        m = m_range(i);
        fname = matlab.lang.makeValidName(['m_' num2str(m)]);
        data = results_by_branch.(fname);
        plot(data(:,1), data(:,2), '.', 'Color', color_map(i,:), 'MarkerSize', 6, ...
            'DisplayName', sprintf('m = %+d', m));
    end

    % Finalizing plot
    title(['Frequency branches (Hill Matrix), rotor blade flapping, $p=1.0, \gamma=' num2str(gamma) '$'], ...
        'Interpreter', 'latex', 'FontSize', 14);
    xlabel('$\mu$', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Frequency $\omega/\Omega$', 'Interpreter', 'latex', 'FontSize', 12);
    grid on; box on;
    legend('Location', 'northeastoutside', 'Interpreter', 'latex');

    if gamma == 12.0
        axis([0 3 0 4.5]);
        text(0.07, 3.8, '[-4]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 3.3, '[+3]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.54, 3.8, '[-4/+3]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 2.8, '[-3]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 2.3, '[+2]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.54, 2.8, '[-3/+2]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 1.8, '[-2]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 1.3, '[+1]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.54, 1.8, '[-2/+1]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 0.8, '[-1]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.07, 0.3, '[+0]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.54, 0.8, '[-1/+0]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(2.7, 4.3, '[-4/+4]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(2.7, 3.3, '[-3/+3]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(2.7, 2.3, '[-2/+2]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(2.7, 1.3, '[-1/+1]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(2.7, 0.3, '[+0]', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
    elseif abs(gamma - 9.6) < 1e-6
        axis([0 2 0 3.5]);
        text(1.4, 3.2, '$[-3/+3]$', 'Interpreter', 'latex', 'FontSize', 14, 'FontWeight', 'bold');
        text(1.4, 2.2, '$[-2/+2]$', 'Interpreter', 'latex', 'FontSize', 14, 'FontWeight', 'bold');
        text(1.4, 1.2, '$[-1/+1]$', 'Interpreter', 'latex', 'FontSize', 14, 'FontWeight', 'bold');
        text(0.4, 0.2, '$[+0]$', 'Interpreter', 'latex', 'FontSize', 14, 'FontWeight', 'bold');
        text(0.6, 0.80, '$[-1]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.4, 1.22, '$[+1]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.6, 1.80, '$[-2]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.4, 2.22, '$[+2]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.6, 2.80, '$[-3]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
        text(0.4, 3.22, '$[+3]$', 'Interpreter', 'latex', 'FontSize', 12, 'FontWeight', 'bold');
    end

    % --- File Naming and Saving ---
    gStr = strrep(num2str(gamma), '.', 'p');
    pngname = sprintf('HillRotorFlapping_p1p0_gamma%s', gStr);
    pngfile = fullfile(fDirHill, [pngname, '.png']);
    print(pngfile, '-dpng');
end