% function Frequency_Peters
% Floquet Frequency Plot for Mathieu's Equation (Figure 2 Appearance)
% Separates branches according to the integer multiple 'k' used.
%
% Based on:
% David A. Peters, Sydnie M. Lieb, Loren A. Ahaus
% "Interpretation of Floquet Eigenvalues and Eigenvectors for Periodic Systems"
% JOURNAL OF THE AMERICAN HELICOPTER SOCIETY 56, 032001 (2011)
clear; clc; close all;
% --- Setup for Figure Saving ---
fDir = 'figureFolder'; % Folder for figures
if ~isdir(fDir) %#ok<ISDIR>
    mkdir(fDir)
end
fDirPeters = fullfile(fDir,'figureFolderPeters_SVG'); % Subfolder specific to Peters' plots
if ~isdir(fDirPeters) %#ok<ISDIR>
    mkdir(fDirPeters)
end

% --- NEW: Setup for Data Saving ---
dDir = fDirPeters; %fullfile('dataFolder','dataFolderPeters'); % Folder for Excel and .mat files
if ~isdir(dDir) %#ok<ISDIR>
    mkdir(dDir)
end

% Plotting style selection
K = 'ColoredLines'; %K = 'BlackLines';
useK = strcmp(K,'BlackLines');

if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517]; % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition'); %
end

color_map = lines;
color_map = [0*ones(1,3); color_map(1:7,:);0.5*ones(1,3)];

titleOff = 1;
fs = 16; % Font size for plots
fs1 = 14;
line_style = '-';
lw = 1.5;
mPl = 0.8;
w_values = 0.3; %[0.3, 0.5, 0.7];

% -----------------------------------------------------------------------
% --- Parameters and Initialization ---
% -----------------------------------------------------------------------
Omega = 1;       % Fundamental frequency (Omega = 1 rad/s)
T = 2*pi/Omega; % Period
% Outer loop for different unperturbed frequencies (w)

for w = w_values
    w_sq = w^2;
    % --- Basis Frequency omega0 Calculation (Peters' Convention) ---
    basis_freq = mod(w, Omega);
    if basis_freq > Omega/2
        basis_freq = Omega - basis_freq;
    end
    omega0 = basis_freq;

   
    % --- NEW: Filename generation for Data ---
    % Explicitly mentions "Peters" and the value of w
    dataFileName = sprintf('Peters_Mathieu_ODE_w_%1.1f', w);
    dataFileName = strrep(dataFileName, '.', 'p'); % replaces '.' with 'p' for safety

    % Determine the range of epsilon (x-axis limit)
    if abs(w - 0.3) < 0.001
        eps_end = 5;
        eps_no = 1000; % High resolution for w=0.3
    elseif abs(w - 0.7) < 0.001
        eps_end = 3.5; % Axis limit for w=0.7 plot
        eps_no = 150;
    else % Case for w=0.5 and others
        eps_end = 3.5;
        eps_no = 150;
    end
    eps_vals = linspace(0, eps_end, eps_no)'; % Ensure column vector for table
    m_range = (-4:4); % Integer multiple range

    % Structure to hold results, organized by branch 'm'
    results_by_branch = struct();
    for m = m_range
        if m < 0
            field_name = ['m_neg_', num2str(abs(m))];
        else
            field_name = ['m_', num2str(m)];
        end
        results_by_branch.(field_name) = [];
    end

    % -----------------------------------------------------------------------
    % --- Floquet Exponent Calculation and Branch Separation ---
    % -----------------------------------------------------------------------
    x0 = eye(2); % Initial state matrix for Phi(0) = I
    for k = 1:length(eps_vals)
        epsilon = eps_vals(k);
        % The state matrix D(t) for the ODE (Eq. 1):
        % dot(x) + (w^2 + epsilon*sin(Omega*t)) * x = 0
        % State-space form (Eq. 2): d{x}/dt = [D(t)]{x}
        D_func = @(t) [0, 1; -(w_sq + epsilon*sin(t)), 0];
        % Solve for the Transition Matrix Phi(t): {x(t)}=[Phi(t)]{x(0)} (Eq. 7)
        [~, Phi_t] = ode45(@(t, x) reshape(D_func(t) * reshape(x, 2, 2), 4, 1), [0, T], reshape(x0, 4, 1));
        Phi_T = reshape(Phi_t(end, :), 2, 2);
        % Calculate Floquet Exponents: eta = log(Lambda) / T, see Eq. 8
        % [Phi(t)]=[A(t)][−exp(eta_j t)−][A(0)]^−1
        % [A(0)]^−1[Phi(T)][A(0)]=[−Lambda_j−]=[−exp(eta_j T)−]

        Lambda = eig(Phi_T);
        % Characteristic Exponent (Eq. 9)
        eta = log(Lambda) / T;
        % The **real part** of eta (Re(eta)) determines stability.
        % If Re(eta) > 0, the system is unstable (exponential growth).
        % The **imaginary part** of eta (Im(eta)) determines the frequency (mu).

        % Extract the Imaginary Part (normalized frequency, mu*Omega = Im(eta))
        % omega/Omega = Im(eta)/Omega (where Omega=1, so omega = Im(eta))
        normalized_omega = imag(eta) / Omega;

        % --- Separate and Store Branches (m) ---

        % 1. Find the basis frequency (principal value)
        % This step effectively extracts the fractional part of the frequency,
        % which corresponds to the base frequency component (omega0/Omega) (Eq. 10).
        [~,idxEig] = sort(normalized_omega);
        basis_freq_r = normalized_omega(idxEig == max(idxEig)); %only select the maximum value

        % 2. Map this base frequency to all possible branches 'm'
        % The physical frequency omega is defined by omega/Omega = m + mu.
        % Here, 'm' represents the **integer multiple** of the excitation frequency Omega.
        %
        % - **Positive m (m>0):** Frequencies omega approx m*Omega + omega_0. These branches generally increase with m.
        % - **Negative m (m<0):** Frequencies omega approx |m|*Omega - omega_0. These branches approach |m|*Omega from below (or above, depending on convention).

        % This formula reconstructs the full frequency based on the integer m and basis frequency.
        % For m >= 0: branch_freq = m*Omega + basis_freq_r.
        % For m < 0: branch_freq = |m|*Omega - basis_freq_r.
        for m = m_range
            if m >= 0
                branch_freq = m*Omega + basis_freq_r;
                field_name = ['m_', num2str(m)];
            else
                branch_freq = abs(m) *Omega - basis_freq_r;
                field_name = ['m_neg_', num2str(abs(m))];
            end
            results_by_branch.(field_name) = [results_by_branch.(field_name); branch_freq];
        end
    end

    % --- NEW: Create Table for Export ---
    % The table includes Epsilon and all calculated branches
    dataTable = table(eps_vals, 'VariableNames', {'Epsilon'});
    for m = m_range
        if m < 0
            field_name = ['m_neg_', num2str(abs(m))];
        else
            field_name = ['m_', num2str(m)];
        end
        % Add each branch as a new column in the table
        dataTable.(field_name) = results_by_branch.(field_name);
    end

    % --- NEW: Save Excel and .mat files ---
    writetable(dataTable, fullfile(dDir, [dataFileName, '.xlsx']));
    save(fullfile(dDir, [dataFileName, '.mat']), 'dataTable');

    % -----------------------------------------------------------------------
    % --- Plotting (Original Code Continues) ---
    % -----------------------------------------------------------------------
    aFig = figure;
    aFig.Position = [pos0(1:2), pos0(3), pos0(4)*mPl];
    
    hold on;
    ode_str = '$\ddot{x}(t) + (w^2 + \epsilon\sin(\Omega t)) x(t) = 0$';
    w_str = num2str(w, '%1.1f');
    %new_title = {['Frequency\,vs.\,$\epsilon$: ', ode_str], ['$w = ', w_str, '$, $\Omega = 1$\,rad/s']};
    new_title = ['Frequency: ', ode_str, ', $w = ', w_str, '$, $\Omega = 1$\,rad/s'];

    if titleOff == 0
        title(new_title, 'FontSize', fs, 'Interpreter', 'latex');
    end
    xlabel('Amplification factor $\epsilon$', 'FontSize', fs, 'Interpreter', 'latex'); %Multiplier of periodic coefficient 

    ylabel('Frequency $\omega/\Omega$', 'FontSize', fs, 'Interpreter', 'latex');
    idx = 1;
    for m = m_range
      
        if m >= 0
            field_name = ['m_', num2str(m)];
            freq_normalized = omega0/Omega + m;
            freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, freq_normalized);
        elseif m < 0
            m_abs = abs(m);
            field_name = ['m_neg_', num2str(abs(m))];
            freq_normalized = m_abs - omega0/Omega;
            freq_str = sprintf('$\\omega(m=%+d)/\\Omega \\approx %.1f$', m, freq_normalized);
        end

        y_data = results_by_branch.(field_name);
        current_color = color_map(idx, :);
        if useK == 1
            plot(eps_vals, y_data, line_style, 'Color','k', 'MarkerSize', 8, 'DisplayName', freq_str,'LineWidth', lw);
        else
            plot(eps_vals, y_data, line_style, 'Color', current_color, 'MarkerSize', 8, 'DisplayName', freq_str,'LineWidth', lw);
        end
        idx = idx + 1;
    end
    grid on;
    set(gca, 'TickLabelInterpreter', 'latex','FontSize', fs);
    if ~useK && ~titleOff
        %legend('Location', 'southoutside', 'Interpreter', 'latex','NumColumns',3,'FontSize', 11);
        legend('Location', 'northeastoutside', 'Interpreter', 'latex','FontSize', fs);
    end

    % --- Branch Label Annotations (Original Code) ---
    hold on;
    negY = 0.1;
    text(0.02, 0.08 + 0.05, '[+0]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 0.55-0.05, '[-1]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 1.08+ 0.05, '[+1]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 1.55-0.05, '[-2]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 2.08+ 0.05, '[+2]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 2.55-0.05, '[-3]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 3.08+ 0.05, '[+3]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(0.02, 3.55-0.05, '[-4]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(1.2, 0.35 -  negY, '[-1/+0]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(1.2, 1.35-  negY, '[-2/+1]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(1.2, 2.35-  negY, '[-3/+2]', 'FontSize', fs1 , 'Interpreter', 'latex');
    text(1.2, 3.35-  negY, '[-4/+3]', 'FontSize', fs1 , 'Interpreter', 'latex');
    if abs(w - 0.3) < 0.001
        text(4.0, 0.20, '[+0]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(4.0, 1.20, '[-1/+1]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(4.0, 2.20, '[-2/+2]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(4.0, 3.20, '[-3/+3]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(4.0, 4.20, '[-4/+4]', 'FontSize', fs1 , 'Interpreter', 'latex');
    elseif abs(w - 0.7) < 0.001
        text(3.0, 0.20, '[+0]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(3.0, 1.20, '[-1/+1]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(3.0, 2.20, '[-2/+2]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(3.0, 3.20, '[-3/+3]', 'FontSize', fs1 , 'Interpreter', 'latex');
        text(3.0, 4.20, '[-4/+4]', 'FontSize', fs1 , 'Interpreter', 'latex');
    end

set(gca,'Ylim', [-0.01,max(m)+0.501]);
   % Filename generation for saving the plot
    pngname = strrep(sprintf('PetersFrequency%s_w%1.1f',K,w),'.','dot');
    pngfile = fullfile(fDirPeters,[pngname,'.png']);
    %print(pngfile, '-dpng')

    pngfile = strrep(pngfile,'png','svg');
    print(pngfile, '-dsvg');

    pngfile = strrep(pngfile,'svg','eps');
    print(pngfile, '-depsc');

end