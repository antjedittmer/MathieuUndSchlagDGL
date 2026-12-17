function hFig = fig01_FFT_amplitude(figNo, fDirOutStr, w, defaultPos, titleOff, fs, eps_vals, printSVG)
% FIG01_FFT_AMPLITUDE  FFT amplitudes of the periodic Floquet eigenvector
% of the Mathieu equation x'' + (w^2 + eps*sin(Omega*t)) x = 0.
%
%   fig01_FFT_amplitude
%   fig01_FFT_amplitude(figNo)
%   fig01_FFT_amplitude(figNo, fDirOutStr, w, defaultPos, titleOff, fs, eps_vals, printSVG)
%   hFig = fig01_FFT_amplitude(...)
%
%   All inputs are optional; [] keeps the default.
%   figNo      : figure number                                  (default 1)
%   fDirOutStr : subfolder of figureFolder for the plots        (default 'FFT_Amplitude_SVG')
%   w          : parameter w of the Mathieu equation            (default 0.3)
%   defaultPos : 1 normal figure position, 0 large layout       (default 1)
%   titleOff   : 1 no overall title, 0 with title               (default 1)
%   fs         : font size for the plots                        (default 16)
%   eps_vals   : excitation amplitudes, one subplot each        (default [0, 0.15, 0.5, 3.25, 3.8])
%   printSVG   : 1 also save as .svg (default 0: .png and .eps only)
%
%   The monodromy matrix, the characteristic exponents and the periodic
%   part of the mode with the largest imaginary part are computed by
%   FloquetSystem (same folder). Figures are saved as .png and .eps (and .svg)
%   in figureFolder/<fDirOutStr>.

% --- Optional inputs ---
if nargin < 1 || isempty(figNo),      figNo      = 1;                       end
if nargin < 2 || isempty(fDirOutStr), fDirOutStr = 'FFT_Amplitude_SVG';     end
if nargin < 3 || isempty(w),          w          = 0.3;                     end
if nargin < 4 || isempty(defaultPos), defaultPos = 1;                       end
if nargin < 5 || isempty(titleOff),   titleOff   = 1;                       end
if nargin < 6 || isempty(fs),         fs         = 16;                      end
if nargin < 7 || isempty(eps_vals),   eps_vals   = [0, 0.15, 0.5, 3.25, 3.8]; end
if nargin < 8 || isempty(printSVG),   printSVG   = 0;                       end

% --- Fixed parameters ---
Omega = 1.0;
N_FFT = 4096;                                    % samples of the periodic part over one period
optsFloquet = struct('nT', N_FFT + 1);           % grid incl. both ends -> N_FFT samples on [0, T)

if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517];              % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition');
end

% --- Setup for Figure Saving ---
fDirOut    = fullfile('figureFolder', fDirOutStr);
if ~isfolder(fDirOut), mkdir(fDirOut); end   % mkdir also creates missing parent folders

% Identical color mapping as in the harmonic participation code (m_range = -3:3)
m_range = -3:3;
colors  = lines(length(m_range));
len_eps = length(eps_vals);

if defaultPos == 1
    hFig = figure(figNo); clf(hFig);
    set(hFig, 'Units', 'pixels', 'Position', pos0);
    tiledlayout(len_eps, 1);
else
    hFig = figure(figNo); clf(hFig);
    set(hFig, 'Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 900, 950]);
end

for idx = 1:len_eps
    epsilon = eps_vals(idx);

    % --- 1.-3. Monodromy matrix, exponents and periodic part (FloquetSystem) ---
    S = FloquetSystem.mathieuUndamped(w, epsilon, Omega, optsFloquet);
    Q_t_disp = S.periodicPart(1, 1);             % mode with largest Im(eta), displacement

    % --- 4. FFT and normalisation ---
    C_raw     = fftshift(fft(Q_t_disp) / N_FFT);
    mag_C_raw = abs(C_raw(:)).';
    total_energy = sum(mag_C_raw);
    if total_energy > 1e-12
        mag_C = mag_C_raw / total_energy;        % peaks never exceed 1.0
    else
        mag_C = mag_C_raw;
    end
    m_axis = (-N_FFT/2 : N_FFT/2 - 1);

    % --- 5. Plotting ---
    if defaultPos == 1
        nexttile;
    else
        subplot(len_eps, 1, idx);
    end
    hold on;
    plot(m_axis, mag_C, 'LineWidth', 1.5, 'Color', [0.7 0.7 0.7]);

    % Local maxima, including flat peaks. findpeaks returns only the first
    % point of a flat peak. At a locked half-integer frequency (eps = 0.5,
    % 3.25) |c_0| = |c_-1| to machine precision.
    tolPk = 1e-6 * max(mag_C);
    left  = [-Inf, mag_C(1:end-1)];
    right = [mag_C(2:end), -Inf];
    isPk  = mag_C >= left - tolPk & mag_C >= right - tolPk & mag_C > 0.015;
    pks   = mag_C(isPk);
    locs  = m_axis(isPk);

    for k = 1:length(pks)
        m_val = round(locs(k));
        color_idx = find(m_range == m_val);
        if ~isempty(color_idx)
            peak_color = colors(color_idx, :);
        else
            peak_color = [0.3 0.3 0.3];
        end
        plot(locs(k), pks(k), 'o', 'MarkerFaceColor', peak_color, 'MarkerEdgeColor', 'k', ...
            'MarkerSize', 6.5, 'LineWidth', 1);

        % Text labels for strong peaks
        locsPosAdd = 0; pksPosAdd = 0.08; fs1 = 9;
        if defaultPos == 1
            locsPosAdd = -0.75; pksPosAdd = 0.2; fs1 = fs;
            if k > 1
                locsPosAdd = 0; % weitere Maxima: Text mittig ueber dem Punkt
            end
        end
        if pks(k) > 0.04
            text(locs(k) + locsPosAdd, min(pks(k), 0.8) + pksPosAdd, sprintf('$m=%d$', m_val), ...
                'HorizontalAlignment', 'center', 'FontSize', fs1, 'Interpreter', 'latex');
        end
    end

    strTitle = sprintf('$\\epsilon = %g, \\; \\omega = %g$', epsilon, w);
    if defaultPos == 1
        legend(strTitle, 'Interpreter', 'latex', 'FontSize', fs, 'Box', 'off');
    else
        title(strTitle, 'Interpreter', 'latex', 'FontSize', fs);
    end

    ylabel('$|\phi_m|$', 'Interpreter', 'latex', 'FontSize', fs);
    grid on;
    xlim([-5, 5]);
    ylim([0, 1.1]);
    set(gca, 'XTick', -5:1:5, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    if idx < len_eps
        set(gca, 'XTickLabel', []);
    end
end

xlabel('Harmonic index $m$', 'Interpreter', 'latex', 'FontSize', fs);
if ~titleOff
    sgtitle(sprintf('Harmonic Participation Spectrum for $\\omega = %g$', w), 'Interpreter', 'latex', 'FontSize', fs);
end

% --- Save ---
pngname = 'FFT_Amplitude';
print(hFig, fullfile(fDirOut, [pngname, '.png']), '-dpng');
print(hFig, fullfile(fDirOut, [pngname, '.eps']), '-depsc');
if printSVG
    print(hFig, fullfile(fDirOut, [pngname, '.svg']), '-dsvg');
end

if nargout == 0
    clear hFig
end
end