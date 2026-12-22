%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stability Analysis (Strutt Chart) using Floquet Method + Hill matrix.
%
% Arnold-style presentation with Peters-style frequency tracking.
% phi'' + 2D*phi' + (nu_0^2 + nu_C^2*cos(Omega*psi))*phi = 0
%
% Multiplication factor m (steps of 0.5) along the diagonal nu_C^2 = nu_0^2 by
%   1) m_direct : winding number of the transition matrix over nPer periods
%                 (floor outside bubbles, round inside bubbles)
%   2) m_new    : m_direct inside bubbles, locked to last value outside
%   3) m_bubble : bubble counting (+0.5 each time a bubble opens)
%   4) m_hill   : from the Hill matrix eigenvectors (winding / zero count of
%                 the reconstructed Floquet solution, no continuation needed)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; clear; close all;

% --- Setup and Parameters ---

loadMat = 1; % Load mat-file if results with the same D are already available
SW = 0.1;    % Step width for nu_0^2 and nu_C^2 sweep
unt0 = 0;    % Lower bound for nu_0^2 (x-axis)
untC = 0;    % Lower bound for nu_C^2 (y-axis)
ob0  = 9;    % Upper bound for nu_0^2
obC  = 9;    % Upper bound for nu_C^2

nPer   = 50;    % Number of periods for the winding number (error < 1/nPer half-turns)
nT     = 2001;  % Output points per period (unwrap needs < pi phase change per step)
N_harm = 15;    % Hill truncation order (harmonics 0..N_harm, cos/sin layout)
tolBub = 1e-6;  % Tolerance for "real parts not identical" (bubble detection)

% --- Setup for Figure Saving ---
fDir = 'figureFolder'; % Folder for figures
if ~isfolder(fDir)
    mkdir(fDir)
end
fDirPeters = fullfile(fDir,'figureFolder_Arnold_Peters'); % Subfolder specific to Peters' plots
if ~isfolder(fDirPeters)
    mkdir(fDirPeters)
end
dDir = 'dataFolder'; % Folder for data
if ~isfolder(dDir)
    mkdir(dDir)
end
dDir1 = fullfile(dDir,'dataFolder_Arnold_Peters');
if ~isfolder(dDir1)
    mkdir(dDir1)
end
excelDir = fullfile(dDir,'dataFolder_Arnold_Peters_Excel');
if ~isfolder(excelDir)
    mkdir(excelDir);
end

% --- Figure & Report Formatting Setup ---
if strcmp(version('-release'), '2023a')
    pos0 = [338   144   859   517]; % Default position of R2026a
else
    pos0 = get(groot, 'DefaultFigurePosition');
end

titleOff = 0; % 1: hide titles for LaTeX report, 0: show in MATLAB
fs = 14;      % Base font size for plots
fs1 = 12;     % Secondary font size for subplot titles & legends
lw = 1.5;     % Line width

Nz    = 2;          % Number of equations in the DGL system (2nd-order ODE)
DVec  = 0.01;       % Damping coefficient D
Omega = 1;          % Normalized excitation frequency
T     = 2*pi/Omega; % Period of excitation
options = odeset('RelTol',1e-10,'AbsTol',1e-12);

for dIdx = 1:length(DVec)
    D = DVec(dIdx);

    % MAT filename
    matName  = [strrep(sprintf('STRUTTscheKarte_Arnold_Peters_Hill_D%2.1e_SW%2.1e',D,SW),'.','dot'),'.mat'];
    fileName = fullfile(dDir,matName);

    % Grid
    nu02_vals = unt0:SW:ob0;
    nuC2_vals = untC:SW:obC;
    lenNu02   = length(nu02_vals);
    lenNuC2   = length(nuC2_vals);
    lenNu     = lenNu02 * lenNuC2;
    lenNuDiag = min(lenNu02,lenNuC2);

    % Hill matrices that do not depend on the parameters (cos/sin layout)
    [G0, Dq, Kcos, nHarm] = hill_base_matrices(N_harm, Omega);

    nCol = 12;
    loaded = false;
    if exist(fileName,'file') == 2 && loadMat == 1
        S = load(fileName,'CharEx','plotwertstabil');
        if size(S.CharEx,2) == nCol
            CharEx = S.CharEx; plotwertstabil = S.plotwertstabil; loaded = true;
        end
    end

    if ~loaded
        disp(['Calculating Strutt Chart (Arnold/Peters/Hill) for D = ', num2str(D), '...']);

        buffer.Pos = 0;
        buffer.Neg = 0;

        % Columns: nu02, nuC2, Re_s1, Re_s2, Freq_s1, Freq_s2,
        %          m_direct, m_new, m_bubble, m_hill, ReHill_1, ReHill_2
        CharEx         = zeros(lenNuDiag, nCol);
        plotwertstabil = zeros(lenNu,3);
        lidx = 1;
        oidx = 0;            % index of the current diagonal point
        wasBubble = false;

        for nu_02 = nu02_vals
            for nu_C2 = nuC2_vals
                isDiag = abs(nu_C2 - nu_02) < SW/2;

                % Monodromy matrix (dense output only needed on the diagonal)
                if isDiag
                    [Monodromie, solPath] = monodromy_mathieu(nu_02, nu_C2, D, Omega, T, nT, options);
                else
                    Monodromie = monodromy_mathieu(nu_02, nu_C2, D, Omega, T, [], options);
                end

                % Characteristic multipliers
                eP = eig(Monodromie);

                % --- Characteristic exponents, m-counters and Hill (diagonal only) ---
                if isDiag
                    oidx = oidx + 1;

                    Eig.Real = 1/T * log(abs(eP));
                    Eig.Imag = 1/T * atan(imag(eP)./real(eP));

                    % continuity correction
                    [Eig,buffer] = correctImagValues(Eig,buffer);
                    PhysFreq = [Eig.ImagCorrected; Eig.ImagCorrectedNeg];

                    Eig_Re = Eig.Real;
                    [~, idx_sort] = sort(Eig.Imag,'descend');

                    % Bubble: real parts are not identical (real multipliers)
                    isBubble = abs(Eig_Re(1) - Eig_Re(2)) > tolBub;

                    % 1) Winding number of the transition matrix over nPer periods
                    m_direct = winding_m(solPath, nPer, isBubble);

                    % 2) m_direct inside bubbles, locked outside
                    if oidx == 1 || isBubble
                        m_new = m_direct;
                    else
                        m_new = CharEx(oidx-1, 8);
                    end

                    % 3) Bubble counting
                    if oidx == 1
                        m_bubble = 0;
                    elseif isBubble && ~wasBubble
                        m_bubble = CharEx(oidx-1, 9) + 0.5;
                    else
                        m_bubble = CharEx(oidx-1, 9);
                    end
                    wasBubble = isBubble;

                    % 4) Hill matrix: exponents and multiplication factor
                    [eta_H, V_H] = hill_eig_mathieu(nu_02, nu_C2, D, G0, Dq, Kcos, nHarm, Omega);
                    [m_H, ~] = hill_m_factor_cs(eta_H, V_H, N_harm, Omega);
                    central  = abs(imag(eta_H)) <= 3*Omega;        % ignore truncation edges
                    m_hill   = mode(abs(m_H(central)));
                    ReHill   = hill_real_parts(eta_H, V_H, N_harm, Omega);

                    CharEx(oidx,:) = [nu_02, nu_C2, Eig_Re(idx_sort)', PhysFreq', ...
                                      m_direct, m_new, m_bubble, m_hill, ReHill'];
                end

                % --- Stability map ---
                if max(abs(eP)) < 1
                    plotwertstabil(lidx,:) = [nu_02,nu_C2,1];
                end
                lidx = lidx + 1;
            end
        end
        CharEx = CharEx(1:oidx,:);
        plotwertstabil = plotwertstabil(any(plotwertstabil,2),:);   % remove zero rows
        save(fileName,'CharEx','plotwertstabil');
    end

    CharExTable = array2table(CharEx,'VariableNames',...
        {'nu02','nuC2','Re_s1','Re_s2','Freq_s1_norm','Freq_s2_norm', ...
         'm_direct','m_new','m_bubble','m_hill','ReHill_1','ReHill_2'});

    % --- Excel export ---
    try
        excelfilename  = strrep(fileName,'.mat','_CharExPhys.xlsx');
        excelfilename1 = strrep(excelfilename,dDir,excelDir);
        writetable(CharExTable,excelfilename1)
    catch ME
        warning(['Error during Excel export: ', ME.message]);
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Graphical Representation (Arnold/Peters + test function)
    cl = lines;
    hf = figure(dIdx);
    hf.Color = 'w';
    hf.Position = [pos0(1:2), pos0(3), 1.35*pos0(4)];

    % Diagonal parameter
    xachse = CharEx(:,1);

    % -------------------- 1) Strutt Chart ---------------------------
    h(1) = subplot(3,1,1);
    scatter(plotwertstabil(:,1),plotwertstabil(:,2),5,'filled');
    if ~titleOff
        title({'Strutt Chart for $\ddot{\phi} + 2D \dot{\phi} + (\nu^2_0 + \nu^2_C \cos(\psi))\phi = 0$'},...
            'interpreter','latex','FontSize', fs);
    end
    ylabel('Parameter $\nu_C^2$ $\rm{[-]}$','interpreter','latex','FontSize', fs);
    grid on;

    % -------------------- 2) Real parts -----------------------------
    h(2) = subplot(3,1,2);
    plot(xachse,CharEx(:,3),'LineWidth', lw, 'Color', cl(1,:), 'DisplayName', '$\sigma_1$');
    hold on;
    plot(xachse,CharEx(:,4),'LineWidth', lw, 'Color', cl(2,:), 'DisplayName', '$\sigma_2$');
    plot(xachse,CharEx(:,11),'k:', 'LineWidth', lw, 'DisplayName', 'Hill');
    plot(xachse,CharEx(:,12),'k:', 'LineWidth', lw, 'HandleVisibility', 'off');
    yline(0, 'k--', 'HandleVisibility', 'off');
    if ~titleOff
        title('Real Part (Damping) $\sigma = Re(s) = \frac{1}{T}\ln(|\mu|)$','interpreter','latex','FontSize', fs);
    end
    ylabel('Re($s_R$) = $\sigma$ $\rm{[-]}$','interpreter','latex','FontSize', fs);
    grid on;
    if ~titleOff
        legend('Location','NorthEast', 'Interpreter','latex', 'FontSize', fs1);
    end

    % -------------------- 3) Imaginary part: test function ---------
    h(3) = subplot(3,1,3);

    % Build candidate lines and omega from CharExTable
    Im_AllLine = CharExTable.Freq_s1_norm + (0:0.5:2.5).*ones(size(CharExTable.Freq_s1_norm));
    omega      = sqrt(CharExTable.nu02);

    % closest-from-below + monotone selection
    Im_m = NaN(size(omega));
    for idx = 1:length(omega)
        dIm  = Im_AllLine(idx,:) - omega(idx);   % no abs
        mask = dIm <= 0.1;                       % only from below
        Im_m(idx) = max(Im_AllLine(idx,mask));
    end

    plot(xachse, Im_m, 'LineWidth', lw, ...
        'Color', cl(1,:), 'DisplayName', '$\omega$ nearest smaller $\sqrt{\nu_c^2}$');
    hold on; grid on;
    plot(xachse,CharExTable.m_new + CharExTable.Freq_s1_norm,'LineWidth', lw, 'Color', cl(2,:),...
        'LineStyle',':','DisplayName','$\omega$ with $m$ from basis vector')
    plot(xachse,CharExTable.m_hill + CharExTable.Freq_s1_norm,'LineWidth', lw, 'Color', cl(5,:),...
        'LineStyle','-.','DisplayName','$\omega$ with $m$ from Hill matrix')
    plot(xachse, omega, 'k--', 'LineWidth', lw, 'DisplayName', '$\sqrt{\nu_c^2}$');
    if ~titleOff
        title('Imaginary Part (Frequency) $\omega = Im(s) = \frac{1}{T} (\arg(\lambda) + 2\pi m)$',...
            'interpreter','latex','FontSize', fs);
    end
    ylabel('Im($s_R$) = $\omega$ $\rm{[-]}$','interpreter','latex','FontSize', fs);
    xlabel('Parameter $\nu_0^2$ $\rm{[-]}$','interpreter','latex','FontSize', fs);
    if ~titleOff
        legend('Location','SouthEast', 'Interpreter','latex', 'FontSize', fs1);
    end

    linkaxes(h,'x')
    for idxH = 1:length(h)
        set(h(idxH),'TickLabelInterpreter','Latex','FontSize',fs1)
    end

    baseName = fullfile(fDirPeters, strrep(matName, '.mat', '_Exponents'));
    print(hf, [baseName, '.png'], '-dpng');
    print(hf, [baseName, '.eps'], '-depsc');

    % -------------------- Winding number comparison -----------------
    figW = figure('Color', 'w');
    figW.Position = [pos0(1:2), pos0(3), pos0(4)];
    plot(xachse, CharExTable.m_bubble, '-', 'LineWidth', lw, 'DisplayName', 'bubble counting'); hold on
    plot(xachse, CharExTable.m_new, '--', 'LineWidth', lw, 'DisplayName', 'Transform. matrix angles with bubbles');
    plot(xachse, CharExTable.m_direct, 'k:', 'LineWidth', lw, 'DisplayName', 'Transition matrix angles');
    plot(xachse, CharExTable.m_hill, '-.', 'LineWidth', lw, 'Color', cl(5,:), 'DisplayName', 'Hill matrix');
    grid on
    ylabel('winding number m [-]','interpreter','latex','FontSize', fs)
    xlabel('Parameter $\nu_0^2$ $\rm{[-]}$','interpreter','latex','FontSize', fs)
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs1);
    if ~titleOff
        legend('interpreter','latex','FontSize', fs1, 'Location','southeast')
    end
    wBaseName = strrep(baseName,'_Exponents','_WindingNumber');
    print(figW, [wBaseName, '.png'], '-dpng');
    print(figW, [wBaseName, '.eps'], '-depsc');
end

% =========================================================================
% AUXILIARY FUNCTIONS
% =========================================================================

function [M, solPath] = monodromy_mathieu(nu_02, nu_C2, D, Omega, T, nT, options)
% Monodromy matrix of phi'' + 2D phi' + (nu_0^2 + nu_C^2 cos(Omega t)) phi = 0.
% solPath (only if nT given): rows = time samples on [0,T], columns = Phi(:)'
x0      = eye(2);
ode_mat = @(t, x) [0, 1; -(nu_02 + nu_C2*cos(Omega*t)), -2*D] * reshape(x, 2, 2);
if isempty(nT)
    tspan = [0, T];
else
    tspan = linspace(0, T, nT);
end
[~, sol_raw] = ode45(@(t, x) reshape(ode_mat(t, x), 4, 1), tspan, reshape(x0, 4, 1), options);
M       = reshape(sol_raw(end, :), 2, 2);
solPath = sol_raw;
end

function [m, halfTurns] = winding_m(solPath, nPer, isBubble)
% Winding number of Phi(t)*v in the (phi, phi_dot) plane over nPer periods,
% v renormalised after each period. halfTurns = half-turns per period (= 2*omega/Omega).
% m = floor(halfTurns)/2 outside bubbles, round(halfTurns)/2 inside bubbles
% (inside a bubble the rotation number is locked exactly at k/2).
% solPath: transition matrix Phi(t)(:)' on [0,T]; its last row is the
% monodromy matrix M = Phi(T), which gives the start vector of the next period.
M   = reshape(solPath(end,:), 2, 2);
v   = [1; 0];
tot = 0;
for k = 1:nPer
    X   = solPath(:,1:2)*v(1) + solPath(:,3:4)*v(2);   % Phi(t)*v, Phi(:) column-major
    th  = unwrap(atan2(X(:,2), X(:,1)));
    tot = tot + (th(end) - th(1));
    v   = M*v;
    v   = v/norm(v);
end
halfTurns = abs(tot)/(nPer*pi);
if isBubble
    m = round(halfTurns)*0.5;
else
    m = floor(halfTurns + 1e-9)*0.5;
end
end

function [G0, Dq, Kcos, nHarm] = hill_base_matrices(N_harm, Omega)
% Hill matrices in cos/sin layout q = [a0; a1; b1; a2; b2; ...],
% q(t) = a0 + sum a_n cos(n Omega t) + b_n sin(n Omega t).
%   Dq   : matrix of d/dt acting on q
%   G0   : 2*Dq (from 2*eta*q')
%   Kcos : multiplication by cos(Omega t)
%   nHarm: harmonic number of each entry of q
dim   = 2*N_harm + 1;
nHarm = [0, kron(1:N_harm, [1 1])].';

Dq = zeros(dim);
for n = 1:N_harm
    ia = 2*n; ib = 2*n + 1;
    Dq(ia, ib) =  n*Omega;     % cos-coefficient of q' =  n*Omega*b_n
    Dq(ib, ia) = -n*Omega;     % sin-coefficient of q' = -n*Omega*a_n
end
G0 = 2*Dq;

Kcos = zeros(dim);
Kcos(1, 2) = 0.5;              % cos*a1*cos -> 0.5*a1 constant
Kcos(2, 1) = 1.0;              % cos*a0     -> a0*cos
for n = 1:(N_harm - 1)
    ia = 2*n; ib = 2*n + 1; ia1 = 2*(n+1); ib1 = 2*(n+1) + 1;
    Kcos(ia1, ia) = 0.5;  Kcos(ia, ia1) = 0.5;   % cos terms
    Kcos(ib1, ib) = 0.5;  Kcos(ib, ib1) = 0.5;   % sin terms
end
end

function [eta, V, A_comp] = hill_eig_mathieu(nu_02, nu_C2, D, G0, Dq, Kcos, nHarm, Omega)
% Hill eigenvalue problem for x = exp(eta t) q(t):
%   (eta^2 I + eta (G0 + 2D I) + K) q = 0,
%   K = diag(nu_0^2 - (n Omega)^2) + 2D*Dq + nu_C^2*Kcos
% solved by companion linearisation. V(1:dim,:) = q.
dim    = size(G0,1);
G      = G0 + 2*D*eye(dim);
K      = diag(nu_02 - (nHarm*Omega).^2) + 2*D*Dq + nu_C2*Kcos;
A_comp = [zeros(dim), eye(dim); -K, -G];
[V, E] = eig(A_comp);
eta    = diag(E);
end

function ReHill = hill_real_parts(eta, V, N_harm, Omega)
% Real parts of the two Floquet exponents from the Hill spectrum.
% One rung per ladder: Im(eta) in (-Omega/2, Omega/2]; among those, the two
% eigenvectors with the most centred harmonic content (best converged).
dim    = 2*N_harm + 1;
nHarm  = [0, kron(1:N_harm, [1 1])].';
W      = abs(V(1:dim,:)).^2;
W      = W ./ sum(W,1);
spread = (nHarm.' * W).';               % mean harmonic number of each eigenvector
inWin  = imag(eta) > -Omega/2 + 1e-6 & imag(eta) <= Omega/2 + 1e-6;
cand   = find(inWin);
[~, order] = sort(spread(cand));
ReHill = sort(real(eta(cand(order(1:2)))), 'descend');
end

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

function  [Eig, buffer] = correctImagValues(Eig, buffer)
% correctImagValues: makes Imag parts continuous in parameter sweep.
if nargin~= 2
    error('Two inputs expected: Eig struct and buffer struct.');
end
if max(size(Eig.Imag))~= 2 || min(size(Eig.Imag))~= 1
    error('Eig.Imag must contain the pair of imaginary parts.');
end

Eig.ImagSort = sort(Eig.Imag);
tmp    = Eig.ImagSort(2);
tmpNeg = Eig.ImagSort(1);

if ~isfield(buffer, 'Pos'), buffer.Pos = 0; end
if ~isfield(buffer, 'Neg'), buffer.Neg = 0; end

if buffer.Pos <= tmp || (abs(tmp) < 10^-5)
    Eig.ImagCorrected    = tmp;
    Eig.ImagCorrectedNeg = tmpNeg;
    buffer.Pos = 0;
    buffer.Neg = 0;
else
    Eig.ImagCorrected    = 2*buffer.Pos + tmpNeg;
    Eig.ImagCorrectedNeg = 2*buffer.Neg + tmp;
end

buffer.Pos = max(tmp,buffer.Pos);
buffer.Neg = min(tmpNeg,buffer.Neg);
end