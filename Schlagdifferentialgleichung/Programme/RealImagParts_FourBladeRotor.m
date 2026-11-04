clc;
clearvars;
close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Four-bladed rotor: parameters from the slide
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Auswahl = 3;
Blatt = 4;
AnzGl = 2*Blatt;

gamma = 8.5;
d4 = 0.116;
d3 = 0.187;
d2 = 0.338;
ebeta = 0.15;
nu0 = 1.117;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Advance ratio and cache settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SW = 0.01;
MuMin = 0;

MuMaxList = [1 5 10];

% 1: Load an existing cache; calculate if no matching cache exists.
% 0: Always recalculate and overwrite the matching cache.
loadData = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Folders relative to this saved script
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
scriptFolder = fileparts(mfilename('fullpath'));

if isempty(scriptFolder)
    scriptFolder = pwd;
end

mat_files = fullfile(scriptFolder, 'mat_files');
svg_files = fullfile(scriptFolder, 'svg_files');

if ~isfolder(mat_files)
    mkdir(mat_files);
end

if ~isfolder(svg_files)
    mkdir(svg_files);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Integration interval and solver settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
t0 = 0;
T = 2*pi;

Diagonal = eye(AnzGl);

options2 = odeset( ...
    'RelTol', 1e-10, ...
    'AbsTol', 1e-12, ...
    'MaxStep', 1e-3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Approximation-mode indices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
idxCC = [1 2 3 5 6 7];
idxDiff = [4 8];

idxHigh = [1 6];
idxColl = [2 5];
idxLow = [3 4];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Loop over MuMax = 1, 5, 10
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for iMuMax = 1:numel(MuMaxList)

    MuMax = MuMaxList(iMuMax);

    mu_paramVec = MuMin:SW:MuMax;
    nMu = numel(mu_paramVec);

    fprintf('\n=================================================\n');
    fprintf('Processing MuMax = %g\n', MuMax);
    fprintf('=================================================\n');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Cache filename
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    cacheStem = sprintf( ...
        ['workspaceFourBlade_gamma%g_d2%g_d3%g_d4%g_', ...
         'ebeta%g_nu0%g_Blatt%d_mu%2.1f_sw%2.2f'], ...
        gamma, d2, d3, d4, ebeta, nu0, Blatt, MuMax, SW);

    matname = [strrep(cacheStem, '.', 'dot'), '.mat'];

    filenameFourBlade = fullfile(mat_files, matname);

    fprintf('Cache file:\n%s\n', filenameFourBlade);
    fprintf('Cache exists = %d\n', isfile(filenameFourBlade));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Load cached results if available and compatible
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    cacheLoaded = false;

    if loadData == 1 && isfile(filenameFourBlade)

        requiredFields = { ...
            'mu_paramVec', ...
            'CharMult', ...
            'CharExRe', ...
            'CharExImRaw', ...
            'sigmaExactUpper', ...
            'sigmaExactLower', ...
            'nuExact', ...
            'cond_A', ...
            'lambdaApprox', ...
            'lambdaDiff'};

        fileInfo = whos('-file', filenameFourBlade);
        availableFields = {fileInfo.name};

        if all(ismember(requiredFields, availableFields))

            % Load into a structure to avoid overwriting settings.
            S = load(filenameFourBlade, requiredFields{:});

            cacheCompatible = ...
                numel(S.mu_paramVec) == nMu && ...
                isequal(size(S.CharMult), [nMu AnzGl]) && ...
                isequal(size(S.CharExRe), [nMu AnzGl]) && ...
                isequal(size(S.CharExImRaw), [nMu AnzGl]) && ...
                isequal(size(S.lambdaApprox), [nMu 6]) && ...
                isequal(size(S.lambdaDiff), [nMu 2]) && ...
                numel(S.sigmaExactUpper) == nMu && ...
                numel(S.sigmaExactLower) == nMu && ...
                numel(S.nuExact) == nMu && ...
                numel(S.cond_A) == nMu;

            if cacheCompatible
                cacheCompatible = all( ...
                    abs(S.mu_paramVec(:) - mu_paramVec(:)) ...
                    < 1e-12);
            end

            if cacheCompatible

                CharMult = S.CharMult;
                CharExRe = S.CharExRe;
                CharExImRaw = S.CharExImRaw;

                sigmaExactUpper = S.sigmaExactUpper(:);
                sigmaExactLower = S.sigmaExactLower(:);
                nuExact = S.nuExact(:);
                cond_A = S.cond_A(:);

                lambdaApprox = S.lambdaApprox;
                lambdaDiff = S.lambdaDiff;

                cacheLoaded = true;

                fprintf( ...
                    'Loaded cached results. Calculation skipped.\n');

            else
                fprintf( ...
                    'Cache dimensions/grid do not match. Recalculating.\n');
            end

            clear S;

        else
            fprintf( ...
                'Cache is missing required variables. Recalculating.\n');
        end

    elseif loadData == 1

        fprintf('No matching cache found. Calculating results.\n');

    else

        fprintf('loadData = 0. Recalculating results.\n');

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Calculate if no compatible cache was loaded
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if ~cacheLoaded

        assert(exist('SchlagDGL', 'file') ~= 0, ...
            ['SchlagDGL.m was not found. Keep it in the same ', ...
             'folder as this script or add it to the MATLAB path.']);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Storage
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        CharMult = complex(zeros(nMu, AnzGl));

        CharExRe = zeros(nMu, AnzGl);
        CharExImRaw = zeros(nMu, AnzGl);

        sigmaExactUpper = zeros(nMu, 1);
        sigmaExactLower = zeros(nMu, 1);
        nuExact = zeros(nMu, 1);
        cond_A = zeros(nMu, 1);

        lambdaApprox = complex(zeros(nMu, 6));
        lambdaDiff = complex(zeros(nMu, 2));

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Initialisation of approximation-mode tracking
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        [~, A0] = SchlagDGL( ...
            0, zeros(AnzGl, 1), ...
            gamma, d2, d3, d4, ...
            0, ebeta, nu0, Blatt);

        [V0, L0] = eig(A0(idxCC, idxCC));

        lambda0 = diag(L0);

        [~, order] = sort(imag(lambda0));

        previousLambda = lambda0(order);
        previousModes = normalizeColumns(V0(:, order));

        % All possible one-to-one assignments for six modes.
        P = perms(1:6);

        rowIndices = repmat(1:6, size(P, 1), 1);

        assignmentIndices = sub2ind( ...
            [6 6], rowIndices, P);

        Naverage = 64;

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Calculation
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        for idx = 1:nMu

            mu_param = mu_paramVec(idx);

            %------------------------------------------------------
            % Monodromy matrix
            %------------------------------------------------------
            Monodromie = zeros(AnzGl);

            for k = 1:AnzGl

                sol = ode45( ...
                    @(psi, x) SchlagDGL( ...
                        psi, x, gamma, d2, d3, d4, ...
                        mu_param, ebeta, nu0, Blatt), ...
                    [t0 T], ...
                    Diagonal(:, k), ...
                    options2);

                Monodromie(:, k) = deval(sol, T);
            end

            cond_A(idx) = cond(Monodromie);

            %------------------------------------------------------
            % Characteristic multipliers
            %------------------------------------------------------
            charMult = eig(Monodromie);

            if any(~isfinite(charMult)) || ...
                    any(abs(charMult) < 1e-14)

                error( ...
                    ['Unresolved multiplier at mu = %.4f. ', ...
                     'Results for this range have not been saved.'], ...
                    mu_param);
            end

            CharMult(idx, :) = charMult.';

            %------------------------------------------------------
            % Real parts
            %------------------------------------------------------
            sigma = log(abs(charMult))/T;

            CharExRe(idx, :) = sigma.';

            sigmaExactUpper(idx) = max(sigma);
            sigmaExactLower(idx) = min(sigma);

            %------------------------------------------------------
            % Imaginary parts: original principal-value convention
            %------------------------------------------------------
            nuPrincipal = angle(charMult)/T;

            CharExImRaw(idx, :) = nuPrincipal.';

            nuExact(idx) = 1 + max(abs(nuPrincipal));

            %------------------------------------------------------
            % Constant-coefficient approximation
            %------------------------------------------------------
            Amean = zeros(AnzGl);

            for j = 0:Naverage-1

                psi = j*T/Naverage;

                [~, Atemp] = SchlagDGL( ...
                    psi, zeros(AnzGl, 1), ...
                    gamma, d2, d3, d4, ...
                    mu_param, ebeta, nu0, Blatt);

                Amean = Amean + Atemp/Naverage;
            end

            %------------------------------------------------------
            % Collective/cyclic approximation modes
            %------------------------------------------------------
            [V, L] = eig(Amean(idxCC, idxCC));

            currentLambda = diag(L);
            V = normalizeColumns(V);

            overlap = min(1, abs(previousModes'*V).^2);

            cost = ...
                abs(previousLambda - currentLambda.').^2 ...
                + 0.02*(1 - overlap);

            totalCost = sum(cost(assignmentIndices), 2);

            [~, best] = min(totalCost);

            chosen = P(best, :).';

            currentLambda = currentLambda(chosen);
            V = V(:, chosen);

            lambdaApprox(idx, :) = currentLambda.';

            previousLambda = currentLambda;
            previousModes = V;

            %------------------------------------------------------
            % Differential approximation modes
            %------------------------------------------------------
            ld = eig(Amean(idxDiff, idxDiff));

            [~, orderDiff] = sort(imag(ld));

            lambdaDiff(idx, :) = ld(orderDiff).';

            %------------------------------------------------------
            % Progress
            %------------------------------------------------------
            if mod(idx-1, 10) == 0 || idx == nMu

                fprintf('MuMax = %g: mu = %.2f (%d/%d)\n', ...
                    MuMax, mu_param, idx, nMu);
            end
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Save completed calculation
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        save(filenameFourBlade, ...
            'mu_paramVec', 'nMu', ...
            'CharMult', 'CharExRe', 'CharExImRaw', ...
            'sigmaExactUpper', 'sigmaExactLower', ...
            'nuExact', 'cond_A', ...
            'lambdaApprox', 'lambdaDiff', ...
            'idxHigh', 'idxColl', 'idxLow', ...
            'gamma', 'd2', 'd3', 'd4', ...
            'ebeta', 'nu0', 'Blatt', ...
            'MuMin', 'MuMax', 'SW', 'T', ...
            '-mat');

        fprintf('Saved cached results to:\n%s\n', filenameFourBlade);

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Approximation curves
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    sigmaColl = real(lambdaApprox(:, idxColl));
    sigmaHigh = real(lambdaApprox(:, idxHigh));
    sigmaLow = real(lambdaApprox(:, idxLow));
    sigmaDiff = real(lambdaDiff(:, 2));

    nuColl = abs(imag(lambdaApprox(:, idxColl)));
    nuHigh = abs(imag(lambdaApprox(:, idxHigh))) - 1;
    nuLow = abs(imag(lambdaApprox(:, idxLow))) + 1;
    nuDiff = abs(imag(lambdaDiff(:, 2)));

    muPlot = mu_paramVec(:);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Clean x-axis settings
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    numXTicks = 11;

    xTicks = linspace(MuMin, MuMax, numXTicks);

    % [0,1] -> 0.1 spacing
    % [0,5] -> 0.5 spacing
    % [0,10] -> 1.0 spacing
    xTickLabels = compose('%.1f', xTicks);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Figure settings
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    cExact = [0.00 0.00 0.55];
    cColl = [0.00 0.40 0.00];
    cHigh = [0.90 0.20 0.05];
    cLow = [0.70 0.00 0.60];
    cDiff = [0.95 0.60 0.00];

    fig = figure( ...
        'Color', 'w', ...
        'Name', sprintf( ...
            'Characteristic exponents, MuMax = %g', MuMax), ...
        'NumberTitle', 'off', ...
        'Position', [150 100 950 740]);

    tl = tiledlayout(fig, 2, 1, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Real parts
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ax1 = nexttile(tl);

    hold(ax1, 'on');
    box(ax1, 'on');

    plot(ax1, muPlot, sigmaColl, ...
        '--', 'Color', cColl, 'LineWidth', 1.2);

    plot(ax1, muPlot, sigmaHigh, ...
        '-.', 'Color', cHigh, 'LineWidth', 1.2);

    plot(ax1, muPlot, sigmaLow, ...
        '--', 'Color', cLow, 'LineWidth', 1.2);

    plot(ax1, muPlot, sigmaDiff, ...
        ':', 'Color', cDiff, 'LineWidth', 1.5);

    plot(ax1, muPlot, sigmaExactUpper, ...
        '-', 'Color', cExact, 'LineWidth', 1.8);

    plot(ax1, muPlot, sigmaExactLower, ...
        '-', 'Color', cExact, 'LineWidth', 1.8);

    ylabel(ax1, 'Real part \sigma [-]', ...
        'Interpreter', 'tex', ...
        'FontSize', 15, ...
        'FontWeight', 'bold');

    title(ax1, sprintf('\\mu_{max} = %g', MuMax), ...
        'Interpreter', 'tex', ...
        'FontSize', 13);

    set(ax1, ...
        'XLim', [MuMin MuMax], ...
        'XTick', xTicks, ...
        'XTickLabel', xTickLabels, ...
        'XTickLabelRotation', 0, ...
        'YLimMode', 'auto', ...
        'YTickMode', 'auto', ...
        'FontName', 'Arial', ...
        'FontSize', 12, ...
        'LineWidth', 1.1, ...
        'TickDir', 'out');

    ax1.XAxis.Exponent = 0;

    grid(ax1, 'off');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Imaginary parts
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ax2 = nexttile(tl);

    hold(ax2, 'on');
    box(ax2, 'on');

    plot(ax2, muPlot, nuColl, ...
        '--', 'Color', cColl, 'LineWidth', 1.2);

    plot(ax2, muPlot, nuHigh, ...
        '-.', 'Color', cHigh, 'LineWidth', 1.2);

    plot(ax2, muPlot, nuLow, ...
        '--', 'Color', cLow, 'LineWidth', 1.2);

    plot(ax2, muPlot, nuDiff, ...
        ':', 'Color', cDiff, 'LineWidth', 1.5);

    plot(ax2, muPlot, nuExact, ...
        '-', 'Color', cExact, 'LineWidth', 1.8);

    xlabel(ax2, 'Advance ratio \mu [-]', ...
        'Interpreter', 'tex', ...
        'FontSize', 15, ...
        'FontWeight', 'bold');

    ylabel(ax2, 'Imaginary part \nu [-]', ...
        'Interpreter', 'tex', ...
        'FontSize', 15, ...
        'FontWeight', 'bold');

    set(ax2, ...
        'XLim', [MuMin MuMax], ...
        'XTick', xTicks, ...
        'XTickLabel', xTickLabels, ...
        'XTickLabelRotation', 0, ...
        'YLimMode', 'auto', ...
        'YTickMode', 'auto', ...
        'FontName', 'Arial', ...
        'FontSize', 12, ...
        'LineWidth', 1.1, ...
        'TickDir', 'out');

    ax2.XAxis.Exponent = 0;

    grid(ax2, 'off');

    linkaxes([ax1 ax2], 'x');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Legend
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    hExact = plot(ax2, NaN, NaN, ...
        '-', 'Color', cExact, 'LineWidth', 1.8);

    hColl = plot(ax2, NaN, NaN, ...
        '--', 'Color', cColl, 'LineWidth', 1.2);

    hHigh = plot(ax2, NaN, NaN, ...
        '-.', 'Color', cHigh, 'LineWidth', 1.2);

    hLow = plot(ax2, NaN, NaN, ...
        '--', 'Color', cLow, 'LineWidth', 1.2);

    hDiff = plot(ax2, NaN, NaN, ...
        ':', 'Color', cDiff, 'LineWidth', 1.5);

    lgd = legend(ax2, ...
        [hExact hColl hHigh hLow hDiff], ...
        {'Floquet theory', ...
         'Collective eigenvalue', ...
         'High frequency', ...
         'Low frequency', ...
         'Differential eigenvalue'}, ...
        'Orientation', 'horizontal', ...
        'FontSize', 10);

    lgd.Layout.Tile = 'south';

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Save SVG figure
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    svgname = sprintf( ...
        'MBC_mu%2.1f_SW%2.2f.svg', MuMax, SW);

    svgfile = fullfile(svg_files, svgname);

    drawnow;

    print(fig, svgfile, '-dsvg', '-painters');

    fprintf('Saved figure to:\n%s\n', svgfile);

end % MuMaxList loop

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Helper function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function V = normalizeColumns(V)

    columnNorm = sqrt(sum(abs(V).^2, 1));

    V = bsxfun(@rdivide, V, max(columnNorm, eps));

end