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

% d2 = (xpe^2 - xpa^2)/2;   % see-saw 1/2, hinged 0.449, hingeless 0.342
% d3 = (xpe^3 - xpa^3)/3;   % see-saw 1/3, hinged 0.286, hingeless 0.190 (Table 3.7)
% d4 = (xpe^4 - xpa^4)/4;   % see-saw 1/4, hinged 0.204, hingeless 0.119 (Table 3.7)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Advance-ratio settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SW = 0.002;                 % Finer step width
MuMin = 0;
MuMaxList = [1 5];

% 1: Load an existing cache; calculate if no matching cache exists.
% 0: Always recalculate and overwrite the matching cache.
loadData = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Splitting detection settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
splitTolerance = 1e-3;      % Minimum eigenvalue distance treated as split
splitMuTolerance = 1e-5;    % Width of the final mu interval after refinement

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Folders relative to this saved script
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
scriptFolder = fileparts(mfilename('fullpath'));

if isempty(scriptFolder)
    scriptFolder = pwd;
end

mat_files = fullfile(scriptFolder, 'mat_files');
svg_files = fullfile(scriptFolder, 'svg_files');
excel_files = fullfile(scriptFolder, 'excel_files');

if ~isfolder(mat_files)
    mkdir(mat_files);
end

if ~isfolder(svg_files)
    mkdir(svg_files);
end

if ~isfolder(excel_files)
    mkdir(excel_files);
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
        'ebeta%g_nu0%g_Blatt%d_mu%2.4f_sw%2.4f'], ...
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

        P = perms(1:6);
        rowIndices = repmat(1:6, size(P, 1), 1);

        assignmentIndices = sub2ind( ...
            [6 6], rowIndices, P);

        Naverage = 64;

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Initialisation of Floquet branch tracking
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        nuPrevious = zeros(AnzGl, 1);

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

            %------------------------------------------------------
            % Imaginary parts with branch continuation
            %------------------------------------------------------
            nuPrincipal = angle(charMult)/T;

            if idx == 1
                nuContinuous = nuPrincipal.';
            else
                branchShift = round(nuPrevious - nuPrincipal.');
                nuContinuous = nuPrincipal.' + branchShift;
            end

            nuPrevious = nuContinuous;
            CharExImRaw(idx, :) = nuContinuous;

            %------------------------------------------------------
            % Exact Floquet envelopes
            %------------------------------------------------------
            sigmaExactUpper(idx) = max(sigma);
            sigmaExactLower(idx) = min(sigma);
            nuExact(idx) = 1 + max(abs(nuContinuous));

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
                fprintf( ...
                    'MuMax = %g: mu = %.4f (%d/%d)\n', ...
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
    %% Detect first eigenvalue splitting
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    lambdaExact = CharExRe + 1i*CharExImRaw;

    gapExact = zeros(nMu, 1);

    for idx = 1:nMu
        gapExact(idx) = minPairwiseDistance(lambdaExact(idx, :));
    end

    splitIdx = find(gapExact > splitTolerance, 1, 'first');

    muSplit = NaN;
    gapSplit = NaN;

    if isempty(splitIdx)

        fprintf(['No eigenvalue splitting above the tolerance ', ...
            '%.3e was detected.\n'], splitTolerance);

    else

        if splitIdx == 1
            muSplit = mu_paramVec(1);
            gapSplit = gapExact(1);

            fprintf(['Eigenvalues are already split at the first ', ...
                'calculated mu = %.6f.\n'], muSplit);

        else

            muLeft = mu_paramVec(splitIdx-1);
            muRight = mu_paramVec(splitIdx);

            fprintf(['Splitting detected between mu = %.6f and ', ...
                'mu = %.6f.\n'], muLeft, muRight);
            fprintf('Refining the splitting point ...\n');

            while (muRight - muLeft) > splitMuTolerance

                muMiddle = 0.5*(muLeft + muRight);

                gapMiddle = computeSplittingGap( ...
                    muMiddle, ...
                    gamma, d2, d3, d4, ...
                    ebeta, nu0, Blatt, ...
                    T, AnzGl, options2);

                if gapMiddle > splitTolerance
                    muRight = muMiddle;
                else
                    muLeft = muMiddle;
                end

            end

            muSplit = 0.5*(muLeft + muRight);

            gapSplit = computeSplittingGap( ...
                muSplit, ...
                gamma, d2, d3, d4, ...
                ebeta, nu0, Blatt, ...
                T, AnzGl, options2);

            fprintf('First splitting point: mu = %.8f\n', muSplit);
            fprintf('Eigenvalue distance at splitting point: %.6e\n', gapSplit);

        end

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
    %% Export all results to Excel
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    excelFile = fullfile(excel_files, ...
        [strrep(cacheStem, '.', 'dot'), '.xlsx']);

    %--------------------------------------------------------------
    % Sheet 1: Every curve used in the figures
    %--------------------------------------------------------------
    plotData = [ ...
        muPlot, ...
        sigmaExactUpper(:), sigmaExactLower(:), nuExact(:), ...
        sigmaColl, sigmaHigh, sigmaLow, sigmaDiff(:), ...
        nuColl, nuHigh, nuLow, nuDiff(:)];

    plotNames = { ...
        'mu', ...
        'sigma_Floquet_upper', ...
        'sigma_Floquet_lower', ...
        'nu_Floquet', ...
        'sigma_Collective_1', 'sigma_Collective_2', ...
        'sigma_High_1', 'sigma_High_2', ...
        'sigma_Low_1', 'sigma_Low_2', ...
        'sigma_Differential', ...
        'nu_Collective_1', 'nu_Collective_2', ...
        'nu_High_1', 'nu_High_2', ...
        'nu_Low_1', 'nu_Low_2', ...
        'nu_Differential'};

    Tplot = array2table(plotData, 'VariableNames', plotNames);

    writetable(Tplot, excelFile, ...
        'Sheet', 'PlotData', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    %--------------------------------------------------------------
    % Sheet 2: All Floquet exponents
    %--------------------------------------------------------------
    namesSigma = arrayfun(@(k) sprintf('sigma_%d', k), ...
        1:AnzGl, 'UniformOutput', false);

    namesNu = arrayfun(@(k) sprintf('nu_continued_%d', k), ...
        1:AnzGl, 'UniformOutput', false);

    Tfloquet = array2table( ...
        [muPlot, CharExRe, CharExImRaw], ...
        'VariableNames', [{'mu'}, namesSigma, namesNu]);

    writetable(Tfloquet, excelFile, ...
        'Sheet', 'FloquetExponents', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    %--------------------------------------------------------------
    % Sheet 3: Characteristic multipliers
    %--------------------------------------------------------------
    namesMultRe = arrayfun(@(k) sprintf('mult_real_%d', k), ...
        1:AnzGl, 'UniformOutput', false);

    namesMultIm = arrayfun(@(k) sprintf('mult_imag_%d', k), ...
        1:AnzGl, 'UniformOutput', false);

    Tmultipliers = array2table( ...
        [muPlot, real(CharMult), imag(CharMult)], ...
        'VariableNames', [{'mu'}, namesMultRe, namesMultIm]);

    writetable(Tmultipliers, excelFile, ...
        'Sheet', 'Multipliers', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    %--------------------------------------------------------------
    % Sheet 4: Approximation eigenvalues
    %--------------------------------------------------------------
    namesApproxRe = arrayfun(@(k) sprintf('approx_real_%d', k), ...
        1:6, 'UniformOutput', false);

    namesApproxIm = arrayfun(@(k) sprintf('approx_imag_%d', k), ...
        1:6, 'UniformOutput', false);

    namesDiffRe = arrayfun(@(k) sprintf('diff_real_%d', k), ...
        1:2, 'UniformOutput', false);

    namesDiffIm = arrayfun(@(k) sprintf('diff_imag_%d', k), ...
        1:2, 'UniformOutput', false);

    Tapprox = array2table( ...
        [muPlot, ...
        real(lambdaApprox), imag(lambdaApprox), ...
        real(lambdaDiff), imag(lambdaDiff)], ...
        'VariableNames', ...
        [{'mu'}, namesApproxRe, namesApproxIm, ...
        namesDiffRe, namesDiffIm]);

    writetable(Tapprox, excelFile, ...
        'Sheet', 'ApproxEigenvalues', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    %--------------------------------------------------------------
    % Sheet 5: Numerical diagnostics
    %--------------------------------------------------------------
    Tdiagnostics = table( ...
        muPlot, cond_A(:), gapExact(:), ...
        'VariableNames', ...
        {'mu', 'MonodromyConditionNumber', 'MinimumExponentGap'});

    writetable(Tdiagnostics, excelFile, ...
        'Sheet', 'Diagnostics', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    %--------------------------------------------------------------
    % Sheet 6: Parameters and settings
    %--------------------------------------------------------------
    parameterNames = { ...
        'gamma'; 'd2'; 'd3'; 'd4'; ...
        'ebeta'; 'nu0'; 'Blatt'; ...
        'MuMin'; 'MuMax'; 'SW'; 'T'; ...
        'RelTol'; 'AbsTol'; 'MaxStep'; ...
        'splitTolerance'; 'splitMuTolerance'; ...
        'muSplit'; 'gapSplit'};

    parameterValues = [ ...
        gamma; d2; d3; d4; ...
        ebeta; nu0; Blatt; ...
        MuMin; MuMax; SW; T; ...
        options2.RelTol; options2.AbsTol; options2.MaxStep; ...
        splitTolerance; splitMuTolerance; ...
        muSplit; gapSplit];

    Tparameters = table(parameterNames, parameterValues, ...
        'VariableNames', {'Parameter', 'Value'});

    writetable(Tparameters, excelFile, ...
        'Sheet', 'Parameters', ...
        'WriteMode', 'overwritesheet', ...
        'UseExcel', false);

    fprintf('Saved Excel results to:\n%s\n', excelFile);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Clean x-axis settings
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    numXTicks = 11;
    xTicks = linspace(MuMin, MuMax, numXTicks);
    xTickLabels = compose('%.2f', xTicks);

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

    if isfinite(muSplit)
        xline(ax1, muSplit, '--', ...
            'Color', [0.5 0.5 0.5], ...
            'LineWidth', 1.5, ...
            'Label', sprintf('\\mu_{split} = %.4f', muSplit), ...
            'LabelHorizontalAlignment', 'left', ...
            'Interpreter', 'tex');
    end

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

    if isfinite(muSplit)
        xline(ax2, muSplit, '--', ...
            'Color', [0.5 0.5 0.5], ...
            'LineWidth', 1.5, ...
            'Label', sprintf('\\mu_{split} = %.4f', muSplit), ...
            'LabelHorizontalAlignment', 'left', ...
            'Interpreter', 'tex');
    end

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
        'MBC_mu%2.1f_SW%2.4f.svg', MuMax, SW);
    svgfile = fullfile(svg_files, svgname);

    drawnow;
    print(fig, svgfile, '-dsvg', '-painters');

    fprintf('Saved figure to:\n%s\n', svgfile);

end % MuMaxList loop

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Function: minimum distance between characteristic exponents
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function gap = minPairwiseDistance(lambdaRow)

n = numel(lambdaRow);
gap = inf;

for i = 1:n-1
    for j = i+1:n
        gap = min(gap, abs(lambdaRow(i) - lambdaRow(j)));
    end
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Function: calculate eigenvalue splitting at one mu value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function gap = computeSplittingGap( ...
    mu_param, ...
    gamma, d2, d3, d4, ...
    ebeta, nu0, Blatt, ...
    T, AnzGl, options2)

Diagonal = eye(AnzGl);
Monodromie = zeros(AnzGl);

for k = 1:AnzGl
    sol = ode45( ...
        @(psi, x) SchlagDGL( ...
        psi, x, gamma, d2, d3, d4, ...
        mu_param, ebeta, nu0, Blatt), ...
        [0 T], ...
        Diagonal(:, k), ...
        options2);

    Monodromie(:, k) = deval(sol, T);
end

charMult = eig(Monodromie);

sigma = log(abs(charMult))/T;
nu = angle(charMult)/T;

lambda = sigma + 1i*nu;
gap = minPairwiseDistance(lambda);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Helper function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function V = normalizeColumns(V)

columnNorm = sqrt(sum(abs(V).^2, 1));
V = bsxfun(@rdivide, V, max(columnNorm, eps));

end