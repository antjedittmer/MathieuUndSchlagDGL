clc; clearvars;close all;

%% Biggers-style critical-region map for the flapwise single-blade ODE
% Uses SchlagDGL.m with Blatt = 1 for four cases (2x2 plot):
%   1, 2 (figure 1): Biggers' model (central hinge + spring, e_beta = 0, B = 1), nu = 1.1, 1.0
%   3, 4 (figure 2): hinged and hingeless rotor of Table 3.7 (nu0beta = 1.02, 1.12)
%   D_n = (x_pe^n - x_pa^n)/n (hinge-relative), see-saw: d2 = 1/2, d3 = 1/3, d4 = 1/4
% Floquet: monodromy matrix from 0..2*pi, multipliers, discriminant.
%   white  = complex-conjugate multipliers (ordinary)
%   blue   = positive-real multipliers (0/rev modulo 1)
%   orange = negative-real multipliers (1/2-rev modulo 1)
% Note: a multiplier fixes Im(s) only modulo 1/rev.

%% Settings
mainFigDir = 'figDir';
if exist(mainFigDir,'dir') ~= 7, mkdir(mainFigDir); end
figDir = fullfile(mainFigDir,'figDirBiggers');
if exist(figDir,'dir') ~= 7, mkdir(figDir); end


useParallel = true;
if useParallel &&  license('test', 'Distrib_Computing_Toolbox') ...
 && isempty(gcp('nocreate'))
    parpool;
end

loadMat = 1;
displayOut = 0; % Set to 1 for display

Blatt = 1;
t0 = 0;
T  = 2*pi;

sw  = 0.01; 0.002;            % step width in advance ratio
dgm = 0.1;              % step width in Lock number (0.25 = coarse)
muVec    = 0:sw:0.5;
gammaVec = 0.2:dgm:32;
nMu    = numel(muVec);
nGamma = numel(gammaVec);
options = odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.01);

% Four cases, two figures with two subplots each: Biggers Fig. 6a/6b (see-saw model) and hinged/hingeless rotor (Table 3.7)
caseName  = {'BiggersNu1p1','BiggersNu1p0','Hinged','Hingeless'};
% single-quoted strings in title(): one backslash (\\ only inside sprintf)
caseTitle = {'See-saw (Biggers): $\nu=1.1$','See-saw (Biggers): $\nu=1.0$', ...
             'Hinged: $\nu=1.02$, $e_\beta=0.03$','Hingeless: $\nu=1.12$, $e_\beta=0.15$'};
figTitle  = {'See-saw rotor (Biggers'' model, central hinge + spring)', ...
             'Hinged and hingeless rotor (Table 3.7)'};
figName   = {'biggersSeeSaw','biggersHingedHingeless'};
nuCase    = [1.1,  1.0,  1.02,  1.12];
ebetaCase = [0,    0,    0.03,  0.15];
xpaCase   = [0,    0,    0.072, 0.072];
xpeCase   = [1,    1,    0.95,  0.83];   % x_pe = B - e_beta
nCase     = numel(nuCase);

%% Loop over the four cases
for iCase = 1:nCase

    nu0   = nuCase(iCase);
    ebeta = ebetaCase(iCase);
    xpa   = xpaCase(iCase);
    xpe   = xpeCase(iCase);
    d2 = (xpe^2 - xpa^2)/2;   % see-saw 1/2, hinged 0.449, hingeless 0.342
    d3 = (xpe^3 - xpa^3)/3;   % see-saw 1/3, hinged 0.286, hingeless 0.190 (Table 3.7)
    d4 = (xpe^4 - xpa^4)/4;   % see-saw 1/4, hinged 0.204, hingeless 0.119 (Table 3.7)
    isBiggers = ebeta == 0;   % cases 1 and 2: Biggers' model

    %% Calculate or load (cache name contains case and grid -> no stale loads)
    filenameBiggers = strrep(sprintf('biggers%s_sw%5.3f_dg%4.2f', ...
        caseName{iCase},sw,dgm),'.','dot');
    fullfileBiggers = fullfile(figDir,[filenameBiggers,'.mat']);

    % regionCode: 0 ordinary, 1 positive-real, 2 negative-real
    regionCode = zeros(nGamma,nMu);
    discMap    = zeros(nGamma,nMu);
    sigmaMap   = zeros(nGamma,nMu);
    iGdone     = 0;

    if exist(fullfileBiggers,'file') == 2 && loadMat == 1
        S = load(fullfileBiggers);
        if isequal(S.muVec,muVec) && isequal(S.gammaVec,gammaVec)
            regionCode = S.regionCode;
            discMap    = S.discMap;
            sigmaMap   = S.sigmaMap;
            iGdone     = S.iGdone;
            fprintf('%s: loaded cache, %d of %d rows done\n', ...
                caseName{iCase},iGdone,nGamma);
        end
    end

    if iGdone < nGamma
        tic;
        for iG = iGdone+1:nGamma
            gamma = gammaVec(iG);
            rowCode  = zeros(1,nMu);
            rowDisc  = zeros(1,nMu);
            rowSigma = zeros(1,nMu);

            parfor iM = 1:nMu
                mu_param = muVec(iM);
                Monodromie = zeros(2,2);
                Id = eye(2);
                for k = 1:2
                    sol = ode45( ...
                        @(psi,x) SchlagDGL(psi,x,gamma,d2,d3,d4, ...
                        mu_param,ebeta,nu0,Blatt), ...
                        [t0,T],Id(:,k),options);
                    Monodromie(:,k) = deval(sol,T);
                end

                charMult = eig(Monodromie);
                charExp  = log(charMult)/T;
                rowSigma(iM) = max(real(charExp));

                % Discriminant decides class (consistent with the contour)
                discValue = trace(Monodromie)^2 - 4*det(Monodromie);
                rowDisc(iM) = discValue;
                if discValue > 0
                    if mean(real(charMult)) >= 0
                        rowCode(iM) = 1;
                    else
                        rowCode(iM) = 2;
                    end
                end
            end

            regionCode(iG,:) = rowCode;
            discMap(iG,:)    = rowDisc;
            sigmaMap(iG,:)   = rowSigma;
            iGdone = iG;

            % checkpoint after every gamma row
            if displayOut == 1
            fprintf('nu0 = %.2f: row %d/%d (gamma = %.2f), %.0f s\n', ...
                nu0,iG,nGamma,gamma,toc);
            end
        end
    end

   save(fullfileBiggers,'muVec','gammaVec','regionCode', ...
                'discMap','sigmaMap','nu0','iGdone','-v7.3');

    %% Plot: cases 1,2 in figure 1, cases 3,4 in figure 2
    iFig = ceil(iCase/2);
    if mod(iCase,2) == 1
        hf = figure(iFig); hf.Color = 'w'; hf.Position = [100 100 1150 600];
    end
    subplot(1,2,2-mod(iCase,2));
    hold on;
    imagesc(muVec,gammaVec,regionCode);
    set(gca,'YDir','normal');
    colormap(gca,[1.00 1.00 1.00;
        0.35 0.60 0.90;
        0.95 0.60 0.15]);
    caxis([0 2]);

    if min(discMap(:)) <= 0 && max(discMap(:)) >= 0
        contour(muVec,gammaVec,discMap,[0 0],'k','LineWidth',1.1);
    end

    gammaHover = 4*nu0/(d4 + ebeta*d3);   % hover: real multipliers for gamma/2*(d4+ebeta*d3) >= 2*nu0 (= 16*nu0 for see-saw)
    if gammaHover >= min(gammaVec) && gammaHover <= max(gammaVec)
        plot(0,gammaHover,'ko','MarkerFaceColor','k','MarkerSize',5);
        text(0.01,gammaHover+0.55, ...
            sprintf('$\\gamma=%.1f$',gammaHover), ...
            'Interpreter','latex','FontSize',9);
    end

    if isBiggers && abs(nu0-1.1) < 1e-12
        yline(6,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        text(0.02,5.2,'CASE a: $\nu=1.1,\gamma=6$', ...
            'Interpreter','latex','FontSize',9);
    elseif isBiggers && abs(nu0-1.0) < 1e-12
        yline(6,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        yline(12,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        text(0.02,5.2,'CASE b: $\nu=1.0,\gamma=6$', ...
            'Interpreter','latex','FontSize',9);
        text(0.02,11.2,'CASE c: $\nu=1.0,\gamma=12$', ...
            'Interpreter','latex','FontSize',9);
    end

    xlabel('Advance ratio $\mu$','Interpreter','latex');
    ylabel('Lock number $\gamma$','Interpreter','latex');
    title(caseTitle{iCase},'Interpreter','latex');
    xlim([0 0.5]); ylim([0 32]);
    xticks(0:0.1:0.5); yticks(0:4:32);
    grid on; box on;
    set(gca,'FontSize',11,'TickLabelInterpreter','latex');

    fprintf('%s: critical grid points: %d of %d\n', caseName{iCase}, ...
        nnz(regionCode>0),numel(regionCode));
    fprintf('  discriminant range: [%g, %g]\n', ...
        min(discMap(:)),max(discMap(:)));

    %% Legend text, title and export after the second subplot of each figure
    if mod(iCase,2) == 0
        annotation('textbox',[0.20 0.0 0.60 0.07], ...
            'String', ...
            {'white: complex-conjugate multipliers (ordinary)', ...
            'blue: positive-real multipliers (0/rev modulo 1); orange: negative-real multipliers (1/2-rev modulo 1)'}, ...
            'EdgeColor','none','HorizontalAlignment','center','FontSize',9);

        sgtitle({ ...
            ['Flapwise blade ODE: ', figTitle{iFig}], ...
            'Black curves: numerical boundary where Floquet multipliers coalesce'}, ...
            'FontWeight','bold');

        filenameSVG = sprintf('%s_sw%5.3f_dg%4.2f',figName{iFig},sw,dgm);
        filenameSVG = strrep(filenameSVG,'.','dot');
        print(hf,fullfile(figDir,[filenameSVG,'.svg']),'-dsvg');
    end
end