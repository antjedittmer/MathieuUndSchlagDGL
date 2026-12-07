clc;
clearvars;
close all;
%% Biggers-style critical-region map for the flapwise single-blade ODE
% Uses SchlagDGL.m with Blatt = 1, e_beta = 0, B = 1:
%   d2 = B^2/4, d3 = B^3/3, d4 = B^4/4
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

Blatt = 1;
ebeta = 0;
B  = 1;
d2 = B^2/4;
d3 = B^3/3;
d4 = B^4/4;
t0 = 0;
T  = 2*pi;

sw  = 0.002;            % step width in advance ratio
dgm = 0.1;              % step width in Lock number (0.25 = coarse)
muVec    = 0:sw:0.5;
gammaVec = 0.2:dgm:24;
nMu    = numel(muVec);
nGamma = numel(gammaVec);

nuList = [1.1, 1.0];    % Biggers Fig. 6

options = odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.01);

useParallel = true;
if useParallel && isempty(gcp('nocreate'))
    parpool;
end

%% Calculate or load (cache name contains the grid -> no stale loads)
figure('Color','w','Position',[100 100 1150 600]);

for iNu = 1:numel(nuList)
    nu0 = nuList(iNu);
    filenameBiggers = strrep(sprintf('biggers_nu%2.1f_sw%5.3f_dg%4.2f', ...
        nu0,sw,dgm),'.','dot');
    fullfileBiggers = fullfile(figDir,[filenameBiggers,'.mat']);

    % regionCode: 0 ordinary, 1 positive-real, 2 negative-real
    regionCode = zeros(nGamma,nMu);
    discMap    = zeros(nGamma,nMu);
    sigmaMap   = zeros(nGamma,nMu);
    iGdone     = 0;

    if exist(fullfileBiggers,'file') == 2
        S = load(fullfileBiggers);
        if isequal(S.muVec,muVec) && isequal(S.gammaVec,gammaVec)
            regionCode = S.regionCode;
            discMap    = S.discMap;
            sigmaMap   = S.sigmaMap;
            iGdone     = S.iGdone;
            fprintf('nu0 = %.2f: loaded cache, %d of %d rows done\n', ...
                nu0,iGdone,nGamma);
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
            save(fullfileBiggers,'muVec','gammaVec','regionCode', ...
                'discMap','sigmaMap','nu0','iGdone','-v7.3');
            fprintf('nu0 = %.2f: row %d/%d (gamma = %.2f), %.0f s\n', ...
                nu0,iG,nGamma,gamma,toc);
        end
    end

    %% Plot
    subplot(1,2,iNu);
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

    gammaHover = 16*nu0;
    if gammaHover >= min(gammaVec) && gammaHover <= max(gammaVec)
        plot(0,gammaHover,'ko','MarkerFaceColor','k','MarkerSize',5);
        text(0.01,gammaHover+0.55, ...
            sprintf('$\\gamma=16\\nu=%.1f$',gammaHover), ...
            'Interpreter','latex','FontSize',9);
    end

    if abs(nu0-1.1) < 1e-12
        yline(6,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        text(0.02,5.2,'CASE a: $\nu=1.1,\gamma=6$', ...
            'Interpreter','latex','FontSize',9);
    elseif abs(nu0-1.0) < 1e-12
        yline(6,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        yline(12,'-.','Color',[0.25 0.25 0.25],'LineWidth',1);
        text(0.02,5.2,'CASE b: $\nu=1.0,\gamma=6$', ...
            'Interpreter','latex','FontSize',9);
        text(0.02,11.2,'CASE c: $\nu=1.0,\gamma=12$', ...
            'Interpreter','latex','FontSize',9);
    end

    xlabel('Advance ratio $\mu$','Interpreter','latex');
    ylabel('Lock number $\gamma$','Interpreter','latex');
    title(sprintf('Biggers-style critical regions: $\\nu=%.1f$',nu0), ...
        'Interpreter','latex');
    xlim([0 0.5]); ylim([0 24]);
    xticks(0:0.1:0.5); yticks(0:4:24);
    grid on; box on;
    set(gca,'FontSize',11,'TickLabelInterpreter','latex');

    fprintf('  Critical grid points: %d of %d\n', ...
        nnz(regionCode>0),numel(regionCode));
    fprintf('  discriminant range: [%g, %g]\n', ...
        min(discMap(:)),max(discMap(:)));
end

annotation('textbox',[0.20 0.0 0.60 0.07], ...
    'String', ...
    {'white: complex-conjugate multipliers (ordinary)', ...
    'blue: positive-real multipliers (0/rev modulo 1); orange: negative-real multipliers (1/2-rev modulo 1)'}, ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',9);

sgtitle({ ...
    'Flapwise blade ODE: Biggers-style Floquet critical-region map', ...
    'Black curves: numerical boundary where Floquet multipliers coalesce'}, ...
    'FontWeight','bold');

%% Export
filenameSVG = sprintf('biggers_1stnu%2.1f_lastnu%2.1f_sw%5.3f_dg%4.2f', ...
    nuList(1),nuList(end),sw,dgm);
filenameSVG = strrep(filenameSVG,'.','dot');
print(gcf,fullfile(figDir,[filenameSVG,'.svg']),'-dsvg');