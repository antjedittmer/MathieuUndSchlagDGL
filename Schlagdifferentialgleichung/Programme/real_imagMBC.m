clc;
clearvars;
close all;
%% Four-bladed rotor: Floquet analysis, MPC complex-plane plot
Auswahl = 3;
Blatt   = 4;
AnzGl   = 2*Blatt;
gamma   = 8.159;
d4      = 0.116;
d3      = 0.187;
d2      = 0.338;
ebeta   = 0.15;
nu0List = [1.03 1.12];

%% Advance-ratio settings
SW        = 0.01; %002;
MuMin     = 0;
MuMaxList = [1 5];
loadData  = 1;     % 1: reuse matching cache, 0: always recalculate

% MPC addition factors (harmonic offsets) at mu = 0
mpcOffsets = [2 1 1 0 0 -1 -1 -2];

%% Splitting detection settings
splitTolerance   = 1e-8;
splitMuTolerance = 1e-6;

%% Folders
scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder), scriptFolder = pwd; end
mat_files   = fullfile(scriptFolder,'mat_files');
svg_files   = fullfile(scriptFolder,'svg_files');
excel_files = fullfile(scriptFolder,'excel_files');
if ~isfolder(mat_files),   mkdir(mat_files);   end
if ~isfolder(svg_files),   mkdir(svg_files);   end
if ~isfolder(excel_files), mkdir(excel_files); end

%% Integration settings
t0 = 0;
T  = 2*pi;
Diagonal = eye(AnzGl);
options2 = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',1e-3);

%% Approximation-mode indices
idxCC   = [1 2 3 5 6 7];
idxDiff = [4 8];
idxHigh = [1 6];
idxColl = [2 5];
idxLow  = [3 4];

for iNu0 = 1:numel(nu0List)
nu0 = nu0List(iNu0);

for iMuMax = 1:numel(MuMaxList)
MuMax = MuMaxList(iMuMax);
mu_paramVec = MuMin:SW:MuMax;
nMu = numel(mu_paramVec);

fprintf('\n=================================================\n');
fprintf('Processing w0b = %.4f, MuMax = %g\n',nu0,MuMax);
fprintf('gamma = %.6f, nu0 (w0b) = %.6f\n',gamma,nu0);
fprintf('=================================================\n');

%% Cache filename
cacheStem = sprintf( ...
    ['workspaceFourBlade_gamma%g_d2%g_d3%g_d4%g_', ...
    'ebeta%g_nu0%g_Blatt%d_mu%2.4f_sw%2.4f'], ...
    gamma,d2,d3,d4,ebeta,nu0,Blatt,MuMax,SW);
matname = [strrep(cacheStem,'.','dot'),'.mat'];
filenameFourBlade = fullfile(mat_files,matname);
fprintf('Cache file:\n%s\n',filenameFourBlade);
fprintf('Cache exists = %d\n',isfile(filenameFourBlade));

%% Load cache if compatible
cacheLoaded = false;
if loadData == 1 && isfile(filenameFourBlade)
    requiredFields = {'mu_paramVec','CharMult','CharExRe','CharExImRaw', ...
        'sigmaExactUpper','sigmaExactLower','nuExact','cond_A', ...
        'lambdaApprox','lambdaDiff'};
    fileInfo = whos('-file',filenameFourBlade);
    availableFields = {fileInfo.name};
    if all(ismember(requiredFields,availableFields))
        S = load(filenameFourBlade,requiredFields{:});
        cacheCompatible = ...
            numel(S.mu_paramVec) == nMu && ...
            isequal(size(S.CharMult),[nMu AnzGl]) && ...
            isequal(size(S.CharExRe),[nMu AnzGl]) && ...
            isequal(size(S.CharExImRaw),[nMu AnzGl]) && ...
            isequal(size(S.lambdaApprox),[nMu 6]) && ...
            isequal(size(S.lambdaDiff),[nMu 2]) && ...
            numel(S.sigmaExactUpper) == nMu && ...
            numel(S.sigmaExactLower) == nMu && ...
            numel(S.nuExact) == nMu && ...
            numel(S.cond_A) == nMu;
        if cacheCompatible
            cacheCompatible = all(abs(S.mu_paramVec(:) - mu_paramVec(:)) < 1e-12);
        end
        if cacheCompatible
            CharMult        = S.CharMult;
            CharExRe        = S.CharExRe;
            CharExImRaw     = S.CharExImRaw;
            sigmaExactUpper = S.sigmaExactUpper(:);
            sigmaExactLower = S.sigmaExactLower(:);
            nuExact         = S.nuExact(:);
            cond_A          = S.cond_A(:);
            lambdaApprox    = S.lambdaApprox;
            lambdaDiff      = S.lambdaDiff;
            cacheLoaded = true;
            fprintf('Loaded cached results. Calculation skipped.\n');
        else
            fprintf('Cache dimensions/grid do not match. Recalculating.\n');
        end
        clear S;
    else
        fprintf('Cache is missing required variables. Recalculating.\n');
    end
elseif loadData == 1
    fprintf('No matching cache found. Calculating results.\n');
else
    fprintf('loadData = 0. Recalculating results.\n');
end

%% Calculate if no compatible cache was loaded
if ~cacheLoaded
    assert(exist('SchlagDGL','file') ~= 0, ...
        'SchlagDGL.m was not found. Keep it in the same folder or on the path.');

    CharMult        = complex(zeros(nMu,AnzGl));
    CharExRe        = zeros(nMu,AnzGl);
    CharExImRaw     = zeros(nMu,AnzGl);
    sigmaExactUpper = zeros(nMu,1);
    sigmaExactLower = zeros(nMu,1);
    nuExact         = zeros(nMu,1);
    cond_A          = zeros(nMu,1);
    lambdaApprox    = complex(zeros(nMu,6));
    lambdaDiff      = complex(zeros(nMu,2));

    % Approximation-mode tracking
    [~,A0] = SchlagDGL(0,zeros(AnzGl,1),gamma,d2,d3,d4,0,ebeta,nu0,Blatt);
    [V0,L0] = eig(A0(idxCC,idxCC));
    lambda0 = diag(L0);
    [~,order] = sort(imag(lambda0));
    previousLambda = lambda0(order);
    previousModes  = normalizeColumns(V0(:,order));

    P = perms(1:6);
    rowIndices = repmat(1:6,size(P,1),1);
    assignmentIndices = sub2ind([6 6],rowIndices,P);
    Naverage = 64;

    nuPrevious = zeros(AnzGl,1);

    for idx = 1:nMu
        mu_param = mu_paramVec(idx);

        % Monodromy matrix
        Monodromie = zeros(AnzGl);
        for k = 1:AnzGl
            sol = ode45(@(psi,x) SchlagDGL(psi,x,gamma,d2,d3,d4, ...
                mu_param,ebeta,nu0,Blatt), ...
                [t0 T],Diagonal(:,k),options2);
            Monodromie(:,k) = deval(sol,T);
        end
        cond_A(idx) = cond(Monodromie);

        % Characteristic multipliers
        charMult = eig(Monodromie);
        if any(~isfinite(charMult)) || any(abs(charMult) < 1e-14)
            error(['Unresolved multiplier at mu = %.4f. ', ...
                'Results for this range have not been saved.'],mu_param);
        end
        CharMult(idx,:) = charMult.';

        % Real parts
        sigma = log(abs(charMult))/T;
        CharExRe(idx,:) = sigma.';

        % Imaginary parts (raw, eig-index continuation)
        nuPrincipal = angle(charMult)/T;
        if idx == 1
            nuContinuous = nuPrincipal.';
        else
            branchShift  = round(nuPrevious - nuPrincipal.');
            nuContinuous = nuPrincipal.' + branchShift;
        end
        nuPrevious = nuContinuous;
        CharExImRaw(idx,:) = nuContinuous;

        % Exact Floquet envelopes
        sigmaExactUpper(idx) = max(sigma);
        sigmaExactLower(idx) = min(sigma);
        nuExact(idx) = 1 + max(abs(nuContinuous));

        % Constant-coefficient approximation
        Amean = zeros(AnzGl);
        for j = 0:Naverage-1
            psi = j*T/Naverage;
            [~,Atemp] = SchlagDGL(psi,zeros(AnzGl,1),gamma,d2,d3,d4, ...
                mu_param,ebeta,nu0,Blatt);
            Amean = Amean + Atemp/Naverage;
        end

        % Collective/cyclic approximation modes
        [V,L] = eig(Amean(idxCC,idxCC));
        currentLambda = diag(L);
        V = normalizeColumns(V);
        overlap = min(1,abs(previousModes'*V).^2);
        cost = abs(previousLambda - currentLambda.').^2 + 0.02*(1 - overlap);
        totalCost = sum(cost(assignmentIndices),2);
        [~,best] = min(totalCost);
        chosen = P(best,:).';
        currentLambda = currentLambda(chosen);
        V = V(:,chosen);
        lambdaApprox(idx,:) = currentLambda.';
        previousLambda = currentLambda;
        previousModes  = V;

        % Differential approximation modes
        ld = eig(Amean(idxDiff,idxDiff));
        [~,orderDiff] = sort(imag(ld));
        lambdaDiff(idx,:) = ld(orderDiff).';

        if mod(idx-1,10) == 0 || idx == nMu
            fprintf('w0b = %.3f, MuMax = %g: mu = %.4f (%d/%d)\n', ...
                nu0,MuMax,mu_param,idx,nMu);
        end
    end

    save(filenameFourBlade, ...
        'mu_paramVec','nMu', ...
        'CharMult','CharExRe','CharExImRaw', ...
        'sigmaExactUpper','sigmaExactLower', ...
        'nuExact','cond_A','lambdaApprox','lambdaDiff', ...
        'idxHigh','idxColl','idxLow', ...
        'gamma','d2','d3','d4','ebeta','nu0','Blatt', ...
        'MuMin','MuMax','SW','T','-mat');
    fprintf('Saved cached results to:\n%s\n',filenameFourBlade);
end

%% Detect first eigenvalue splitting
lambdaExact = CharExRe + 1i*CharExImRaw;
gapExact = zeros(nMu,1);
for idx = 1:nMu
    gapExact(idx) = minPairwiseDistance(lambdaExact(idx,:));
end
splitIdx = find(gapExact > splitTolerance,1,'first');
muSplit  = NaN;
gapSplit = NaN;

if isempty(splitIdx)
    fprintf('No eigenvalue splitting above the tolerance %.3e was detected.\n', ...
        splitTolerance);
else
    if splitIdx == 1
        muSplit  = mu_paramVec(1);
        gapSplit = gapExact(1);
        fprintf('Eigenvalues are already split at the first calculated mu = %.6f.\n', ...
            muSplit);
    else
        muLeft  = mu_paramVec(splitIdx-1);
        muRight = mu_paramVec(splitIdx);
        fprintf('Splitting detected between mu = %.6f and mu = %.6f.\n', ...
            muLeft,muRight);
        fprintf('Refining the splitting point ...\n');
        while (muRight - muLeft) > splitMuTolerance
            muMiddle = 0.5*(muLeft + muRight);
            gapMiddle = computeSplittingGap(muMiddle,gamma,d2,d3,d4, ...
                ebeta,nu0,Blatt,T,AnzGl,options2);
            if gapMiddle > splitTolerance
                muRight = muMiddle;
            else
                muLeft = muMiddle;
            end
        end
        muSplit = 0.5*(muLeft + muRight);
        gapSplit = computeSplittingGap(muSplit,gamma,d2,d3,d4, ...
            ebeta,nu0,Blatt,T,AnzGl,options2);
        fprintf('First splitting point: mu = %.8f\n',muSplit);
        fprintf('Eigenvalue distance at splitting point: %.6e\n',gapSplit);
    end
end

fprintf('\nCASE: gamma = %.6f, w0b = %.6f, MuMax = %g\n',gamma,nu0,MuMax);
if isfinite(muSplit)
    fprintf('Imaginary parts freeze and real parts split at:\n');
    fprintf('    mu_split = %.8f\n',muSplit);
    fprintf('Minimum complex-exponent distance at mu_split: %.6e\n',gapSplit);
else
    fprintf('No freeze/split point was found above splitTolerance = %.3e.\n', ...
        splitTolerance);
end

%% Approximation curves
sigmaColl = real(lambdaApprox(:,idxColl));
sigmaHigh = real(lambdaApprox(:,idxHigh));
sigmaLow  = real(lambdaApprox(:,idxLow));
sigmaDiff = real(lambdaDiff(:,2));
nuColl = abs(imag(lambdaApprox(:,idxColl)));
nuDiff = abs(imag(lambdaDiff(:,2)));
% Side of 1/rev on which the blade frequency lies (-1: below, +1: above)
sNu = sign(nuDiff(1) - 1);
if sNu == 0, sNu = 1; end
nuHigh = abs(imag(lambdaApprox(:,idxHigh))) - 1;
nuLow  = 1 + sNu*abs(imag(lambdaApprox(:,idxLow)));
%nuExact = 1 + sNu*(nuExact(:) - 1);   % nuExact was 1 + max|nu_principal|
nuExact = physicalFrequency(CharMult,sigmaExactUpper,sigmaExactLower, ...
    nuDiff(1),1e-6);

muPlot = mu_paramVec(:);

%% MPC exponents from the physical blade frequency (conjugate pairs kept together)
% Needs the corrected nuExact from physicalFrequency, so it comes after it.
mOff  = mpcOffsets(1:AnzGl/2) - 1;        % [1 0 0 -1]: high, coll, diff, low
upPos = [true true true true];           % diff drawn with opposite convention to coll [true true false true]
sU = sigmaExactUpper(:);  sL = sigmaExactLower(:);

% Alternate stable/unstable roles at every new lock
locked  = (sU - sL) > 1e-6;
newLock = locked & [true; ~locked(1:end-1) | abs(diff(nuExact(:))) > 0.25];
swapUD  = mod(cumsum(newLock),2) == 0;    % 2nd, 4th, ... lock: swap
upMat   = xor(upPos, swapUD);             % nMu x 4

sigPos = sU.*upMat + sL.*~upMat;
sigNeg = sL.*upMat + sU.*~upMat;
lambdaPos = sigPos + 1i*(nuExact(:) + mOff);
lambdaNeg = sigNeg - 1i*(nuExact(:) + mOff);
lambdaMPC = [lambdaPos, fliplr(lambdaNeg)];
fprintf('MPC start values (Im) at mu = %g:\n',mu_paramVec(1));
fprintf('  %+.4f',imag(lambdaMPC(1,:))); fprintf('\n');

% Floquet real-part branches with the same stable/unstable swap as in the MPC plot
sigmaBranch1 = sL.*~swapUD + sU.*swapUD;   % stable in the 1st lock
sigmaBranch2 = sU.*~swapUD + sL.*swapUD;   % unstable in the 1st lock

%% Export to Excel
excelFile = fullfile(excel_files,[strrep(cacheStem,'.','dot'),'.xlsx']);

plotData = [muPlot, sigmaBranch1, sigmaBranch2, nuExact(:), ...
    sigmaColl, sigmaHigh, sigmaLow, sigmaDiff(:), ...
    nuColl, nuHigh, nuLow, nuDiff(:)];
plotNames = {'mu','sigma_Floquet_1','sigma_Floquet_2','nu_Floquet', ...
    'sigma_Collective_1','sigma_Collective_2', ...
    'sigma_High_1','sigma_High_2','sigma_Low_1','sigma_Low_2', ...
    'sigma_Differential', ...
    'nu_Collective_1','nu_Collective_2','nu_High_1','nu_High_2', ...
    'nu_Low_1','nu_Low_2','nu_Differential'};
writetable(array2table(plotData,'VariableNames',plotNames),excelFile, ...
    'Sheet','PlotData','WriteMode','overwritesheet','UseExcel',false);

namesSigma = arrayfun(@(k) sprintf('sigma_%d',k),1:AnzGl,'UniformOutput',false);
namesNu    = arrayfun(@(k) sprintf('nu_continued_%d',k),1:AnzGl,'UniformOutput',false);
writetable(array2table([muPlot,CharExRe,CharExImRaw], ...
    'VariableNames',[{'mu'},namesSigma,namesNu]),excelFile, ...
    'Sheet','FloquetExponents','WriteMode','overwritesheet','UseExcel',false);

namesMPC = arrayfun(@(k) sprintf('nu_MPC_%d',k),1:AnzGl,'UniformOutput',false);
writetable(array2table([muPlot,real(lambdaMPC),imag(lambdaMPC)], ...
    'VariableNames',[{'mu'},namesSigma,namesMPC]),excelFile, ...
    'Sheet','MPCExponents','WriteMode','overwritesheet','UseExcel',false);

namesMultRe = arrayfun(@(k) sprintf('mult_real_%d',k),1:AnzGl,'UniformOutput',false);
namesMultIm = arrayfun(@(k) sprintf('mult_imag_%d',k),1:AnzGl,'UniformOutput',false);
writetable(array2table([muPlot,real(CharMult),imag(CharMult)], ...
    'VariableNames',[{'mu'},namesMultRe,namesMultIm]),excelFile, ...
    'Sheet','Multipliers','WriteMode','overwritesheet','UseExcel',false);

namesApproxRe = arrayfun(@(k) sprintf('approx_real_%d',k),1:6,'UniformOutput',false);
namesApproxIm = arrayfun(@(k) sprintf('approx_imag_%d',k),1:6,'UniformOutput',false);
namesDiffRe   = arrayfun(@(k) sprintf('diff_real_%d',k),1:2,'UniformOutput',false);
namesDiffIm   = arrayfun(@(k) sprintf('diff_imag_%d',k),1:2,'UniformOutput',false);
writetable(array2table([muPlot,real(lambdaApprox),imag(lambdaApprox), ...
    real(lambdaDiff),imag(lambdaDiff)], ...
    'VariableNames',[{'mu'},namesApproxRe,namesApproxIm,namesDiffRe,namesDiffIm]), ...
    excelFile,'Sheet','ApproxEigenvalues','WriteMode','overwritesheet','UseExcel',false);

writetable(table(muPlot,cond_A(:),gapExact(:),'VariableNames', ...
    {'mu','MonodromyConditionNumber','MinimumExponentGap'}),excelFile, ...
    'Sheet','Diagnostics','WriteMode','overwritesheet','UseExcel',false);

parameterNames = {'gamma';'d2';'d3';'d4';'ebeta';'nu0';'Blatt'; ...
    'MuMin';'MuMax';'SW';'T';'RelTol';'AbsTol';'MaxStep'; ...
    'splitTolerance';'splitMuTolerance';'muSplit';'gapSplit'};
parameterValues = [gamma;d2;d3;d4;ebeta;nu0;Blatt; ...
    MuMin;MuMax;SW;T;options2.RelTol;options2.AbsTol;options2.MaxStep; ...
    splitTolerance;splitMuTolerance;muSplit;gapSplit];
writetable(table(parameterNames,parameterValues,'VariableNames', ...
    {'Parameter','Value'}),excelFile,'Sheet','Parameters', ...
    'WriteMode','overwritesheet','UseExcel',false);
fprintf('Saved Excel results to:\n%s\n',excelFile);

%% Figure 1: real and imaginary parts
numXTicks = 11;
xTicks = linspace(MuMin,MuMax,numXTicks);
xTickLabels = compose('%.2f',xTicks);

cExact = [0.00 0.00 0.55];
cColl  = [0.00 0.40 0.00];
cHigh  = [0.90 0.20 0.05];
cLow   = [0.70 0.00 0.60];
cDiff  = [0.95 0.60 0.00];

fig = figure('Color','w', ...
    'Name',sprintf('Characteristic exponents, gamma = %.3f, w0b = %.3f, MuMax = %g', ...
    gamma,nu0,MuMax),'NumberTitle','off','Position',[150 100 950 740]);
tl = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');

ax1 = nexttile(tl); hold(ax1,'on'); box(ax1,'on');
plot(ax1,muPlot,sigmaColl,'--','Color',cColl,'LineWidth',1.2);
plot(ax1,muPlot,sigmaHigh,'-.','Color',cHigh,'LineWidth',1.2);
plot(ax1,muPlot,sigmaLow,'--','Color',cLow,'LineWidth',1.2);
plot(ax1,muPlot,sigmaDiff,':','Color',cDiff,'LineWidth',1.5);
plot(ax1,muPlot,sigmaBranch1,'-','Color',cExact,'LineWidth',1.8);
plot(ax1,muPlot,sigmaBranch2,'--','Color',cExact,'LineWidth',1.8);
if isfinite(muSplit)
    xline(ax1,muSplit,'--','Color',[0.5 0.5 0.5],'LineWidth',1.5, ...
        'Label',sprintf('\\mu_{split} = %.4f',muSplit), ...
        'LabelHorizontalAlignment','left','Interpreter','tex');
end
ylabel(ax1,'Real part \sigma [-]','Interpreter','tex','FontSize',15,'FontWeight','bold');
title(ax1,sprintf('g = %.3f, w_{0b} = %.3f, \\mu_{max} = %g',gamma,nu0,MuMax), ...
    'Interpreter','tex','FontSize',13);
set(ax1,'XLim',[MuMin MuMax],'XTick',xTicks,'XTickLabel',xTickLabels, ...
    'XTickLabelRotation',0,'YLimMode','auto','YTickMode','auto', ...
    'FontName','Arial','FontSize',12,'LineWidth',1.1,'TickDir','out');
ax1.XAxis.Exponent = 0;
grid(ax1,'off');

ax2 = nexttile(tl); hold(ax2,'on'); box(ax2,'on');
plot(ax2,muPlot,nuColl,'--','Color',cColl,'LineWidth',1.2);
plot(ax2,muPlot,nuHigh,'-.','Color',cHigh,'LineWidth',1.2);
plot(ax2,muPlot,nuLow,'--','Color',cLow,'LineWidth',1.2);
plot(ax2,muPlot,nuDiff,':','Color',cDiff,'LineWidth',1.5);
plot(ax2,muPlot,nuExact,'-','Color',cExact,'LineWidth',1.8);
if isfinite(muSplit)
    xline(ax2,muSplit,'--','Color',[0.5 0.5 0.5],'LineWidth',1.5, ...
        'Label',sprintf('\\mu_{split} = %.4f',muSplit), ...
        'LabelHorizontalAlignment','left','Interpreter','tex');
end
xlabel(ax2,'Advance ratio \mu [-]','Interpreter','tex','FontSize',15,'FontWeight','bold');
ylabel(ax2,'Imaginary part \nu [-]','Interpreter','tex','FontSize',15,'FontWeight','bold');
set(ax2,'XLim',[MuMin MuMax],'XTick',xTicks,'XTickLabel',xTickLabels, ...
    'XTickLabelRotation',0,'YLimMode','auto','YTickMode','auto', ...
    'FontName','Arial','FontSize',12,'LineWidth',1.1,'TickDir','out');
ax2.XAxis.Exponent = 0;
grid(ax2,'off');
linkaxes([ax1 ax2],'x');

hExact  = plot(ax2,NaN,NaN,'-','Color',cExact,'LineWidth',1.8);
hExact2 = plot(ax2,NaN,NaN,'--','Color',cExact,'LineWidth',1.8);
hColl  = plot(ax2,NaN,NaN,'--','Color',cColl,'LineWidth',1.2);
hHigh  = plot(ax2,NaN,NaN,'-.','Color',cHigh,'LineWidth',1.2);
hLow   = plot(ax2,NaN,NaN,'--','Color',cLow,'LineWidth',1.2);
hDiff  = plot(ax2,NaN,NaN,':','Color',cDiff,'LineWidth',1.5);
lgd = legend(ax2,[hExact hExact2 hColl hHigh hLow hDiff], ...
    {'Floquet \sigma_1','Floquet \sigma_2','Collective eigenvalue', ...
    'High frequency','Low frequency','Differential eigenvalue'}, ...
    'Orientation','horizontal','FontSize',10);
lgd.Layout.Tile = 'south';

svgname = sprintf('MBC_gamma%g_w0b%g_mu%2.1f_SW%2.4f.svg',gamma,nu0,MuMax,SW);
svgfile = fullfile(svg_files,strrep(svgname,'.','dot'));
drawnow;
print(fig,svgfile,'-dsvg','-painters');
fprintf('Saved figure to:\n%s\n',svgfile);

%% Figure 2: MPC complex-plane plot
figC = figure('Color','w', ...
    'Name',sprintf('MPC exponents, gamma = %.3f, w0b = %.3f, MuMax = %g', ...
    gamma,nu0,MuMax),'NumberTitle','off','Position',[150 100 950 720]);
axC = axes(figC); hold(axC,'on'); box(axC,'on');

branchColors = [ ...
    0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; ...
    0.47 0.67 0.19; 0.30 0.75 0.93; 0.64 0.08 0.18; 0.15 0.15 0.15];
if AnzGl > size(branchColors,1), branchColors = lines(AnzGl); end

for k = 1:AnzGl
    scatter(axC,real(lambdaMPC(:,k)),imag(lambdaMPC(:,k)),18, ...
        branchColors(k,:),'filled','MarkerFaceAlpha',0.65, ...
        'MarkerEdgeColor','none', ...
        'DisplayName',sprintf('Branch %d (start offset %+d)',k,mpcOffsets(k)));
end
scatter(axC,real(lambdaMPC(1,:)),imag(lambdaMPC(1,:)),45,'k','^', ...
    'LineWidth',1.2,'DisplayName',sprintf('\\mu = %g (Start)',MuMin));
scatter(axC,real(lambdaMPC(end,:)),imag(lambdaMPC(end,:)),45,'k','v', ...
    'LineWidth',1.2,'DisplayName',sprintf('\\mu = %g (End)',MuMax));

if isfinite(muSplit)
    [~,iS] = min(abs(mu_paramVec - muSplit));
    row = lambdaMPC(iS,:);
    dRe = real(row) - real(row).';
    dIm = imag(row) - imag(row).';
    Dm  = hypot(dRe,dIm - round(dIm));      % distance modulo 1/rev
    Dm(eye(AnzGl) == 1) = inf;
    [~,li] = min(Dm(:));
    [iB,jB] = ind2sub([AnzGl AnzGl],li);
    scatter(axC,real(row(iB)),imag(row(iB)),90,'k','o', ...
        'MarkerFaceColor','w','LineWidth',1.6, ...
        'DisplayName',sprintf('\\mu_{split} = %.4f (Branch %d)',muSplit,iB));
    scatter(axC,real(row(jB)),imag(row(jB)),90,'k','s', ...
        'MarkerFaceColor','w','LineWidth',1.6, ...
        'DisplayName',sprintf('\\mu_{split} = %.4f (Branch %d)',muSplit,jB));
    text(axC,real(row(iB)),imag(row(iB)), ...
        sprintf('   \\mu_{split} = %.4f',muSplit), ...
        'FontSize',11,'FontWeight','bold','Interpreter','tex');
end

xlabel(axC,'Real part \sigma [-]','Interpreter','tex','FontSize',15,'FontWeight','bold');
ylabel(axC,'Imaginary part \nu [-]','Interpreter','tex','FontSize',15,'FontWeight','bold');
title(axC,sprintf('MPC exponents: g = %.3f, w_{0b} = %.3f, \\mu_{max} = %g', ...
    gamma,nu0,MuMax),'Interpreter','tex','FontSize',13);
legend(axC,'Location','eastoutside','FontSize',10);
set(axC,'FontName','Arial','FontSize',12,'LineWidth',1.1,'TickDir','out');
grid(axC,'on');
yMin = floor(min(imag(lambdaMPC(:))));
yMax = ceil(max(imag(lambdaMPC(:))));
yticks(axC,yMin:1:yMax);
drawnow;

svgCname = sprintf('MBC_complex_plane_MPC_gamma%g_w0b%g_mu%2.1f_SW%2.4f.svg', ...
    gamma,nu0,MuMax,SW);
svgCfile = fullfile(svg_files,strrep(svgCname,'.','dot'));
print(figC,svgCfile,'-dsvg','-painters');
fprintf('Saved complex-plane figure to:\n%s\n',svgCfile);

end % MuMaxList loop
end % nu0List loop

%% Function: minimum distance between characteristic exponents
function gap = minPairwiseDistance(lambdaRow)
n = numel(lambdaRow);
gap = inf;
for i = 1:n-1
    for j = i+1:n
        gap = min(gap,abs(lambdaRow(i) - lambdaRow(j)));
    end
end
end

%% Function: eigenvalue splitting gap at one mu value
function gap = computeSplittingGap(mu_param,gamma,d2,d3,d4, ...
    ebeta,nu0,Blatt,T,AnzGl,options2)
Diagonal = eye(AnzGl);
Monodromie = zeros(AnzGl);
for k = 1:AnzGl
    sol = ode45(@(psi,x) SchlagDGL(psi,x,gamma,d2,d3,d4, ...
        mu_param,ebeta,nu0,Blatt),[0 T],Diagonal(:,k),options2);
    Monodromie(:,k) = deval(sol,T);
end
charMult = eig(Monodromie);
sigma = log(abs(charMult))/T;
nu = angle(charMult)/T;
gap = minPairwiseDistance(sigma + 1i*nu);
end

%% Function: MPC exponents with branch tracking and harmonic offsets
function lambdaMPC = computeMPCExponents(CharMult,CharExRe,T,offsets)
[nMu,n] = size(CharMult);
nuPrin = angle(CharMult)/T;                   % principal value, (-0.5, 0.5]
lambdaMPC = complex(zeros(nMu,n));

% Start: sort by principal nu (descending), then by sigma (descending)
[~,ord] = sortrows([nuPrin(1,:).',CharExRe(1,:).'],[-1 -2]);
nuPrev  = nuPrin(1,ord) + offsets(:).';
sigPrev = CharExRe(1,ord);
lambdaMPC(1,:) = sigPrev + 1i*nuPrev;

for idx = 2:nMu
    nuNew  = nuPrin(idx,:);
    sigNew = CharExRe(idx,:);
    dNu  = nuNew - nuPrev.';                  % rows: previous branch, cols: new eig
    dNu  = dNu - round(dNu);                  % wrap to +-0.5
    dSig = sigNew - sigPrev.';
    cost = hypot(dSig,dNu);
    M = matchpairs(cost,1e3);                 % optimal branch assignment
    [~,s] = sort(M(:,1));
    jNew = M(s,2).';
    nuPrev  = nuPrev + dNu(sub2ind([n n],1:n,jNew));
    sigPrev = sigNew(jNew);
    lambdaMPC(idx,:) = sigPrev + 1i*nuPrev;
end
end

%% Helper function
function V = normalizeColumns(V)
columnNorm = sqrt(sum(abs(V).^2,1));
V = bsxfun(@rdivide,V,max(columnNorm,eps));
end

%% Function: physical flap frequency (locks are always left upward)
function nuPhys = physicalFrequency(CharMult,sigUp,sigLo,nuStart,tolLock)
nMu    = size(CharMult,1);
nuPhys = zeros(nMu,1);
base = round(nuStart);
s    = sign(nuStart - base); if s == 0, s = 1; end
wasLocked = false;
nuLock = NaN;
for idx = 1:nMu
    p = max(abs(angle(CharMult(idx,:))))/(2*pi);       % in [0, 0.5]
    locked = (sigUp(idx) - sigLo(idx)) > tolLock;      % real multipliers
    if locked
        cls = 0.5*(p > 0.25);      % 0: positive real (integer), 0.5: negative real (half)
        if ~wasLocked
            if idx == 1, nuRef = nuStart; else, nuRef = nuPhys(idx-1); end
            nuLock = cls + round(nuRef - cls);         % nearest lock value of this type
        elseif abs(mod(nuLock,1) - cls) > 0.25
            nuLock = nuLock + 0.5;                     % lock type changed between grid points
        end
        nuPhys(idx) = nuLock;
    else
        if wasLocked                                    % leave lock upward
            if abs(nuLock - round(nuLock)) < 0.25       % integer lock
                base = nuLock;       s = +1;
            else                                        % half-integer lock
                base = nuLock + 0.5; s = -1;
            end
        end
        nuPhys(idx) = base + s*p;
    end
    wasLocked = locked;
end
end