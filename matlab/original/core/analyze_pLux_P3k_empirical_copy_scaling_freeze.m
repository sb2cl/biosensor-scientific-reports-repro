%% analyze_pLux_P3k_empirical_copy_scaling_freeze.m
% pLux P3k - FINAL EMPIRICAL COPY-SCALING / DISCREPANCY FREEZE GATE
%
% PURPOSE
%   Final no-fit analysis after P3j. This script deliberately stops adding
%   mechanistic parameters and separates two questions:
%
%   1) EMPIRICAL COPY SCALING
%      Is the observed DR_H/DR_L compatible with the independently measured
%      copy-number ratio CN_H/CN_L after propagating uncertainty in both the
%      experimental DR ratio and the independent CN_H coordinate?
%
%   2) FROZEN-MODEL DISCREPANCY
%      With the P3i LC-anchored dynamic model frozen, is the predicted
%      DR_H/DR_L distribution compatible with the experimental bootstrap?
%
%   EC50_H/EC50_L is summarized independently as an experimental threshold
%   shift. No exact-invariance claim is forced; probabilities within +/-10%%
%   and +/-20%% of unity are reported as descriptive diagnostics.
%
% IMPORTANT
%   - NO parameter fitting.
%   - NO ODE integration.
%   - NO new biological mechanism.
%   - Uses only P3j stored Monte Carlo / bootstrap samples.
%   - Experimental and genetic-coordinate uncertainties are sampled
%     independently, as they arise from independent measurements.
%
% OUTPUT
%   ./pLux_P3k_empirical_copy_scaling_freeze/
%       pLux_P3k_empirical_scaling_by_pair_*.csv
%       pLux_P3k_final_gate_*.csv
%       Data_pLux_P3k_empirical_copy_scaling_freeze_*.mat
%
% Figures are screen-only diagnostics; no graphics are exported.
%
% 2026-09-26

clearvars
clc
rng(20260926,'twister');

fprintf('\n============================================================\n');
fprintf('pLux P3k FINAL EMPIRICAL COPY-SCALING / DISCREPANCY FREEZE\n');
fprintf('NO REFIT | NO NEW MECHANISM | JOINT UNCERTAINTY ANALYSIS\n');
fprintf('============================================================\n\n');

%% ------------------------------------------------------------------------
% SETTINGS
% -------------------------------------------------------------------------
p3jDir = fullfile(pwd,'pLux_P3j_copy_coordinate_uncertainty');
outDir = fullfile(pwd,'pLux_P3k_empirical_copy_scaling_freeze');

nJoint = 100000;
corePairs = 2:5;
cleanCorePairs = [2 3 5];   % excludes J61100 low-output/background-sensitive edge
lowOutputEdgePair = 4;
anomalyPair = 1;
makeFigures = true;

if ~exist(outDir,'dir')
    mkdir(outDir);
end

%% ------------------------------------------------------------------------
% LOAD LATEST P3j STATE
% -------------------------------------------------------------------------
p3jFiles = dir(fullfile(p3jDir,'Data_pLux_P3j_copy_coordinate_uncertainty_*.mat'));
assert(~isempty(p3jFiles), ...
    'No P3j MAT file found in %s. Run analyze_pLux_P3j_copy_coordinate_uncertainty first.',p3jDir);
[~,iNewest] = max([p3jFiles.datenum]);
p3jFile = fullfile(p3jFiles(iNewest).folder,p3jFiles(iNewest).name);

fprintf('Using P3j source:\n');
fprintf('  %s\n\n',p3jFile);

S = load(p3jFile,'Tpair','Tgate','MCStore','CNlow','CNhigh_mean','CNhigh_sd');
required = {'Tpair','MCStore','CNlow','CNhigh_mean','CNhigh_sd'};
for k = 1:numel(required)
    assert(isfield(S,required{k}),'P3j file is missing variable %s.',required{k});
end

Tpair = S.Tpair;
MCStore = S.MCStore;
CNlow = S.CNlow;
CNhigh_mean = S.CNhigh_mean;
CNhigh_sd = S.CNhigh_sd;

fprintf('Independent copy-number coordinate:\n');
fprintf('  CN_low = %.6g\n',CNlow);
fprintf('  CN_high = %.6g +/- %.6g\n',CNhigh_mean,CNhigh_sd);
fprintf('  central CN_high/CN_low = %.6g\n',CNhigh_mean/CNlow);
fprintf('Joint Monte Carlo draws per pair = %d\n\n',nJoint);

%% ------------------------------------------------------------------------
% JOINT UNCERTAINTY ANALYSIS
% -------------------------------------------------------------------------
Rows = cell(0,33);
JointStore = struct();

for ii = 1:height(Tpair)
    e = Tpair.Experiment(ii);
    rbs = string(Tpair.RBS(ii));
    role = string(Tpair.Role(ii));

    key = matlab.lang.makeValidName(sprintf('Pair%d_%s',e,char(rbs)));
    assert(isfield(MCStore,key),'MCStore is missing field %s.',key);
    M = MCStore.(key);

    expDR = local_positive_finite(M.ExperimentalDRRatioBootstrap);
    expEC = local_positive_finite(M.ExperimentalEC50RatioBootstrap);
    predDR = local_positive_finite(M.PredictedDRRatio);
    cnh = local_positive_finite(M.CNhighSamples);

    assert(~isempty(expDR),'Empty experimental DR-ratio bootstrap for %s.',rbs);
    assert(~isempty(expEC),'Empty experimental EC50-ratio bootstrap for %s.',rbs);
    assert(~isempty(predDR),'Empty predicted DR-ratio sample for %s.',rbs);
    assert(~isempty(cnh),'Empty CN_high sample for %s.',rbs);

    % Independent sampling: experiment bootstrap and genetic coordinate are
    % independent sources of uncertainty.
    iExpDR = randi(numel(expDR),nJoint,1);
    iExpEC = randi(numel(expEC),nJoint,1);
    iCN = randi(numel(cnh),nJoint,1);
    iPred = randi(numel(predDR),nJoint,1);
    iExpForModel = randi(numel(expDR),nJoint,1);

    cnRatio = cnh(iCN)./CNlow;
    obsDR = expDR(iExpDR);
    obsEC = expEC(iExpEC);
    predDRjoint = predDR(iPred);
    obsDRforModel = expDR(iExpForModel);

    % Empirical realization of the independently measured CN scaling.
    % 1 = proportional DR scaling with copy number.
    scaleReal = obsDR ./ cnRatio;
    dScale = log2(scaleReal);

    % Frozen-model discrepancy. 0 = predicted and observed DR ratios agree.
    dModel = log2(predDRjoint ./ obsDRforModel);

    % Experimental threshold shift. 0 = exact EC50 invariance.
    dEC = log2(obsEC);

    [scaleMed,scaleLo,scaleHi] = local_summary(scaleReal);
    [dScaleMed,dScaleLo,dScaleHi] = local_summary(dScale);
    [dModelMed,dModelLo,dModelHi] = local_summary(dModel);
    [ecMed,ecLo,ecHi] = local_summary(obsEC);
    [dECMed,dECLo,dECHi] = local_summary(dEC);
    [cnMed,cnLo,cnHi] = local_summary(cnRatio);

    cnScaleCompat = (scaleLo <= 1) && (scaleHi >= 1);
    if cnScaleCompat
        scalingClass = "CN_SCALING_COMPATIBLE";
    elseif scaleHi < 1
        scalingClass = "SUBPROPORTIONAL";
    elseif scaleLo > 1
        scalingClass = "SUPERPROPORTIONAL";
    else
        scalingClass = "UNRESOLVED";
    end

    modelCompat = (dModelLo <= 0) && (dModelHi >= 0);
    if modelCompat
        modelClass = "MODEL_COMPATIBLE";
    elseif dModelLo > 0
        modelClass = "MODEL_OVERPREDICTS";
    elseif dModelHi < 0
        modelClass = "MODEL_UNDERPREDICTS";
    else
        modelClass = "MODEL_UNRESOLVED";
    end

    ecExactCompat = (ecLo <= 1) && (ecHi >= 1);

    pScaleBelow1 = mean(scaleReal < 1);
    pScaleBelowHalf = mean(scaleReal < 0.5);
    pScaleBelowQuarter = mean(scaleReal < 0.25);
    pModelOver = mean(dModel > 0);
    pECwithin10 = mean(obsEC >= 0.9 & obsEC <= 1.1);
    pECwithin20 = mean(obsEC >= 0.8 & obsEC <= 1.2);

    % A descriptive compression factor relative to ideal CN scaling.
    % Values >1 mean observed amplification is lower than CN-proportional.
    compressionFactor = 1./scaleMed;

    Rows(end+1,:) = { ...
        e,rbs,role, ...
        cnMed,cnLo,cnHi, ...
        scaleMed,scaleLo,scaleHi,dScaleMed,dScaleLo,dScaleHi, ...
        cnScaleCompat,scalingClass,pScaleBelow1,pScaleBelowHalf,pScaleBelowQuarter,compressionFactor, ...
        dModelMed,dModelLo,dModelHi,modelCompat,modelClass,pModelOver, ...
        ecMed,ecLo,ecHi,dECMed,dECLo,dECHi,ecExactCompat,pECwithin10,pECwithin20}; %#ok<AGROW>

    JointStore.(key) = struct( ...
        'CNratio',cnRatio, ...
        'ObservedDRratio',obsDR, ...
        'CopyScalingRealization',scaleReal, ...
        'DeltaLog2CopyScaling',dScale, ...
        'ModelMinusObservedLog2DRratio',dModel, ...
        'ObservedEC50ratio',obsEC, ...
        'DeltaLog2EC50ratio',dEC);

    fprintf('------------------------------------------------------------\n');
    fprintf('Pair Exp%d | %s | %s\n',e,rbs,role);
    fprintf('  CN scaling realization = %.4g [%.4g, %.4g] | class: %s\n', ...
        scaleMed,scaleLo,scaleHi,scalingClass);
    fprintf('  P(realization < 1) = %.4f | P(<0.5) = %.4f | P(<0.25) = %.4f\n', ...
        pScaleBelow1,pScaleBelowHalf,pScaleBelowQuarter);
    fprintf('  Frozen-model log2(pred/obs DR ratio) = %.4g [%.4g, %.4g] | %s\n', ...
        dModelMed,dModelLo,dModelHi,modelClass);
    fprintf('  Experimental EC50 H/L = %.4g [%.4g, %.4g]\n',ecMed,ecLo,ecHi);
    fprintf('  P(EC50 H/L within +/-10%%) = %.4f | within +/-20%% = %.4f\n\n', ...
        pECwithin10,pECwithin20);
end

Tfreeze = cell2table(Rows,'VariableNames',{ ...
    'Experiment','RBS','Role', ...
    'CNratioMedian','CNratioCI2p5','CNratioCI97p5', ...
    'ScaleRealMedian','ScaleRealCI2p5','ScaleRealCI97p5', ...
    'DeltaScaleLog2Median','DeltaScaleLog2CI2p5','DeltaScaleLog2CI97p5', ...
    'CNScaling95Compatible','CNScalingClass','ProbScaleBelow1','ProbScaleBelowHalf','ProbScaleBelowQuarter','CompressionFactorMedian', ...
    'ModelDRerrLog2Median','ModelDRerrLog2CI2p5','ModelDRerrLog2CI97p5', ...
    'ModelDR95Compatible','ModelDRClass','ProbModelOverpredict', ...
    'ExpEC50ratioMedian','ExpEC50ratioCI2p5','ExpEC50ratioCI97p5', ...
    'DeltaEC50Log2Median','DeltaEC50Log2CI2p5','DeltaEC50Log2CI97p5', ...
    'EC50Exact95Compatible','ProbEC50Within10pct','ProbEC50Within20pct'});

%% ------------------------------------------------------------------------
% FINAL GATE SUMMARY
% -------------------------------------------------------------------------
Tcore = Tfreeze(ismember(Tfreeze.Experiment,corePairs),:);
Tclean = Tfreeze(ismember(Tfreeze.Experiment,cleanCorePairs),:);

Tgate = table( ...
    mean(Tcore.CNScaling95Compatible), ...
    mean(Tclean.CNScaling95Compatible), ...
    mean(string(Tcore.CNScalingClass)=="SUBPROPORTIONAL"), ...
    mean(string(Tclean.CNScalingClass)=="SUBPROPORTIONAL"), ...
    median(abs(Tcore.DeltaScaleLog2Median),'omitnan'), ...
    median(abs(Tclean.DeltaScaleLog2Median),'omitnan'), ...
    mean(Tcore.ModelDR95Compatible), ...
    mean(Tclean.ModelDR95Compatible), ...
    median(abs(Tcore.ModelDRerrLog2Median),'omitnan'), ...
    median(abs(Tclean.ModelDRerrLog2Median),'omitnan'), ...
    median(Tcore.ProbEC50Within10pct,'omitnan'), ...
    median(Tcore.ProbEC50Within20pct,'omitnan'), ...
    'VariableNames',{ ...
    'FracCoreCNScalingCompatible', ...
    'FracCleanCNScalingCompatible', ...
    'FracCoreSubproportional', ...
    'FracCleanSubproportional', ...
    'MedianAbsCoreDeltaScaleLog2', ...
    'MedianAbsCleanDeltaScaleLog2', ...
    'FracCoreFrozenModelDRCompatible', ...
    'FracCleanFrozenModelDRCompatible', ...
    'MedianAbsCoreModelDRerrLog2', ...
    'MedianAbsCleanModelDRerrLog2', ...
    'MedianCoreProbEC50Within10pct', ...
    'MedianCoreProbEC50Within20pct'});

fprintf('\n============================================================\n');
fprintf('P3k FINAL EMPIRICAL COPY-SCALING TABLE\n');
fprintf('============================================================\n');
disp(Tfreeze);

fprintf('\n============================================================\n');
fprintf('P3k FINAL FREEZE GATE\n');
fprintf('============================================================\n');
disp(Tgate);

fprintf('\nFreeze interpretation rules:\n');
fprintf('  - CN_SCALING_COMPATIBLE means the joint 95%% interval of\n');
fprintf('    (observed DR_H/DR_L)/(CN_H/CN_L) contains 1.\n');
fprintf('  - SUBPROPORTIONAL means the entire joint 95%% interval is below 1.\n');
fprintf('  - MODEL_COMPATIBLE means the joint 95%% interval of log2(pred/obs)\n');
fprintf('    for DR_H/DR_L contains 0 after CN-coordinate propagation.\n');
fprintf('  - EC50 exact-invariance and practical-neighborhood metrics are kept\n');
fprintf('    separate; a small statistically resolved shift is not called a\n');
fprintf('    biologically large threshold change by construction.\n');
fprintf('  - J61100 remains a low-output/background-sensitive edge.\n');
fprintf('  - B0030 remains an external collapse edge.\n');
fprintf('  - No further pLux mechanism should be added on the basis of this gate.\n\n');

%% ------------------------------------------------------------------------
% SCREEN-ONLY DIAGNOSTIC FIGURES
% -------------------------------------------------------------------------
if makeFigures
    try
        x = 1:height(Tfreeze);

        figure('Name','P3k empirical copy-scaling realization','Color','w');
        errorbar(x,Tfreeze.ScaleRealMedian, ...
            Tfreeze.ScaleRealMedian-Tfreeze.ScaleRealCI2p5, ...
            Tfreeze.ScaleRealCI97p5-Tfreeze.ScaleRealMedian, ...
            'o','LineStyle','none','LineWidth',1.2,'MarkerSize',6);
        hold on;
        yline(1,'--','CN-proportional scaling');
        set(gca,'YScale','log');
        set(gca,'XTick',x,'XTickLabel',cellstr(string(Tfreeze.RBS)));
        ylabel('(DR_H/DR_L) / (CN_H/CN_L)');
        title('Empirical realization of independent copy-number scaling');
        grid on;

        figure('Name','P3k frozen-model DR-ratio discrepancy','Color','w');
        errorbar(x,Tfreeze.ModelDRerrLog2Median, ...
            Tfreeze.ModelDRerrLog2Median-Tfreeze.ModelDRerrLog2CI2p5, ...
            Tfreeze.ModelDRerrLog2CI97p5-Tfreeze.ModelDRerrLog2Median, ...
            'o','LineStyle','none','LineWidth',1.2,'MarkerSize',6);
        hold on;
        yline(0,'--','prediction = experiment');
        set(gca,'XTick',x,'XTickLabel',cellstr(string(Tfreeze.RBS)));
        ylabel('log_2(predicted / observed DR ratio)');
        title('Frozen-model copy-transfer discrepancy');
        grid on;

        figure('Name','P3k experimental EC50 H/L','Color','w');
        errorbar(x,Tfreeze.ExpEC50ratioMedian, ...
            Tfreeze.ExpEC50ratioMedian-Tfreeze.ExpEC50ratioCI2p5, ...
            Tfreeze.ExpEC50ratioCI97p5-Tfreeze.ExpEC50ratioMedian, ...
            'o','LineStyle','none','LineWidth',1.2,'MarkerSize',6);
        hold on;
        yline(1,'--','no EC50 shift');
        set(gca,'XTick',x,'XTickLabel',cellstr(string(Tfreeze.RBS)));
        ylabel('EC50_H / EC50_L');
        title('Experimental threshold shift across copy number');
        grid on;
    catch ME
        warning('P3k:FigureFailure','Screen-only figure generation failed: %s',ME.message);
    end
end

%% ------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
stamp = datestr(now,'yyyymmdd_HHMMSS');
writetable(Tfreeze,fullfile(outDir,['pLux_P3k_empirical_scaling_by_pair_' stamp '.csv']));
writetable(Tgate,fullfile(outDir,['pLux_P3k_final_gate_' stamp '.csv']));

save(fullfile(outDir,['Data_pLux_P3k_empirical_copy_scaling_freeze_' stamp '.mat']), ...
    'Tfreeze','Tgate','JointStore','Tpair','CNlow','CNhigh_mean','CNhigh_sd', ...
    'nJoint','corePairs','cleanCorePairs','lowOutputEdgePair','anomalyPair','p3jFile','-v7.3');

fprintf('Saved P3k outputs to:\n');
fprintf('  %s\n',outDir);
fprintf('\nDONE. Final no-fit pLux copy-scaling freeze gate complete.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================
function x = local_positive_finite(x)
    x = x(:);
    x = x(isfinite(x) & x>0);
end

function [med,lo,hi] = local_summary(x)
    x = x(:);
    x = x(isfinite(x));
    assert(~isempty(x),'Cannot summarize an empty sample.');
    med = local_quantile(x,0.50);
    lo = local_quantile(x,0.025);
    hi = local_quantile(x,0.975);
end

function q = local_quantile(x,p)
    x = sort(x(:));
    n = numel(x);
    assert(n>=1,'Empty input to local_quantile.');
    if n==1
        q = x(1);
        return
    end
    h = 1 + (n-1)*p;
    i = floor(h);
    f = h-i;
    if i>=n
        q = x(n);
    else
        q = x(i) + f*(x(i+1)-x(i));
    end
end
