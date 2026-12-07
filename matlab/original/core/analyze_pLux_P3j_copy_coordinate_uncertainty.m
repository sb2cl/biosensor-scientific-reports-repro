%% analyze_pLux_P3j_copy_coordinate_uncertainty.m
% pLux P3j - INDEPENDENT COPY-NUMBER COORDINATE UNCERTAINTY PROPAGATION
%
% PURPOSE
%   Final robustness gate for the pair-anchored LC -> HC pLux transfer analysis.
%   P3i calibrates each LOW-copy architecture only to its LC primary features
%   and predicts the matched HIGH-copy construct without HC refitting.
%
%   P3j DOES NOT fit any new biological parameter. It propagates only the
%   independently characterized uncertainty of the HIGH-copy plasmid copy
%   number through the frozen P3i model and asks whether that uncertainty is
%   sufficient to explain the observed HC/LC feature ratios.
%
% INDEPENDENT GENETIC COORDINATE
%   CN_low  = 5 (fixed pSC101 coordinate)
%   CN_high = 22.56 +/- 2.167 (independently characterized high-copy backbone)
%
% SCIENTIFIC ROLE
%   - This is an uncertainty-propagation / compatibility test, NOT a rescue fit.
%   - P3i parameters remain frozen.
%   - HC measurements never enter model calibration.
%   - Experimental uncertainty comes from the frozen P2 bootstrap.
%   - Model uncertainty here is ONLY the independent CN_high uncertainty;
%     parameter/posterior uncertainty is intentionally not introduced.
%
% PRIMARY OUTPUTS
%   For each RBS pair:
%     * observed DR_H/DR_L bootstrap median + 95%% interval
%     * predicted DR_H/DR_L distribution induced by CN_high uncertainty
%     * observed EC50_H/EC50_L bootstrap median + 95%% interval
%     * predicted EC50_H/EC50_L distribution induced by CN_high uncertainty
%     * interval-overlap and probability-of-falling-in-experimental-95%% metrics
%
% EXPECTED INTERPRETATION
%   CN uncertainty can broaden a quantitatively compatible transfer regime,
%   but should not be able to rescue multi-fold compression/collapse if those
%   discrepancies are genuinely structural/context-dependent.
%
% OUTPUT
%   ./pLux_P3j_copy_coordinate_uncertainty/
%       pLux_P3j_CN_uncertainty_by_pair_*.csv
%       pLux_P3j_core_gate_*.csv
%       Data_pLux_P3j_copy_coordinate_uncertainty_*.mat
%
% No graphics are exported. Figures are screen-only diagnostics.
%
% 2026-09-26

clearvars
clc
rng(20260926,'twister');

fprintf('\n============================================================\n');
fprintf('pLux P3j INDEPENDENT COPY-NUMBER UNCERTAINTY PROPAGATION\n');
fprintf('FROZEN P3i LC FITS -> HC PREDICTION UNDER CN UNCERTAINTY\n');
fprintf('============================================================\n\n');

%% ------------------------------------------------------------------------
% SETTINGS
% -------------------------------------------------------------------------
p3iDir = fullfile(pwd,'pLux_P3i_feature_calibrated_copy_transfer');
p2Dir = fullfile(pwd,'pLux_P2_features');
outDir = fullfile(pwd,'pLux_P3j_copy_coordinate_uncertainty');

allPairs = 1:5;
corePairs = 2:5;
anomalyPair = 1;
lowOutputEdgePair = 4;   % J61100: retain as core table row but flag as low-output edge

% Independent high-copy coordinate from the previous host-aware characterization.
CNhigh_mean = 22.560;
CNhigh_sd = 2.167;
CNlow_expected = 5;

% Dense deterministic grid for expensive ODE evaluations, followed by cheap
% interpolation to a large Monte Carlo sample of the independent CN coordinate.
nCNgrid = 61;
gridNSD = 5;
nMC = 20000;
makeFigures = true;

if ~exist(outDir,'dir')
    mkdir(outDir);
end

%% ------------------------------------------------------------------------
% LOAD LATEST P3i STATE
% -------------------------------------------------------------------------
p3iFiles = dir(fullfile(p3iDir,'Data_pLux_P3i_feature_calibrated_copy_transfer_*.mat'));
assert(~isempty(p3iFiles), ...
    'No P3i MAT file found in %s. Run fit_pLux_P3i_feature_calibrated_copy_transfer first.',p3iDir);
[~,iNewest] = max([p3iFiles.datenum]);
p3iFile = fullfile(p3iFiles(iNewest).folder,p3iFiles(iNewest).name);

fprintf('Using P3i source:\n');
fprintf('  %s\n\n',p3iFile);

S3 = load(p3iFile,'PairFit','Tparams','Tlow','Thigh','Ttransfer','Tgate', ...
    'D','fixed','nHillFixed','CN_high','CN_low','CN_ratio_HL');
required = {'PairFit','Ttransfer','D','fixed','nHillFixed','CN_high','CN_low'};
for k = 1:numel(required)
    assert(isfield(S3,required{k}),'P3i file is missing variable %s.',required{k});
end

PairFit = S3.PairFit;
TtransferP3i = S3.Ttransfer;
D = S3.D;
fixed = S3.fixed;
nHillFixed = S3.nHillFixed;
CNhigh_P3i = S3.CN_high;
CNlow = S3.CN_low;

assert(abs(CNlow-CNlow_expected)<1e-9, ...
    'P3i CN_low is %.8g, expected %.8g.',CNlow,CNlow_expected);
assert(abs(CNhigh_P3i-CNhigh_mean)<1e-6, ...
    'P3i CN_high is %.8g but independent central coordinate is %.8g.',CNhigh_P3i,CNhigh_mean);

fprintf('Frozen P3i structure:\n');
fprintf('  nHill = %.6g\n',nHillFixed);
fprintf('  CN_low fixed = %.6g\n',CNlow);
fprintf('Independent CN_high coordinate:\n');
fprintf('  mean = %.6g | SD = %.6g\n\n',CNhigh_mean,CNhigh_sd);

%% ------------------------------------------------------------------------
% LOAD FROZEN P2 BOOTSTRAPS
% -------------------------------------------------------------------------
p2Files = dir(fullfile(p2Dir,'Data_pLux_P2_features_*.mat'));
assert(~isempty(p2Files),'No P2 MAT file found in %s.',p2Dir);
[~,iNewestP2] = max([p2Files.datenum]);
p2File = fullfile(p2Files(iNewestP2).folder,p2Files(iNewestP2).name);
S2 = load(p2File,'P2');
assert(isfield(S2,'P2'),'P2 MAT file does not contain P2.');
P2 = S2.P2;

fprintf('Using P2 source:\n');
fprintf('  %s\n\n',p2File);

%% ------------------------------------------------------------------------
% INDEPENDENT CN DISTRIBUTION AND ODE GRID
% -------------------------------------------------------------------------
CNgridLo = max(1e-6,CNhigh_mean-gridNSD*CNhigh_sd);
CNgridHi = CNhigh_mean+gridNSD*CNhigh_sd;
CNgrid = linspace(CNgridLo,CNgridHi,nCNgrid)';

CNsamples = CNhigh_mean + CNhigh_sd*randn(nMC,1);
while any(CNsamples<=0)
    bad = CNsamples<=0;
    CNsamples(bad) = CNhigh_mean + CNhigh_sd*randn(sum(bad),1);
end

nBelow = sum(CNsamples<CNgridLo);
nAbove = sum(CNsamples>CNgridHi);
CNsamplesInterp = min(max(CNsamples,CNgridLo),CNgridHi);

fprintf('CN propagation setup:\n');
fprintf('  ODE grid: %.6g to %.6g copies (%d nodes)\n',CNgridLo,CNgridHi,nCNgrid);
fprintf('  Monte Carlo draws: %d\n',nMC);
fprintf('  draws clipped to grid: below=%d | above=%d\n\n',nBelow,nAbove);

%% ------------------------------------------------------------------------
% PROPAGATE CN UNCERTAINTY WITH ALL P3i PARAMETERS FROZEN
% -------------------------------------------------------------------------
Rows = {};
GridStore = struct();
MCStore = struct();

for ii = 1:numel(allPairs)

    e = allPairs(ii);
    DDlow = D.(sprintf('Pair%d_Low',e));
    DDhigh0 = D.(sprintf('Pair%d_High',e));
    rbs = string(DDlow.RBS);

    if e==anomalyPair
        role = "EDGE_COLLAPSE_PROBE";
    elseif e==lowOutputEdgePair
        role = "CORE_LOW_OUTPUT_EDGE";
    else
        role = "CORE";
    end

    keyFit = matlab.lang.makeValidName(sprintf('Pair%d_%s',e,char(DDlow.RBS)));
    assert(isfield(PairFit,keyFit),'P3i PairFit missing %s.',keyFit);
    PF = PairFit.(keyFit);
    theta = PF.Theta;

    % Frozen low-copy model denominator from P3i.
    FLpred = local_primary_features(DDlow.Dose,PF.LowPredictedCurve);

    % Frozen experimental bootstrap ratio distributions from P2.
    keyC = sprintf('Pair%d_Contrast',e);
    assert(isfield(P2,keyC),'P2 missing %s.',keyC);
    BC = P2.(keyC);
    expDRratioBoot = local_inverse_positive(BC.PositiveDR_LowHigh);
    expECratioBoot = local_inverse_positive(BC.EC50_LowHigh);
    expDRratioBoot = expDRratioBoot(isfinite(expDRratioBoot) & expDRratioBoot>0);
    expECratioBoot = expECratioBoot(isfinite(expECratioBoot) & expECratioBoot>0);
    assert(~isempty(expDRratioBoot),'No finite experimental DR-ratio bootstrap for Exp%d.',e);
    assert(~isempty(expECratioBoot),'No finite experimental EC50-ratio bootstrap for Exp%d.',e);

    expDRmed = median(expDRratioBoot,'omitnan');
    expDRlo = prctile(expDRratioBoot,2.5);
    expDRhi = prctile(expDRratioBoot,97.5);
    expECmed = median(expECratioBoot,'omitnan');
    expEClo = prctile(expECratioBoot,2.5);
    expEChi = prctile(expECratioBoot,97.5);

    fprintf('------------------------------------------------------------\n');
    fprintf('Pair Exp%d | %s | %s\n',e,char(rbs),char(role));
    fprintf('  evaluating %d CN grid nodes with P3i parameters frozen...\n',nCNgrid);

    gridDR_H = nan(nCNgrid,1);
    gridEC_H = nan(nCNgrid,1);
    gridBasal_H = nan(nCNgrid,1);

    for g = 1:nCNgrid
        DDhigh = DDhigh0;
        DDhigh.CN = CNgrid(g);
        SimH = local_simulate_pair(theta,DDhigh,fixed,nHillFixed);
        yH = local_window_curve(DDhigh.Time,SimH.Ytotal,fixed.windowMin);
        FH = local_primary_features(DDhigh.Dose,yH);
        gridBasal_H(g) = FH.Basal;
        gridDR_H(g) = FH.PositiveExcursion;
        gridEC_H(g) = FH.EC50;
    end

    gridDRratio = gridDR_H ./ FLpred.PositiveExcursion;
    gridECratio = gridEC_H ./ FLpred.EC50;

    predDRratioMC = local_interp_finite(CNgrid,gridDRratio,CNsamplesInterp);
    predECratioMC = local_interp_finite(CNgrid,gridECratio,CNsamplesInterp);
    predDR_H_MC = local_interp_finite(CNgrid,gridDR_H,CNsamplesInterp);

    predDRratioMC = predDRratioMC(isfinite(predDRratioMC) & predDRratioMC>0);
    predECratioMC = predECratioMC(isfinite(predECratioMC) & predECratioMC>0);
    predDR_H_MC = predDR_H_MC(isfinite(predDR_H_MC) & predDR_H_MC>=0);

    assert(~isempty(predDRratioMC),'No finite predicted DR-ratio samples for Exp%d.',e);
    assert(~isempty(predECratioMC),'No finite predicted EC50-ratio samples for Exp%d.',e);

    predDRmed = median(predDRratioMC,'omitnan');
    predDRlo = prctile(predDRratioMC,2.5);
    predDRhi = prctile(predDRratioMC,97.5);
    predECmed = median(predECratioMC,'omitnan');
    predEClo = prctile(predECratioMC,2.5);
    predEChi = prctile(predECratioMC,97.5);

    overlapDR = local_intervals_overlap(expDRlo,expDRhi,predDRlo,predDRhi);
    overlapEC = local_intervals_overlap(expEClo,expEChi,predEClo,predEChi);

    pPredDRinExp95 = mean(predDRratioMC>=expDRlo & predDRratioMC<=expDRhi);
    pPredECinExp95 = mean(predECratioMC>=expEClo & predECratioMC<=expEChi);
    pExpDRinPred95 = mean(expDRratioBoot>=predDRlo & expDRratioBoot<=predDRhi);
    pExpECinPred95 = mean(expECratioBoot>=predEClo & expECratioBoot<=predEChi);

    centralRow = TtransferP3i(TtransferP3i.Experiment==e,:);
    assert(height(centralRow)==1,'Could not identify unique P3i transfer row for Exp%d.',e);
    centralPredDR = centralRow.PredictedDR_HighLow;
    centralPredEC = centralRow.PredictedEC50_HighLow;

    absLog2MedDR = abs(log2(predDRmed/expDRmed));
    absLog2MedEC = abs(log2(predECmed/expECmed));

    Rows(end+1,:) = { ...
        e,rbs,role,CNlow,CNhigh_mean,CNhigh_sd, ...
        expDRmed,expDRlo,expDRhi, ...
        centralPredDR,predDRmed,predDRlo,predDRhi,overlapDR, ...
        pPredDRinExp95,pExpDRinPred95,absLog2MedDR, ...
        expECmed,expEClo,expEChi, ...
        centralPredEC,predECmed,predEClo,predEChi,overlapEC, ...
        pPredECinExp95,pExpECinPred95,absLog2MedEC}; %#ok<AGROW>

    keyStore = matlab.lang.makeValidName(sprintf('Pair%d_%s',e,char(rbs)));
    GridStore.(keyStore) = struct( ...
        'CNgrid',CNgrid, ...
        'PredictedHighBasal',gridBasal_H, ...
        'PredictedHighDR',gridDR_H, ...
        'PredictedHighEC50',gridEC_H, ...
        'PredictedDRRatio',gridDRratio, ...
        'PredictedEC50Ratio',gridECratio);
    MCStore.(keyStore) = struct( ...
        'CNhighSamples',CNsamples, ...
        'PredictedDRRatio',predDRratioMC, ...
        'PredictedEC50Ratio',predECratioMC, ...
        'PredictedHighDR',predDR_H_MC, ...
        'ExperimentalDRRatioBootstrap',expDRratioBoot, ...
        'ExperimentalEC50RatioBootstrap',expECratioBoot);

    fprintf('  DR HC/LC | exp %.4g [%.4g, %.4g] | pred %.4g [%.4g, %.4g] | overlap=%d\n', ...
        expDRmed,expDRlo,expDRhi,predDRmed,predDRlo,predDRhi,overlapDR);
    fprintf('             P(pred in exp95)=%.3f | P(exp in pred95)=%.3f\n', ...
        pPredDRinExp95,pExpDRinPred95);
    fprintf('  EC HC/LC | exp %.4g [%.4g, %.4g] | pred %.4g [%.4g, %.4g] | overlap=%d\n', ...
        expECmed,expEClo,expEChi,predECmed,predEClo,predEChi,overlapEC);
    fprintf('             P(pred in exp95)=%.3f | P(exp in pred95)=%.3f\n\n', ...
        pPredECinExp95,pExpECinPred95);
end

Tpair = cell2table(Rows,'VariableNames',{ ...
    'Experiment','RBS','Role','CNlow','CNhighMean','CNhighSD', ...
    'ExpDRratioMedian','ExpDRratioCI2p5','ExpDRratioCI97p5', ...
    'P3iCentralPredDRratio','PredDRratioMedian','PredDRratioCI2p5','PredDRratioCI97p5', ...
    'DRratio95IntervalsOverlap','ProbPredDRratioInExp95','ProbExpDRratioInPred95','AbsLog2MedianDRratioError', ...
    'ExpEC50ratioMedian','ExpEC50ratioCI2p5','ExpEC50ratioCI97p5', ...
    'P3iCentralPredEC50ratio','PredEC50ratioMedian','PredEC50ratioCI2p5','PredEC50ratioCI97p5', ...
    'EC50ratio95IntervalsOverlap','ProbPredEC50ratioInExp95','ProbExpEC50ratioInPred95','AbsLog2MedianEC50ratioError'});

%% ------------------------------------------------------------------------
% CORE GATE SUMMARY
% -------------------------------------------------------------------------
Tcore = Tpair(ismember(Tpair.Experiment,corePairs),:);
TcleanCore = Tcore(Tcore.Experiment~=lowOutputEdgePair,:);

Tgate = table( ...
    mean(Tcore.DRratio95IntervalsOverlap), ...
    mean(Tcore.EC50ratio95IntervalsOverlap), ...
    median(Tcore.AbsLog2MedianDRratioError,'omitnan'), ...
    median(Tcore.AbsLog2MedianEC50ratioError,'omitnan'), ...
    mean(Tcore.ProbPredDRratioInExp95,'omitnan'), ...
    mean(Tcore.ProbPredEC50ratioInExp95,'omitnan'), ...
    mean(TcleanCore.DRratio95IntervalsOverlap), ...
    median(TcleanCore.AbsLog2MedianDRratioError,'omitnan'), ...
    'VariableNames',{ ...
    'FracCore_DRratio95Overlap', ...
    'FracCore_EC50ratio95Overlap', ...
    'MedianAbsLog2Core_DRratioError', ...
    'MedianAbsLog2Core_EC50ratioError', ...
    'MeanProbPredCore_DRratioInExp95', ...
    'MeanProbPredCore_EC50ratioInExp95', ...
    'FracCoreExclLowEdge_DRratio95Overlap', ...
    'MedianAbsLog2CoreExclLowEdge_DRratioError'});

fprintf('\n============================================================\n');
fprintf('P3j COPY-COORDINATE UNCERTAINTY BY PAIR\n');
fprintf('============================================================\n');
disp(Tpair);

fprintf('\n============================================================\n');
fprintf('P3j CORE UNCERTAINTY-PROPAGATION GATE\n');
fprintf('============================================================\n');
disp(Tgate);

fprintf('Interpretation rules:\n');
fprintf('  - No biological parameter is fitted in P3j.\n');
fprintf('  - P3i LC-fitted parameters remain frozen.\n');
fprintf('  - Predicted intervals reflect ONLY independent CN_high uncertainty.\n');
fprintf('  - Experimental intervals come from the frozen P2 bootstrap.\n');
fprintf('  - Interval overlap supports compatibility at the coordinate-uncertainty level; it is not a full posterior PPC.\n');
fprintf('  - Lack of overlap after CN propagation identifies a discrepancy not rescued by copy-number uncertainty.\n');
fprintf('  - J61100 remains a low-output/background-sensitive edge.\n');
fprintf('  - B0030 remains an external collapse edge and is excluded from core gate metrics.\n\n');

%% ------------------------------------------------------------------------
% SCREEN-ONLY FIGURES
% -------------------------------------------------------------------------
if makeFigures
    figure('Name','P3j CN uncertainty - DR transfer','Color','w');
    hold on;
    x = 1:height(Tpair);
    errorbar(x,Tpair.PredDRratioMedian, ...
        Tpair.PredDRratioMedian-Tpair.PredDRratioCI2p5, ...
        Tpair.PredDRratioCI97p5-Tpair.PredDRratioMedian, ...
        'o','LineWidth',1.2,'DisplayName','Model + CN uncertainty');
    errorbar(x,Tpair.ExpDRratioMedian, ...
        Tpair.ExpDRratioMedian-Tpair.ExpDRratioCI2p5, ...
        Tpair.ExpDRratioCI97p5-Tpair.ExpDRratioMedian, ...
        's','LineWidth',1.2,'DisplayName','Experimental bootstrap');
    yline(CNhigh_mean/CNlow,'--','Independent CN ratio','LineWidth',1);
    set(gca,'XTick',x,'XTickLabel',cellstr(Tpair.RBS));
    ylabel('DR_{HC}/DR_{LC}');
    title('P3j: copy-number transfer with independent CN uncertainty');
    grid on;
    box on;
    legend('Location','best');

    figure('Name','P3j CN uncertainty - EC50 transfer','Color','w');
    hold on;
    errorbar(x,Tpair.PredEC50ratioMedian, ...
        Tpair.PredEC50ratioMedian-Tpair.PredEC50ratioCI2p5, ...
        Tpair.PredEC50ratioCI97p5-Tpair.PredEC50ratioMedian, ...
        'o','LineWidth',1.2,'DisplayName','Model + CN uncertainty');
    errorbar(x,Tpair.ExpEC50ratioMedian, ...
        Tpair.ExpEC50ratioMedian-Tpair.ExpEC50ratioCI2p5, ...
        Tpair.ExpEC50ratioCI97p5-Tpair.ExpEC50ratioMedian, ...
        's','LineWidth',1.2,'DisplayName','Experimental bootstrap');
    yline(1,'--','Invariant threshold','LineWidth',1);
    set(gca,'XTick',x,'XTickLabel',cellstr(Tpair.RBS));
    ylabel('EC50_{HC}/EC50_{LC}');
    title('P3j: threshold transfer with independent CN uncertainty');
    grid on;
    box on;
    legend('Location','best');
end

%% ------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
stamp = datestr(now,'yyyymmdd_HHMMSS');
writetable(Tpair,fullfile(outDir,['pLux_P3j_CN_uncertainty_by_pair_' stamp '.csv']));
writetable(Tgate,fullfile(outDir,['pLux_P3j_core_gate_' stamp '.csv']));

save(fullfile(outDir,['Data_pLux_P3j_copy_coordinate_uncertainty_' stamp '.mat']), ...
    'Tpair','Tgate','GridStore','MCStore','CNgrid','CNsamples', ...
    'CNhigh_mean','CNhigh_sd','CNlow','nHillFixed','PairFit','D','fixed', ...
    'p3iFile','p2File','-v7.3');

fprintf('Saved P3j outputs to:\n');
fprintf('  %s\n',outDir);
fprintf('\nDONE. No model parameter was refitted.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function Sim = local_simulate_pair(theta,DD,fixed,nHillFixed)

    pars = local_unpack_pair(theta,nHillFixed);

    t = DD.Time(:);
    nT = numel(t);
    nDose = numel(DD.Dose);
    nStatePerDose = 4;
    indIdx = DD.indIdx;

    x0 = zeros(nStatePerDose*nDose,1);

    for j = 1:nDose
        mu0 = max(DD.Mu(1,j),0);
        R0 = fixed.kRnorm / ((fixed.dmR+mu0)*(fixed.dR+mu0));
        G0 = max(DD.Ytime(1,j)-fixed.B0,0);

        m = nStatePerDose*(j-1)+1;
        x0(m) = max(R0,1e-9);
        x0(m+1) = G0;
        x0(m+2) = 0;
        x0(m+3) = 0;
    end

    opts = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',5);

    tPre = t(1:indIdx);
    if numel(tPre)>=2
        [~,Xpre] = ode15s(@(tt,xx)local_ode_pair(tt,xx,DD,pars,fixed,false), ...
            tPre,x0,opts);
        xInd = Xpre(end,:)';
    else
        Xpre = x0';
        xInd = x0;
    end

    for j = 1:nDose
        m = nStatePerDose*(j-1)+1;
        xInd(m+1) = max(DD.Ytime(indIdx,j)-fixed.B0,0);
        xInd(m+2) = 0;
        xInd(m+3) = max(DD.Dose(j),0);
    end

    tPost = t(indIdx:end);
    if numel(tPost)>=2
        [~,Xpost] = ode15s(@(tt,xx)local_ode_pair(tt,xx,DD,pars,fixed,true), ...
            tPost,xInd,opts);
    else
        Xpost = xInd';
    end

    X = nan(nT,nStatePerDose*nDose);
    if indIdx>1
        X(1:indIdx-1,:) = Xpre(1:end-1,:);
    end
    X(indIdx:end,:) = Xpost;

    Ytotal = nan(nT,nDose);
    R = nan(nT,nDose);
    G = nan(nT,nDose);
    Ai = nan(nT,nDose);
    Ae = nan(nT,nDose);

    for j = 1:nDose
        m = nStatePerDose*(j-1)+1;
        R(:,j) = X(:,m);
        G(:,j) = max(X(:,m+1),0);
        Ai(:,j) = max(X(:,m+2),0);
        Ae(:,j) = max(X(:,m+3),0);
        Ytotal(:,j) = fixed.B0 + G(:,j);
    end

    Sim = struct();
    Sim.Time = t;
    Sim.R = R;
    Sim.G = G;
    Sim.Ai = Ai;
    Sim.Ae = Ae;
    Sim.Ytotal = Ytotal;
    Sim.nHill = pars.nHill;
end

function dx = local_ode_pair(tt,x,DD,pars,fixed,postInduction)

    nDose = numel(DD.Dose);
    nStatePerDose = 4;
    dx = zeros(size(x));

    for j = 1:nDose
        m = nStatePerDose*(j-1)+1;

        R = max(x(m),1e-9);
        G = max(x(m+1),0);
        Ai = max(x(m+2),0);
        Ae = max(x(m+3),0);

        mu = interp1(DD.Time,DD.Mu(:,j),tt,'linear','extrap');
        cells = interp1(DD.Time,DD.Cells(:,j),tt,'linear','extrap');
        mu = max(mu,0);
        cells = max(cells,0);

        if ~postInduction
            Ae = 0;
        end

        dRdt = fixed.kRnorm/(fixed.dmR+mu) - (fixed.dR+mu)*R;

        Kdyn = pars.Kact/max(R,1e-9);
        nH = pars.nHill;
        H = (Ai.^nH) ./ (Kdyn.^nH + Ai.^nH + realmin);
        act = pars.alpha + (1-pars.alpha)*H;

        prodG = pars.etaG*DD.CN/(fixed.dmG+mu)*act;
        dGdt = prodG - (fixed.dG+mu)*G;

        dAidt = fixed.D*(Ae-Ai) - (fixed.dA+mu)*Ai;

        if postInduction
            fracCellVolume = cells*fixed.Vcell/fixed.Vext;
            dAedt = fixed.D*fracCellVolume*(Ai-Ae) - fixed.dAe*Ae;
        else
            dAedt = 0;
        end

        dx(m) = dRdt;
        dx(m+1) = dGdt;
        dx(m+2) = dAidt;
        dx(m+3) = dAedt;
    end
end

function p = local_unpack_pair(theta,nHillFixed)

    p = struct();
    p.etaG = 10.^theta(1);
    p.Kact = 10.^theta(2);
    p.alpha = 10.^theta(3);
    p.nHill = nHillFixed;
    assert(isfinite(p.nHill) && p.nHill>0,'Invalid fixed nHill.');
end

function y = local_window_curve(t,Y,windowMin)

    idx = find(t>=windowMin(1) & t<=windowMin(2));
    assert(~isempty(idx),'No samples inside the frozen common window.');
    y = mean(Y(idx,:),1,'omitnan')';
end

function F = local_primary_features(dose,y)

    dose = dose(:);
    y = y(:);
    [dose,ord] = sort(dose);
    y = y(ord);

    i0 = find(abs(dose)<=1e-12,1);
    assert(~isempty(i0),'Explicit 0 nM dose is required.');

    basal = y(i0);
    totalRange = max(y)-min(y);
    positiveExcursion = max(y)-basal;

    F = struct();
    F.Basal = basal;
    F.TotalRange = totalRange;
    F.PositiveExcursion = positiveExcursion;
    F.EC50 = local_operational_ec(dose,y,0.50);
end

function ec = local_operational_ec(dose,y,fraction)

    i0 = find(abs(dose)<=1e-12,1);
    if isempty(i0)
        ec = NaN;
        return
    end

    basal = y(i0);
    positiveExcursion = max(y)-basal;
    if ~isfinite(positiveExcursion) || positiveExcursion<=0
        ec = NaN;
        return
    end

    target = basal + fraction*positiveExcursion;
    yMono = cummax(y);
    k = find(yMono>=target,1,'first');

    if isempty(k)
        ec = NaN;
    elseif k==1
        ec = dose(1);
    else
        x1 = dose(k-1);
        x2 = dose(k);
        y1 = yMono(k-1);
        y2 = yMono(k);
        if abs(y2-y1)<eps
            ec = 0.5*(x1+x2);
        else
            f = (target-y1)/(y2-y1);
            f = min(max(f,0),1);
            ec = x1 + f*(x2-x1);
        end
    end
end

function yq = local_interp_finite(x,y,xq)

    x = x(:);
    y = y(:);
    good = isfinite(x) & isfinite(y);
    assert(sum(good)>=2,'Need at least two finite grid points for interpolation.');
    xg = x(good);
    yg = y(good);
    [xg,ord] = sort(xg);
    yg = yg(ord);
    yq = interp1(xg,yg,xq,'pchip','extrap');
end

function tf = local_intervals_overlap(aLo,aHi,bLo,bHi)

    tf = isfinite(aLo) && isfinite(aHi) && isfinite(bLo) && isfinite(bHi) && ...
        max(aLo,bLo) <= min(aHi,bHi);
end

function y = local_inverse_positive(x)

    x = x(:);
    y = nan(size(x));
    good = isfinite(x) & x>0;
    y(good) = 1./x(good);
end
