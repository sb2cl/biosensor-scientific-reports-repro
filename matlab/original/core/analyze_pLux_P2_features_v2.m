%% analyze_pLux_P2_features.m
% pLux P2 - FINAL EXPERIMENTAL FEATURE EXTRACTION
% LuxR-Plux / AHL | common observation window frozen at 360-480 min
%
% PURPOSE
%   Quantify pLux engineering features before any mechanistic Lux model:
%     - explicit 0 nM basal
%     - positive dynamic range / total range
%     - operational EC50 (fit-free, monotone-envelope interpolation)
%     - secondary Hill coefficient and maximum sensitivity
%     - matched Low-copy / High-copy contrasts
%     - independent RBS design coordinates from Nature Communications 2026
%
% IMPORTANT SCIENTIFIC RULES
%   1) The common window [360,480] min is frozen from P1b.
%   2) pAFSO21 is a NON-FLUORESCENT NEGATIVE CONTROL. It is QC-only and is
%      never subtracted from biosensor fluorescence.
%   3) pASSO11/pASSO1L1 (B0030) is retained descriptively but excluded from
%      the core matched-copy analysis because the high-copy construct does
%      not provide a usable AHL dose response.
%   4) RBS kappa0 values are independent biopart coordinates inherited from
%      the Nature Communications host-aware characterization:
%
%          BBa_B0030   0.6835 +/- 0.1091  molecule^-1
%          BBa_B0032   0.0057 +/- 0.0006  molecule^-1
%          BBa_B0034   0.1458 +/- 0.0186  molecule^-1
%          BBa_J61100  0.0049 +/- 0.0008  molecule^-1
%          BBa_J61101  0.0068 +/- 0.0007  molecule^-1
%
%      These kappa0 values are used as INDEPENDENT RBS COORDINATES.
%      They are NOT assumed to be direct fluorescence scaling factors.
%   5) The pLux high- and low-copy backbones are the SAME physical backbone
%      architectures independently characterized in the Nature Communications
%      study. Therefore P2 inherits their copy-number coordinates:
%          Low copy (pSC101) = 5 copies/cell (fixed reference)
%          High copy         = 22.560 +/- 2.167 copies/cell (LOOCV)
%      Copy-number uncertainty is propagated independently.
%   6) Primary EC50 is operational and fit-free. Hill n and Smax are
%      secondary descriptors only.
%
% DATA EXPECTED
%   Data_struct_pLux.mat containing variable Data (1x5 cell)
%   Per experiment:
%       strain 1 = pASSO1X high copy
%       strain 2 = pASSO1LX low copy
%       strain 3 = pAFSO21 non-fluorescent control
%   Each strain.data(j) contains:
%       Inducc
%       MEFLcell [time x replicate]
%
% OUTPUT
%   ./pLux_P2_features/
%       pLux_P2_RBS_Nature_coordinates_*.csv
%       pLux_P2_construct_features_*.csv
%       pLux_P2_matched_copy_contrasts_*.csv
%       pLux_P2_control_QC_*.csv
%       pLux_P2_dose_summaries_*.csv
%       pLux_P2_RBS_feature_relationships_*.csv
%       Data_pLux_P2_features_*.mat
%
% No SVG/PDF export is performed in this script.
%
% 2026-09-23

clearvars
clc
rng(20260923,'twister');

fprintf('\n============================================================\n');
fprintf('pLux P2 EXPERIMENTAL FEATURE ANALYSIS\n');
fprintf('COMMON WINDOW 360-480 min | NO MECHANISTIC MODEL\n');
fprintf('============================================================\n\n');

%% ------------------------------------------------------------------------
% SETTINGS
% -------------------------------------------------------------------------
dataFile = 'Data_struct_pLux.mat';
windowMin = [360 480];

% Primary feature bootstrap: basal, DR, positive excursion, operational EC50
NbootPrimary = 20000;

% Secondary Hill-shape bootstrap. Kept smaller because each draw requires
% nonlinear optimization. Increase later only if the distributions are unstable.
NbootHill = 3000;

makeFigures = true;

outDir = fullfile(pwd,'pLux_P2_features');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

assert(isfile(dataFile),'Cannot find %s in the current folder.',dataFile);
assert(exist('lsqcurvefit','file')==2, ...
    'This P2 script requires lsqcurvefit (Optimization Toolbox) for secondary Hill descriptors.');

%% ------------------------------------------------------------------------
% INDEPENDENT RBS COORDINATES - NATURE COMMUNICATIONS 2026
% -------------------------------------------------------------------------
PairIndex = (1:5)';
RBS = ["B0030";"B0032";"B0034";"J61100";"J61101"];

KappaMean = [0.6835;0.0057;0.1458;0.0049;0.0068];
KappaStd  = [0.1091;0.0006;0.0186;0.0008;0.0007];

idxB0030 = find(RBS=="B0030",1);
idxB0034 = find(RBS=="B0034",1);

KappaRelB0030 = KappaMean ./ KappaMean(idxB0030);
KappaRelB0034 = KappaMean ./ KappaMean(idxB0034);

TRBS = table(PairIndex,RBS,KappaMean,KappaStd,KappaRelB0030,KappaRelB0034);

fprintf('Independent Nature Communications RBS coordinates:\n');
disp(TRBS);

%% ------------------------------------------------------------------------
% INDEPENDENT COPY-NUMBER COORDINATES - SAME BACKBONES AS NATURE STUDY
% -------------------------------------------------------------------------
CNLowMean = 5.0;
CNLowStd = 0.0;
CNHighMean = 22.560;
CNHighStd = 2.167;

% Independent propagation of high-copy uncertainty.
CNHighDraws = CNHighMean + CNHighStd.*randn(NbootPrimary,1);
CNHighDraws = CNHighDraws(CNHighDraws>0);

% Negligible probability of rejection, but restore requested size if needed.
while numel(CNHighDraws) < NbootPrimary
    extra = CNHighMean + CNHighStd.*randn(NbootPrimary-numel(CNHighDraws),1);
    CNHighDraws = [CNHighDraws; extra(extra>0)]; %#ok<AGROW>
end
CNHighDraws = CNHighDraws(1:NbootPrimary);

CNLowDraws = CNLowMean.*ones(NbootPrimary,1);
CNRatioLowHighDraws = CNLowDraws ./ CNHighDraws;

CNRatioMedian = local_q(CNRatioLowHighDraws,50);
CNRatioCI2p5 = local_q(CNRatioLowHighDraws,2.5);
CNRatioCI97p5 = local_q(CNRatioLowHighDraws,97.5);

TCN = table( ...
    ["Low_pSC101";"High_copy";"LowHigh_ratio"], ...
    [CNLowMean;CNHighMean;CNRatioMedian], ...
    [CNLowStd;CNHighStd;NaN], ...
    [CNLowMean;local_q(CNHighDraws,2.5);CNRatioCI2p5], ...
    [CNLowMean;local_q(CNHighDraws,97.5);CNRatioCI97p5], ...
    'VariableNames',{'Coordinate','CentralValue','ReportedSD','CI2p5','CI97p5'});

fprintf('Independent Nature Communications copy-number coordinates:\n');
disp(TCN);

%% ------------------------------------------------------------------------
% LOAD DATA
% -------------------------------------------------------------------------
S = load(dataFile,'Data');
assert(isfield(S,'Data'),'Variable Data is missing from %s.',dataFile);
Data = S.Data;

assert(iscell(Data) && numel(Data)==5, ...
    'Expected Data to be a 5-element cell array. Found class %s, size %s.', ...
    class(Data),mat2str(size(Data)));

expectedHigh = ["pASSO11";"pASSO12";"pASSO13";"pASSO14";"pASSO15"];
expectedLow  = ["pASSO1L1";"pASSO1L2";"pASSO1L3";"pASSO1L4";"pASSO1L5"];

%% ------------------------------------------------------------------------
% CONTAINERS
% -------------------------------------------------------------------------
FeatureRows = {};
DoseRows = {};
ControlRows = {};

% Full bootstrap distributions retained for matched contrasts and later PPC.
P2 = struct();
P2.Settings.DataFile = dataFile;
P2.Settings.WindowMin = windowMin;
P2.Settings.NbootPrimary = NbootPrimary;
P2.Settings.NbootHill = NbootHill;
P2.RBSCoordinates = TRBS;
P2.CopyNumberCoordinates = TCN;
P2.CopyNumber.LowDraws = CNLowDraws;
P2.CopyNumber.HighDraws = CNHighDraws;
P2.CopyNumber.LowHighRatioDraws = CNRatioLowHighDraws;

%% ------------------------------------------------------------------------
% LOOP THROUGH THE FIVE MATCHED RBS PAIRS
% -------------------------------------------------------------------------
for e = 1:5

    E = Data{e};

    assert(isfield(E,'time_OD'),'Experiment %d has no time_OD field.',e);
    t = E.time_OD(:);

    idxW = find(t >= windowMin(1) & t <= windowMin(2));
    assert(~isempty(idxW),'Experiment %d has no samples inside [%.1f, %.1f] min.', ...
        e,windowMin(1),windowMin(2));

    actualWindow = [t(idxW(1)) t(idxW(end))];

    assert(isfield(E,'medios') && isfield(E.medios,'strains'), ...
        'Experiment %d does not contain medios.strains.',e);
    assert(numel(E.medios.strains)>=3, ...
        'Experiment %d contains fewer than three strains.',e);

    stH = E.medios.strains(1);
    stL = E.medios.strains(2);
    stC = E.medios.strains(3);

    idH = string(stH.Id);
    idL = string(stL.Id);
    idC = string(stC.Id);

    assert(contains(lower(idH),lower(expectedHigh(e))), ...
        'Experiment %d strain 1 is %s; expected %s-like high-copy construct.', ...
        e,idH,expectedHigh(e));
    assert(contains(lower(idL),lower(expectedLow(e))), ...
        'Experiment %d strain 2 is %s; expected %s-like low-copy construct.', ...
        e,idL,expectedLow(e));
    assert(contains(lower(idC),'pafso21'), ...
        'Experiment %d strain 3 is %s; expected pAFSO21 control.',e,idC);

    fprintf('\n------------------------------------------------------------\n');
    fprintf('Experiment %d | RBS %s | actual window %.2f-%.2f min\n', ...
        e,RBS(e),actualWindow(1),actualWindow(2));
    fprintf('High: %s | Low: %s | Control: %s\n',idH,idL,idC);

    copyStructs = {stH,stL};
    copyNames = ["High","Low"];

    for c = 1:2

        st = copyStructs{c};
        copyClass = copyNames(c);
        strainId = string(st.Id);

        [doses,obs] = local_extract_window_observations(st,idxW);

        assert(any(abs(doses)<=1e-12), ...
            'Experiment %d %s has no explicit 0 nM AHL condition.',e,strainId);

        % Point/dose summaries
        Td = local_dose_summary(doses,obs);
        Td.Experiment = repmat(e,height(Td),1);
        Td.PairIndex = repmat(e,height(Td),1);
        Td.RBS = repmat(RBS(e),height(Td),1);
        Td.CopyClass = repmat(copyClass,height(Td),1);
        Td.StrainId = repmat(strainId,height(Td),1);
        Td = movevars(Td,{'Experiment','PairIndex','RBS','CopyClass','StrainId'},'Before',1);

        for rr = 1:height(Td)
            DoseRows(end+1,:) = table2cell(Td(rr,:)); %#ok<AGROW>
        end

        % Primary transparent bootstrap
        Bprimary = local_bootstrap_primary(doses,obs,NbootPrimary);

        % Secondary Hill descriptors
        Bhill = local_bootstrap_hill(doses,obs,NbootHill);

        % Point summaries from actual replicate medians
        yPoint = cellfun(@(v)median(v,'omitnan'),obs);
        Fpoint = local_primary_features(doses,yPoint);

        try
            rho = corr(doses(:),yPoint(:),'Type','Spearman','Rows','complete');
        catch
            rho = NaN;
        end

        % Diagnostic quality only; no data are deleted here.
        usableDoseResponse = isfinite(rho) && rho >= 0.70 && ...
            isfinite(Fpoint.PositiveExcursion) && Fpoint.PositiveExcursion > 0 && ...
            isfinite(local_q(Bprimary.EC50,50));

        if e==1
            analysisRole = "ANOMALY_PAIR";
        else
            analysisRole = "CORE";
        end

        if e==1 && copyClass=="High"
            responseStatus = "NONRESPONSIVE_HIGH";
        elseif usableDoseResponse
            responseStatus = "USABLE";
        else
            responseStatus = "REVIEW";
        end

        kp = KappaMean(e);
        ks = KappaStd(e);

        FeatureRows(end+1,:) = { ...
            e,e,RBS(e),copyClass,strainId,analysisRole,responseStatus, ...
            actualWindow(1),actualWindow(2),numel(doses), ...
            kp,ks,KappaRelB0030(e),KappaRelB0034(e), ...
            Fpoint.Basal,Fpoint.TotalRange,Fpoint.PositiveExcursion,Fpoint.EC50, ...
            rho, ...
            local_q(Bprimary.Basal,50),local_q(Bprimary.Basal,2.5),local_q(Bprimary.Basal,97.5), ...
            local_q(Bprimary.TotalRange,50),local_q(Bprimary.TotalRange,2.5),local_q(Bprimary.TotalRange,97.5), ...
            local_q(Bprimary.PositiveExcursion,50),local_q(Bprimary.PositiveExcursion,2.5),local_q(Bprimary.PositiveExcursion,97.5), ...
            local_q(Bprimary.EC50,50),local_q(Bprimary.EC50,2.5),local_q(Bprimary.EC50,97.5), ...
            local_q(Bhill.HillN,50),local_q(Bhill.HillN,2.5),local_q(Bhill.HillN,97.5), ...
            local_q(Bhill.Smax,50),local_q(Bhill.Smax,2.5),local_q(Bhill.Smax,97.5), ...
            local_q(Bhill.HillK,50),local_q(Bhill.HillK,2.5),local_q(Bhill.HillK,97.5), ...
            sum(isfinite(Bprimary.EC50)),sum(isfinite(Bhill.HillN))}; %#ok<AGROW>

        key = sprintf('Pair%d_%s',e,char(copyClass));
        P2.(key).Experiment = e;
        P2.(key).RBS = RBS(e);
        P2.(key).CopyClass = copyClass;
        P2.(key).StrainId = strainId;
        P2.(key).WindowIndices = idxW;
        P2.(key).ActualWindowMin = actualWindow;
        P2.(key).Doses = doses;
        P2.(key).Observations = obs;
        P2.(key).DoseSummary = Td;
        P2.(key).PointFeatures = Fpoint;
        P2.(key).Spearman = rho;
        P2.(key).PrimaryBootstrap = Bprimary;
        P2.(key).HillBootstrap = Bhill;
        P2.(key).AnalysisRole = analysisRole;
        P2.(key).ResponseStatus = responseStatus;

        fprintf('%s | rho=%.3f | basal=%.4g | +DR=%.4g | opEC50=%.4g nM\n', ...
            copyClass,rho, ...
            local_q(Bprimary.Basal,50), ...
            local_q(Bprimary.PositiveExcursion,50), ...
            local_q(Bprimary.EC50,50));
    end

    % Negative control - descriptive only because there is one replicate.
    [dC,obsC] = local_extract_window_observations(stC,idxW);
    yC = cellfun(@(v)median(v,'omitnan'),obsC);
    FC = local_primary_features(dC,yC);

    try
        rhoC = corr(dC(:),yC(:),'Type','Spearman','Rows','complete');
    catch
        rhoC = NaN;
    end

    ControlRows(end+1,:) = { ...
        e,idC,actualWindow(1),actualWindow(2), ...
        FC.Basal,FC.TotalRange,FC.PositiveExcursion,rhoC}; %#ok<AGROW>
end

%% ------------------------------------------------------------------------
% BUILD TABLES
% -------------------------------------------------------------------------
featureNames = { ...
    'Experiment','PairIndex','RBS','CopyClass','StrainId','AnalysisRole','ResponseStatus', ...
    'WindowStartMin','WindowEndMin','NDoses', ...
    'Kappa0Mean','Kappa0Std','KappaRelB0030','KappaRelB0034', ...
    'PointBasal','PointTotalRange','PointPositiveExcursion','PointOperationalEC50','PointSpearman', ...
    'BasalMedian','BasalCI2p5','BasalCI97p5', ...
    'TotalRangeMedian','TotalRangeCI2p5','TotalRangeCI97p5', ...
    'PositiveExcursionMedian','PositiveExcursionCI2p5','PositiveExcursionCI97p5', ...
    'OperationalEC50Median','OperationalEC50CI2p5','OperationalEC50CI97p5', ...
    'HillNMedian','HillNCI2p5','HillNCI97p5', ...
    'SmaxMedian','SmaxCI2p5','SmaxCI97p5', ...
    'HillKMedian','HillKCI2p5','HillKCI97p5', ...
    'NValidEC50Bootstrap','NValidHillBootstrap'};

Tfeatures = cell2table(FeatureRows,'VariableNames',featureNames);

doseNames = {'Experiment','PairIndex','RBS','CopyClass','StrainId', ...
    'Induction_nM','NRep','MedianMEFLcell','MeanMEFLcell','StdMEFLcell','CI2p5','CI97p5'};
Tdose = cell2table(DoseRows,'VariableNames',doseNames);

Tcontrol = cell2table(ControlRows,'VariableNames',{ ...
    'Experiment','StrainId','WindowStartMin','WindowEndMin', ...
    'Basal0','TotalRange','PositiveExcursion','SpearmanDoseResponse'});

%% ------------------------------------------------------------------------
% MATCHED HIGH / LOW COPY CONTRASTS
% -------------------------------------------------------------------------
ContrastRows = {};

for e = 1:5

    H = P2.(sprintf('Pair%d_High',e));
    L = P2.(sprintf('Pair%d_Low',e));

    % Primary ratios from independent bootstrap distributions.
    rBasal = local_ratio_distribution(L.PrimaryBootstrap.Basal,H.PrimaryBootstrap.Basal);
    rRange = local_ratio_distribution(L.PrimaryBootstrap.TotalRange,H.PrimaryBootstrap.TotalRange);
    rPosDR = local_ratio_distribution(L.PrimaryBootstrap.PositiveExcursion,H.PrimaryBootstrap.PositiveExcursion);
    rEC50  = local_ratio_distribution(L.PrimaryBootstrap.EC50,H.PrimaryBootstrap.EC50);

    log2EC50Shift = log2(rEC50);
    log2DRShift = log2(rPosDR);

    % Compare observed fluorescence scaling with the independently measured
    % Low/High copy-number coordinate. This is a diagnostic, not an assumed
    % equality: nonlinear regulation/resource effects may produce departures.
    ncn = min(numel(rPosDR),numel(CNRatioLowHighDraws));
    drOverCN = nan(ncn,1);
    basalOverCN = nan(ncn,1);

    goodDR = isfinite(rPosDR(1:ncn)) & isfinite(CNRatioLowHighDraws(1:ncn)) & CNRatioLowHighDraws(1:ncn)>0;
    goodBasal = isfinite(rBasal(1:ncn)) & isfinite(CNRatioLowHighDraws(1:ncn)) & CNRatioLowHighDraws(1:ncn)>0;

    drOverCN(goodDR) = rPosDR(goodDR) ./ CNRatioLowHighDraws(goodDR);
    basalOverCN(goodBasal) = rBasal(goodBasal) ./ CNRatioLowHighDraws(goodBasal);

    % Secondary descriptors
    rSmax = local_ratio_distribution(L.HillBootstrap.Smax,H.HillBootstrap.Smax);
    dHill = local_difference_distribution(L.HillBootstrap.HillN,H.HillBootstrap.HillN);

    includeCore = e>=2;

    ContrastRows(end+1,:) = { ...
        e,RBS(e),includeCore,KappaMean(e),KappaStd(e), ...
        local_q(rBasal,50),local_q(rBasal,2.5),local_q(rBasal,97.5), ...
        local_q(rRange,50),local_q(rRange,2.5),local_q(rRange,97.5), ...
        local_q(rPosDR,50),local_q(rPosDR,2.5),local_q(rPosDR,97.5), ...
        local_q(rEC50,50),local_q(rEC50,2.5),local_q(rEC50,97.5), ...
        local_q(log2EC50Shift,50),local_q(log2EC50Shift,2.5),local_q(log2EC50Shift,97.5), ...
        local_q(log2DRShift,50),local_q(log2DRShift,2.5),local_q(log2DRShift,97.5), ...
        local_q(rSmax,50),local_q(rSmax,2.5),local_q(rSmax,97.5), ...
        local_q(dHill,50),local_q(dHill,2.5),local_q(dHill,97.5), ...
        CNRatioMedian,CNRatioCI2p5,CNRatioCI97p5, ...
        local_q(drOverCN,50),local_q(drOverCN,2.5),local_q(drOverCN,97.5), ...
        local_q(basalOverCN,50),local_q(basalOverCN,2.5),local_q(basalOverCN,97.5)}; %#ok<AGROW>

    P2.(sprintf('Pair%d_Contrast',e)).Basal_LowHigh = rBasal;
    P2.(sprintf('Pair%d_Contrast',e)).Range_LowHigh = rRange;
    P2.(sprintf('Pair%d_Contrast',e)).PositiveDR_LowHigh = rPosDR;
    P2.(sprintf('Pair%d_Contrast',e)).EC50_LowHigh = rEC50;
    P2.(sprintf('Pair%d_Contrast',e)).Log2EC50Shift = log2EC50Shift;
    P2.(sprintf('Pair%d_Contrast',e)).Log2DRShift = log2DRShift;
    P2.(sprintf('Pair%d_Contrast',e)).Smax_LowHigh = rSmax;
    P2.(sprintf('Pair%d_Contrast',e)).HillN_LowMinusHigh = dHill;
    P2.(sprintf('Pair%d_Contrast',e)).IndependentCN_LowHigh = CNRatioLowHighDraws;
    P2.(sprintf('Pair%d_Contrast',e)).PositiveDRratio_Over_CNratio = drOverCN;
    P2.(sprintf('Pair%d_Contrast',e)).BasalRatio_Over_CNratio = basalOverCN;
end

Tcontrasts = cell2table(ContrastRows,'VariableNames',{ ...
    'PairIndex','RBS','IncludeInCore','Kappa0Mean','Kappa0Std', ...
    'Basal_LowHigh_Median','Basal_LowHigh_CI2p5','Basal_LowHigh_CI97p5', ...
    'TotalRange_LowHigh_Median','TotalRange_LowHigh_CI2p5','TotalRange_LowHigh_CI97p5', ...
    'PositiveDR_LowHigh_Median','PositiveDR_LowHigh_CI2p5','PositiveDR_LowHigh_CI97p5', ...
    'EC50_LowHigh_Median','EC50_LowHigh_CI2p5','EC50_LowHigh_CI97p5', ...
    'Log2EC50Shift_Median','Log2EC50Shift_CI2p5','Log2EC50Shift_CI97p5', ...
    'Log2PositiveDRShift_Median','Log2PositiveDRShift_CI2p5','Log2PositiveDRShift_CI97p5', ...
    'Smax_LowHigh_Median','Smax_LowHigh_CI2p5','Smax_LowHigh_CI97p5', ...
    'HillN_LowMinusHigh_Median','HillN_LowMinusHigh_CI2p5','HillN_LowMinusHigh_CI97p5', ...
    'IndependentCN_LowHigh_Median','IndependentCN_LowHigh_CI2p5','IndependentCN_LowHigh_CI97p5', ...
    'PositiveDRratio_Over_CNratio_Median','PositiveDRratio_Over_CNratio_CI2p5','PositiveDRratio_Over_CNratio_CI97p5', ...
    'BasalRatio_Over_CNratio_Median','BasalRatio_Over_CNratio_CI2p5','BasalRatio_Over_CNratio_CI97p5'});

%% ------------------------------------------------------------------------
% RBS COORDINATE -> OBSERVED FEATURE RELATIONSHIPS
% -------------------------------------------------------------------------
ObsRows = {};

for e = 1:5
    h = Tfeatures(Tfeatures.PairIndex==e & Tfeatures.CopyClass=="High",:);
    l = Tfeatures(Tfeatures.PairIndex==e & Tfeatures.CopyClass=="Low",:);
    c = Tcontrasts(Tcontrasts.PairIndex==e,:);

    ObsRows(end+1,:) = { ...
        e,RBS(e),KappaMean(e),KappaStd(e),e>=2, ...
        h.PositiveExcursionMedian,l.PositiveExcursionMedian, ...
        h.OperationalEC50Median,l.OperationalEC50Median, ...
        h.BasalMedian,l.BasalMedian, ...
        c.PositiveDR_LowHigh_Median,c.EC50_LowHigh_Median}; %#ok<AGROW>
end

TRBSObserved = cell2table(ObsRows,'VariableNames',{ ...
    'PairIndex','RBS','Kappa0Mean','Kappa0Std','IncludeInCore', ...
    'HighPositiveDR','LowPositiveDR','HighEC50','LowEC50', ...
    'HighBasal','LowBasal','PositiveDR_LowHigh','EC50_LowHigh'});

core = TRBSObserved.IncludeInCore;

TCorr = local_rbs_correlations(TRBSObserved,core);

%% ------------------------------------------------------------------------
% CONSOLE SUMMARY
% -------------------------------------------------------------------------
fprintf('\n============================================================\n');
fprintf('P2 CONSTRUCT FEATURES\n');
fprintf('============================================================\n');
disp(Tfeatures(:,{ ...
    'Experiment','RBS','CopyClass','AnalysisRole','ResponseStatus', ...
    'Kappa0Mean','PositiveExcursionMedian','PositiveExcursionCI2p5','PositiveExcursionCI97p5', ...
    'OperationalEC50Median','OperationalEC50CI2p5','OperationalEC50CI97p5', ...
    'HillNMedian','SmaxMedian','PointSpearman'}));

fprintf('\n============================================================\n');
fprintf('P2 MATCHED COPY-NUMBER CONTRASTS\n');
fprintf('============================================================\n');
disp(Tcontrasts(:,{ ...
    'PairIndex','RBS','IncludeInCore','Kappa0Mean', ...
    'PositiveDR_LowHigh_Median','PositiveDR_LowHigh_CI2p5','PositiveDR_LowHigh_CI97p5', ...
    'EC50_LowHigh_Median','EC50_LowHigh_CI2p5','EC50_LowHigh_CI97p5', ...
    'IndependentCN_LowHigh_Median', ...
    'PositiveDRratio_Over_CNratio_Median', ...
    'Log2EC50Shift_Median','Log2PositiveDRShift_Median'}));

fprintf('\n============================================================\n');
fprintf('pAFSO21 NEGATIVE-CONTROL QC AT THE SAME WINDOW\n');
fprintf('============================================================\n');
disp(Tcontrol);

fprintf('\n============================================================\n');
fprintf('INDEPENDENT RBS COORDINATE VS pLux RESPONSE\n');
fprintf('============================================================\n');
disp(TRBSObserved);
disp(TCorr);

fprintf('\nInterpretation guardrails:\n');
fprintf('  - kappa0 is an independent RBS coordinate, not a fluorescence multiplier.\n');
fprintf('  - Pair 1 / B0030 is descriptive anomaly evidence and is excluded from core correlations.\n');
fprintf('  - Copy number uses independent Nature coordinates because the backbones are the same.\n');
fprintf('  - Observed DR need not scale exactly with CN; DR/CN departure is reported diagnostically.\n');
fprintf('  - Operational EC50 is primary; Hill n and Smax are secondary shape descriptors.\n');
fprintf('  - pAFSO21 is QC-only and is never background-subtracted from sensor values.\n');

%% ------------------------------------------------------------------------
% OPTIONAL FIGURES - NO FILE EXPORT
% -------------------------------------------------------------------------
if makeFigures

    % Figure 1: core dose responses at frozen common window
    figure('Color','w','Name','pLux P2 core dose responses');
    tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

    corePairs = 2:5;

    for kk = 1:numel(corePairs)
        e = corePairs(kk);
        ax = nexttile(tl);
        hold(ax,'on');

        H = P2.(sprintf('Pair%d_High',e)).DoseSummary;
        L = P2.(sprintf('Pair%d_Low',e)).DoseSummary;

        errorbar(ax,H.Induction_nM,H.MedianMEFLcell, ...
            H.MedianMEFLcell-H.CI2p5,H.CI97p5-H.MedianMEFLcell, ...
            'o-','LineWidth',1.3,'MarkerSize',5,'DisplayName','High copy');

        errorbar(ax,L.Induction_nM,L.MedianMEFLcell, ...
            L.MedianMEFLcell-L.CI2p5,L.CI97p5-L.MedianMEFLcell, ...
            's-','LineWidth',1.3,'MarkerSize',5,'DisplayName','Low copy');

        set(ax,'YScale','log');
        xlabel(ax,'AHL (nM)');
        ylabel(ax,'MEFL/cell');
        title(ax,sprintf('%s | \\kappa_0 = %.4g',RBS(e),KappaMean(e)));
        grid(ax,'on');
        box(ax,'on');

        if kk==1
            legend(ax,'Location','best');
        end
    end

    title(tl,'pLux responses at frozen common window 360-480 min');

    % Figure 2: independent RBS coordinate versus output amplitude
    figure('Color','w','Name','pLux P2 RBS coordinate transfer');
    ax = axes;
    hold(ax,'on');

    x = TRBSObserved.Kappa0Mean;
    yH = TRBSObserved.HighPositiveDR;
    yL = TRBSObserved.LowPositiveDR;

    loglog(ax,x(core),yH(core),'o-','LineWidth',1.4,'MarkerSize',7, ...
        'DisplayName','High copy core');
    loglog(ax,x(core),yL(core),'s-','LineWidth',1.4,'MarkerSize',7, ...
        'DisplayName','Low copy core');

    % B0030 anomaly shown separately
    plot(ax,x(~core),yH(~core),'x','LineWidth',1.8,'MarkerSize',9, ...
        'DisplayName','B0030 high anomaly');
    plot(ax,x(~core),yL(~core),'d','LineWidth',1.3,'MarkerSize',7, ...
        'DisplayName','B0030 low');

    for e = 2:5
        text(ax,x(e)*1.05,yH(e),RBS(e),'Interpreter','none','FontSize',9);
    end

    xlabel(ax,'Independent RBS \kappa_0 (molecule^{-1})');
    ylabel(ax,'Positive dynamic range (MEFL/cell)');
    title(ax,'Independent RBS coordinate versus pLux output');
    grid(ax,'on');
    box(ax,'on');
    legend(ax,'Location','best');
end

%% ------------------------------------------------------------------------
% EXPORT NUMERICAL PRODUCTS
% -------------------------------------------------------------------------
stamp = datestr(now,'yyyymmdd_HHMMSS');

writetable(TRBS,fullfile(outDir,['pLux_P2_RBS_Nature_coordinates_' stamp '.csv']));
writetable(TCN,fullfile(outDir,['pLux_P2_copy_number_Nature_coordinates_' stamp '.csv']));
writetable(Tfeatures,fullfile(outDir,['pLux_P2_construct_features_' stamp '.csv']));
writetable(Tcontrasts,fullfile(outDir,['pLux_P2_matched_copy_contrasts_' stamp '.csv']));
writetable(Tcontrol,fullfile(outDir,['pLux_P2_control_QC_' stamp '.csv']));
writetable(Tdose,fullfile(outDir,['pLux_P2_dose_summaries_' stamp '.csv']));
writetable(TRBSObserved,fullfile(outDir,['pLux_P2_RBS_feature_relationships_' stamp '.csv']));
writetable(TCorr,fullfile(outDir,['pLux_P2_RBS_correlations_' stamp '.csv']));

save(fullfile(outDir,['Data_pLux_P2_features_' stamp '.mat']), ...
    'P2','TRBS','TCN','Tfeatures','Tcontrasts','Tcontrol','Tdose', ...
    'TRBSObserved','TCorr','windowMin','NbootPrimary','NbootHill','-v7.3');

fprintf('\nSaved P2 numerical products to:\n');
fprintf('  %s\n',outDir);
fprintf('\nDONE.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function [doses,obs] = local_extract_window_observations(st,idxW)

    n = numel(st.data);
    doses = nan(n,1);
    obs = cell(n,1);

    for j = 1:n

        assert(isfield(st.data(j),'Inducc'), ...
            'A strain.data row is missing Inducc.');
        assert(isfield(st.data(j),'MEFLcell'), ...
            'A strain.data row is missing MEFLcell.');

        v = st.data(j).Inducc;

        if isnumeric(v)
            doses(j) = double(v);
        else
            doses(j) = str2double(strtrim(char(string(v))));
        end

        Y = st.data(j).MEFLcell;

        assert(isnumeric(Y) && ~isempty(Y), ...
            'MEFLcell is missing or non-numeric.');
        assert(max(idxW) <= size(Y,1), ...
            'Window index exceeds MEFLcell time dimension.');

        r = mean(Y(idxW,:),1,'omitnan');
        r = r(isfinite(r));

        assert(~isempty(r), ...
            'A dose has no finite replicate observations in the frozen window.');

        obs{j} = r(:)';
    end

    [doses,ord] = sort(doses);
    obs = obs(ord);
end

function T = local_dose_summary(doses,obs)

    rows = cell(numel(doses),7);

    for j = 1:numel(doses)

        v = obs{j};
        rows(j,:) = { ...
            doses(j),numel(v),median(v,'omitnan'),mean(v,'omitnan'), ...
            std(v,0,'omitnan'),local_q(v,2.5),local_q(v,97.5)};
    end

    T = cell2table(rows,'VariableNames',{ ...
        'Induction_nM','NRep','MedianMEFLcell','MeanMEFLcell', ...
        'StdMEFLcell','CI2p5','CI97p5'});
end

function B = local_bootstrap_primary(doses,obs,Nboot)

    B.Basal = nan(Nboot,1);
    B.TotalRange = nan(Nboot,1);
    B.PositiveExcursion = nan(Nboot,1);
    B.EC50 = nan(Nboot,1);

    nDose = numel(doses);

    for b = 1:Nboot

        y = nan(nDose,1);

        for j = 1:nDose
            v = obs{j};
            ii = randi(numel(v),numel(v),1);
            vr = v(ii);
            y(j) = median(vr,'omitnan');
        end

        F = local_primary_features(doses,y);

        B.Basal(b) = F.Basal;
        B.TotalRange(b) = F.TotalRange;
        B.PositiveExcursion(b) = F.PositiveExcursion;
        B.EC50(b) = F.EC50;
    end
end

function F = local_primary_features(doses,y)

    doses = doses(:);
    y = y(:);

    [doses,ord] = sort(doses);
    y = y(ord);

    i0 = find(abs(doses)<=1e-12,1);
    assert(~isempty(i0),'Explicit 0 nM dose is required.');

    basal = y(i0);
    totalRange = max(y)-min(y);
    positiveExcursion = max(y)-basal;

    if ~isfinite(positiveExcursion) || positiveExcursion<=0
        ec50 = NaN;
    else
        target = basal + 0.5*positiveExcursion;

        % Operational EC50:
        % enforce only a monotone response envelope for threshold crossing,
        % without fitting a Hill model.
        yMono = cummax(y);

        k = find(yMono>=target,1,'first');

        if isempty(k)
            ec50 = NaN;
        elseif k==1
            ec50 = doses(1);
        else
            x1 = doses(k-1);
            x2 = doses(k);
            y1 = yMono(k-1);
            y2 = yMono(k);

            if ~isfinite(y1) || ~isfinite(y2) || abs(y2-y1)<eps
                ec50 = 0.5*(x1+x2);
            else
                f = (target-y1)/(y2-y1);
                f = min(max(f,0),1);
                ec50 = x1 + f*(x2-x1);
            end
        end
    end

    F = struct();
    F.Basal = basal;
    F.TotalRange = totalRange;
    F.PositiveExcursion = positiveExcursion;
    F.EC50 = ec50;
end

function B = local_bootstrap_hill(doses,obs,Nboot)

    B.HillN = nan(Nboot,1);
    B.Smax = nan(Nboot,1);
    B.HillK = nan(Nboot,1);

    nDose = numel(doses);

    for b = 1:Nboot

        y = nan(nDose,1);

        for j = 1:nDose
            v = obs{j};
            ii = randi(numel(v),numel(v),1);
            vr = v(ii);
            y(j) = median(vr,'omitnan');
        end

        H = local_fit_hill(doses,y);

        if H.Valid
            B.HillN(b) = H.HillN;
            B.Smax(b) = H.Smax;
            B.HillK(b) = H.K;
        end
    end
end

function H = local_fit_hill(x,y)

    x = x(:);
    y = y(:);

    H = struct('Valid',false,'HillN',NaN,'Smax',NaN,'K',NaN);

    if any(~isfinite(x)) || any(~isfinite(y))
        return
    end

    F = local_primary_features(x,y);

    if ~isfinite(F.PositiveExcursion) || F.PositiveExcursion<=0
        return
    end

    ymax = max(y);
    ymin = min(y);

    if ymax<=0 || ymax<=ymin
        return
    end

    % Parameterization:
    % y = scale * [b0 + (1-b0)*x^n/(K^n+x^n)]
    hillfun = @(p,z) p(4).*(p(1) + (1-p(1)).*(z.^p(2))./(p(3).^p(2)+z.^p(2)));

    b0guess = min(max(ymin/ymax,0.001),0.95);
    Kguess = F.EC50;

    if ~isfinite(Kguess) || Kguess<=0
        posx = x(x>0);
        if isempty(posx)
            return
        end
        Kguess = median(posx);
    end

    p0 = [b0guess 2 Kguess ymax];

    lb = [0 0.2 0.01 0];
    ub = [1 8 max(x)*5 max(y)*10];

    opts = optimset('Display','off', ...
        'MaxFunEvals',2000,'MaxIter',1000, ...
        'TolFun',1e-8,'TolX',1e-8);

    try
        pfit = lsqcurvefit(hillfun,p0,x,y,lb,ub,opts);
    catch
        return
    end

    if any(~isfinite(pfit)) || pfit(2)<=0 || pfit(2)>8
        return
    end

    xfine = linspace(min(x),max(x),2000);
    yfine = hillfun(pfit,xfine);

    if any(~isfinite(yfine))
        return
    end

    dx = diff(xfine);
    dy = diff(yfine);

    sens = dy./dx;

    if isempty(sens) || all(~isfinite(sens))
        return
    end

    H.Valid = true;
    H.HillN = pfit(2);
    H.Smax = max(sens(isfinite(sens)));
    H.K = pfit(3);
end

function r = local_ratio_distribution(num,den)

    num = num(:);
    den = den(:);

    n = min(numel(num),numel(den));
    num = num(1:n);
    den = den(1:n);

    good = isfinite(num) & isfinite(den) & den>0 & num>=0;

    r = nan(n,1);
    r(good) = num(good)./den(good);
end

function d = local_difference_distribution(a,b)

    a = a(:);
    b = b(:);

    n = min(numel(a),numel(b));
    a = a(1:n);
    b = b(1:n);

    good = isfinite(a) & isfinite(b);

    d = nan(n,1);
    d(good) = a(good)-b(good);
end

function q = local_q(x,p)

    x = x(isfinite(x));

    if isempty(x)
        q = NaN;
    else
        q = prctile(x,p);
    end
end

function T = local_rbs_correlations(R,core)

    k = R.Kappa0Mean;

    metrics = { ...
        'HighPositiveDR',R.HighPositiveDR; ...
        'LowPositiveDR',R.LowPositiveDR; ...
        'HighEC50',R.HighEC50; ...
        'LowEC50',R.LowEC50; ...
        'PositiveDR_LowHigh',R.PositiveDR_LowHigh; ...
        'EC50_LowHigh',R.EC50_LowHigh};

    rows = cell(size(metrics,1)*2,5);
    rr = 0;

    for m = 1:size(metrics,1)

        metricName = string(metrics{m,1});
        y = metrics{m,2};

        rr = rr+1;
        rows(rr,:) = {metricName,"CORE_4",sum(core), ...
            local_spearman(k(core),y(core)), ...
            local_loglog_r2(k(core),y(core))};

        rr = rr+1;
        rows(rr,:) = {metricName,"ALL_5_WITH_B0030_ANOMALY",numel(k), ...
            local_spearman(k,y), ...
            local_loglog_r2(k,y)};
    end

    T = cell2table(rows,'VariableNames',{ ...
        'Metric','Subset','N','SpearmanRho','LogLogR2'});
end

function r = local_spearman(x,y)

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    if numel(x)<3
        r = NaN;
        return
    end

    try
        r = corr(x(:),y(:),'Type','Spearman','Rows','complete');
    catch
        r = NaN;
    end
end

function r2 = local_loglog_r2(x,y)

    good = isfinite(x) & isfinite(y) & x>0 & y>0;
    x = log10(x(good));
    y = log10(y(good));

    if numel(x)<3
        r2 = NaN;
        return
    end

    p = polyfit(x,y,1);
    yh = polyval(p,x);

    ssres = sum((y-yh).^2);
    sstot = sum((y-mean(y)).^2);

    if sstot<=0
        r2 = NaN;
    else
        r2 = 1-ssres/sstot;
    end
end
