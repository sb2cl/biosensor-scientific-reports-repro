%% freeze_final_FdeR_experimental_blocks.m
% Freeze the final experimental feature-extraction implementation used by
% the manuscript.
%
% FINAL POLICY
%   - Primary observation window: samples [72 108]
%   - GFP/MEFLcell
%   - one temporal mean per biological replicate
%   - experiment-level QC decides whether a block is retained
%   - per-dose temporal QC remains DIAGNOSTIC ONLY
%   - ALL planned induction levels with finite data are retained
%   - Leak requires an explicit 0-uM control
%   - R4R3 Exp5 is excluded from dose-response inference because several
%     inducer concentrations are known to be wrong
%
% Outputs explicit experiment/architecture blocks rather than pooling across
% experiments. This is the production representation aligned with the final
% batch-aware inference.
%
% NO ODE / NO VBMC / NO BADS.

clearvars
clc

fprintf('\n============================================================\n');
fprintf('FREEZE FINAL FdeR EXPERIMENTAL BLOCKS\n');
fprintf('ALL FINITE DOSES / EXPLICIT ZERO-DOSE LEAK\n');
fprintf('NO ODE / NO FITTING\n');
fprintf('============================================================\n\n');

rng(20260921,'twister');

obsWindow=[72 108];
Nboot=1000;

assert(isfile('Data_pFdeR.mat'),'Data_pFdeR.mat not found.');
S=load('Data_pFdeR.mat','datos_Exp_select');
Data=S.datos_Exp_select;

%% Run the current review ONLY as experiment-level selection + diagnostics
reviewOut=review_and_select_biosensor_timeseries(Data,obsWindow(1),obsWindow(2), ...
    'ForceWindow',true, ...
    'ForcedWindow',obsWindow, ...
    'SelectionMetric','GFP', ...
    'MakeFigures',false, ...
    'ShowTimecourses',false, ...
    'MaxWindowCV',0.45, ...
    'MaxDeltaRel',0.50, ...
    'MaxDoseDropFrac',0.35, ...
    'MinMonotonicity',0.65, ...
    'MaxMeanCV',0.50, ...
    'MinRelativeRange',0.10, ...
    'MinValidIndFrac',0.50);

% Explicit blocks used by the final analysis.
defs=struct( ...
    'label',{'R3R3_Exp1','R4R3_Exp1','R4R3_Exp2','R4R4_Exp2','R3R3_Exp3'}, ...
    'experiment',{1,1,2,2,3}, ...
    'pattern',{'r3r3','r4r3','r4r3','r4r4','r3r3'});

blocks=struct();

for b=1:numel(defs)
    d=defs(b);
    ir=local_find_review(reviewOut,d.experiment,d.pattern);
    rv=reviewOut(ir);

    fprintf('%-11s -> Exp %d | strain %d | %s | Selected=%d | diagnostic usable=%d/%d\n', ...
        d.label,rv.experiment,rv.strainIndex,rv.strainId,logical(rv.Selected), ...
        sum(rv.Usable.GFP),numel(rv.Usable.GFP));

    if ~rv.Selected
        error('%s is not selected by experiment-level QC. Review before freezing.',d.label);
    end

    [inductions,X,doseTable]=local_extract_all_finite_doses(rv,Data,obsWindow,'MEFLcell');

    if ~any(abs(inductions)<=1e-12)
        error('%s has no explicit 0-uM control. Leak cannot be defined.',d.label);
    end

    stats=biosensorStats4(inductions,X, ...
        'Nboot',Nboot, ...
        'SmoothFrac',0.07, ...
        'MakePlots',false, ...
        'SensitivityThresholdFrac',0.3);

    B=struct();
    B.label=d.label;
    B.experimentIndex=d.experiment;
    B.strainIndex=rv.strainIndex;
    B.strainId=rv.strainId;
    B.Selected=logical(rv.Selected);
    B.observationWindow=obsWindow;
    B.inductions=inductions;
    B.expressionSamples=X;
    B.doseDiagnostic=doseTable;
    B.stats=stats;
    B.review=rv;

    blocks.(d.label)=B;
end

%% Compact feature table
featureNames={'Leakiness','DynamicRange','EC50','Sensitivity_max','Hill_coefficient'};
rows={};

for b=1:numel(defs)
    lab=defs(b).label;
    st=blocks.(lab).stats;
    for f=1:numel(featureNames)
        v=st.Bootstrap.(featureNames{f})(:);
        v=v(isfinite(v));
        q=prctile(v,[2.5 50 97.5]);
        rows(end+1,:)={string(lab),string(featureNames{f}),q(2),q(1),q(3)}; %#ok<AGROW>
    end
end

Tfeatures=cell2table(rows,'VariableNames', ...
    {'Block','Feature','Median','CI2p5','CI97p5'});

fprintf('\nFinal frozen block features:\n');
disp(Tfeatures);

%% Explicit excluded experiment note
excluded=struct();
excluded.R4R3_Exp5.reason = ...
    'Excluded from dose-response inference: inducer concentrations 145, 175, 250 and 400 uM are known to be incorrect.';
excluded.R4R3_Exp5.experimentIndex = 5;
excluded.R4R3_Exp5.wrongNominalConcentrations_uM = [145 175 250 400];

%% Save
stamp=datestr(now,'yyyymmdd_HHMMSS');
matName=['Data_pFdeR_final_experimental_blocks_' stamp '.mat'];
csvName=['final_FdeR_experimental_block_features_' stamp '.csv'];

policy=struct();
policy.observationWindow=obsWindow;
policy.signal='MEFLcell';
policy.extraction='temporal mean per replicate';
policy.dosePolicy='all planned finite doses after experiment-level acceptance; per-dose QC diagnostic only';
policy.leakDefinition='explicit induction == 0 uM';
policy.experiment5='excluded from dose-response inference due known incorrect inducer concentrations';

save(matName,'blocks','Tfeatures','policy','excluded','reviewOut','-v7.3');
writetable(Tfeatures,csvName);

fprintf('\nSaved:\n  %s\n  %s\n',matName,csvName);
fprintf('\nDONE. Final experimental-block extraction is frozen.\n');

%% ========================================================================
% Local helpers
% ========================================================================

function ir=local_find_review(reviewOut,expIndex,pattern)
    hit=false(numel(reviewOut),1);
    for r=1:numel(reviewOut)
        hit(r)=reviewOut(r).experiment==expIndex && ...
            contains(lower(string(reviewOut(r).strainId)),lower(string(pattern)));
    end
    cand=find(hit);
    if numel(cand)~=1
        error('Expected one review entry for Exp %d / %s, found %d.', ...
            expIndex,pattern,numel(cand));
    end
    ir=cand;
end

function [inductions,X,T]=local_extract_all_finite_doses(rv,Data,obsWindow,signalField)
    if iscell(Data)
        evol=Data{rv.experiment};
    else
        evol=Data(rv.experiment);
    end

    strain=evol.medios.strains(rv.strainIndex);
    inds=rv.inductions(:);
    validSorted=find(isfinite(inds));

    rawInds=nan(numel(strain.data),1);
    for j=1:numel(strain.data)
        if isfield(strain.data(j),'Inducc')
            rawInds(j)=str2double(strtrim(char(strain.data(j).Inducc)));
        end
    end

    entries=cell(numel(validSorted),1);
    diagRows={};

    for ii=1:numel(validSorted)
        js=validSorted(ii);
        target=inds(js);
        jr=find(abs(rawInds-target)<1e-12,1,'first');
        if isempty(jr), continue; end
        if ~isfield(strain.data(jr),signalField), continue; end

        Y=strain.data(jr).(signalField);
        if isempty(Y), continue; end
        if obsWindow(2)>size(Y,1)
            error('Window exceeds data for Exp %d strain %d dose %.8g.', ...
                rv.experiment,rv.strainIndex,target);
        end

        Yw=Y(obsWindow(1):obsWindow(2),:);
        expr=mean(Yw,1,'omitnan');
        expr=expr(isfinite(expr) & expr>=0);
        if isempty(expr), continue; end

        E=struct();
        E.induction=target;
        E.expression=expr;
        entries{ii}=E;

        usableDiag=false;
        windowValid=false;
        doseConsistent=false;
        if numel(rv.Usable.GFP)>=js, usableDiag=logical(rv.Usable.GFP(js)); end
        if isfield(rv,'ValidWindow') && numel(rv.ValidWindow)>=js
            windowValid=logical(rv.ValidWindow(js));
        elseif isfield(rv,'Window') && isfield(rv.Window,'Valid') && numel(rv.Window.Valid)>=js
            windowValid=logical(rv.Window.Valid(js));
        end
        if isfield(rv,'DoseConsistent') && isfield(rv.DoseConsistent,'GFP') && numel(rv.DoseConsistent.GFP)>=js
            doseConsistent=logical(rv.DoseConsistent.GFP(js));
        end

        diagRows(end+1,:)={target,usableDiag,windowValid,doseConsistent, ...
            median(expr),mean(expr),numel(expr)}; %#ok<AGROW>
    end

    entries=entries(~cellfun(@isempty,entries));
    assert(~isempty(entries),'No finite doses extracted.');

    vals=cellfun(@(e)e.induction,entries);
    [inductions,ord]=sort(vals(:));
    entries=entries(ord);

    maxRep=max(cellfun(@(e)numel(e.expression),entries));
    X=nan(numel(entries),maxRep);
    for i=1:numel(entries)
        v=entries{i}.expression;
        X(i,1:numel(v))=v;
    end

    T=cell2table(diagRows,'VariableNames', ...
        {'Induction','UsableDiagnostic','WindowValidDiagnostic', ...
         'DoseConsistentDiagnostic','ReplicateMedian','ReplicateMean','Nrep'});
    T=sortrows(T,'Induction');
end
