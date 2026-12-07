%% run_final_batchaware_ppc_core.m
% Posterior predictive MODEL-distribution audit for the final batch-aware
% FdeR-PfdeO posterior.
%
% Uses a moderate posterior subsample and reuses the exact final
% logPosterior simulator, so model and data use the same mean [72:108]
% observation operator.
%
% This script covers all matched Exp1/Exp2 observables and the independent
% qR4 reporter-coordinate check. R3R3 Exp3 is deliberately NOT simulated
% here because a new-experiment nuisance/context policy must be declared
% before that external replication can be interpreted.
%
% NO VBMC / NO BADS.

clearvars
clc

fprintf('\n============================================================\n');
fprintf('FINAL BATCH-AWARE POSTERIOR PREDICTIVE CORE AUDIT\n');
fprintf('MATCHED EXP1/EXP2 + INDEPENDENT qR4\n');
fprintf('NO VBMC / NO BADS\n');
fprintf('============================================================\n\n');

rng(20260921,'twister');
Nppc=300;          % ~4 ODE dose-response blocks per draw
NexpMC=50000;
Nq=100000;

%% Load final posterior
ff=dir('Data_pFdeR_final_batchaware_VBMC_*.mat');
ff=ff(~contains({ff.name},'LAUNCH') & ~contains({ff.name},'metadata_fixed'));
assert(~isempty(ff),'No final batch-aware VBMC MAT file found.');
[~,ix]=max([ff.datenum]);
postFile=ff(ix).name;
S=load(postFile,'Xs','cfg');
Xs=S.Xs;
cfg=S.cfg;

assert(size(Xs,2)==11,'Expected 11 physical posterior parameters.');
Nppc=min(Nppc,size(Xs,1));
sel=randperm(size(Xs,1),Nppc);
Xppc=Xs(sel,:);
Zppc=local_encode_matrix(Xppc);

fprintf('Posterior source: %s\n',postFile);
fprintf('Posterior draws used for ODE PPC: %d\n',Nppc);
fprintf('Observation window: [%d %d]\n',cfg.obsWindow(1),cfg.obsWindow(2));

%% Simulate posterior draws
% Feature order: Leak, DR, EC50, Smax, Hill
P41=nan(Nppc,5); P31=nan(Nppc,5); P42=nan(Nppc,5); P44=nan(Nppc,5);
logp=nan(Nppc,1); valid=false(Nppc,1);
err=cell(Nppc,1);

t0=tic;
parfor i=1:Nppc
    try
        [lp,D]=logPosterior_primary_batchaware_meanwindow(Zppc(i,:),cfg);
        if isfield(D,'stats')
            P41(i,:)=local_feature_row(D.stats.R4R3_E1);
            P31(i,:)=local_feature_row(D.stats.R3R3_E1);
            P42(i,:)=local_feature_row(D.stats.R4R3_E2);
            P44(i,:)=local_feature_row(D.stats.R4R4_E2);
            logp(i)=lp;
            valid(i)=all(isfinite([P41(i,:) P31(i,:) P42(i,:) P44(i,:)]));
        elseif isfield(D,'error')
            err{i}=D.error;
        end
    catch ME
        err{i}=ME.message;
    end
end
runtime=toc(t0);

fprintf('PPC ODE runtime: %.2f min\n',runtime/60);
fprintf('Valid posterior simulations: %d/%d\n',sum(valid),Nppc);

P41=P41(valid,:); P31=P31(valid,:); P42=P42(valid,:); P44=P44(valid,:);
XppcValid=Xppc(valid,:);
assert(size(P41,1)>=100,'Too few valid PPC draws.');

%% Experimental matched source
M=load(cfg.source_matched);
featureNames={'Leakiness','DynamicRange','EC50','Sensitivity_max','Hill_coefficient'};
blockNames={'R4R3_Exp1','R3R3_Exp1','R4R3_Exp2','R4R4_Exp2'};
Bexp={M.stats_R4R3_TF,M.stats_R3R3_TF,M.stats_R4R3_OUT,M.stats_R4R4_OUT};
P={P41,P31,P42,P44};

rows={};
for b=1:4
    for f=1:5
        ev=Bexp{b}.Bootstrap.(featureNames{f});
        ev=ev(isfinite(ev));
        eq=prctile(ev,[2.5 50 97.5]);
        pq=prctile(P{b}(:,f),[2.5 50 97.5]);

        role=local_role(blockNames{b},featureNames{f});
        rows(end+1,:)={string(blockNames{b}),string(featureNames{f}),role, ...
            eq(2),eq(1),eq(3),pq(2),pq(1),pq(3), ...
            local_inside(eq(2),pq(1),pq(3)), ...
            local_inside(pq(2),eq(1),eq(3))}; %#ok<AGROW>
    end
end

Tfeatures=cell2table(rows,'VariableNames',{ ...
    'Block','Feature','Role', ...
    'ExperimentalMedian','ExperimentalCI2p5','ExperimentalCI97p5', ...
    'PosteriorModelMedian','PosteriorModelCI2p5','PosteriorModelCI97p5', ...
    'ExperimentalMedianInsidePosteriorCI','PosteriorMedianInsideExperimentalCI'});

fprintf('\n============================================================\n');
fprintf('BLOCK/FEATURE POSTERIOR MODEL DISTRIBUTIONS\n');
fprintf('============================================================\n');
disp(Tfeatures);

%% Matched contrasts from posterior draws
Cpost=struct();
Cpost.TF_LeakDiff=P31(:,1)-P41(:,1);
Cpost.TF_DRratio=P31(:,2)./P41(:,2);
Cpost.TF_ECratio=P31(:,3)./P41(:,3);
Cpost.OUT_LeakDiff=P42(:,1)-P44(:,1);
Cpost.OUT_DRratio_nominal=P44(:,2)./P42(:,2);
Cpost.OUT_ECratio=P44(:,3)./P42(:,3);

% Experimental MC contrasts using the same independence convention as the
% final likelihood builder across architecture-level bootstrap objects.
E31=local_joint_boot(M.stats_R3R3_TF,featureNames);
E41=local_joint_boot(M.stats_R4R3_TF,featureNames);
E42=local_joint_boot(M.stats_R4R3_OUT,featureNames);
E44=local_joint_boot(M.stats_R4R4_OUT,featureNames);
E31=E31(all(isfinite(E31),2),:); E41=E41(all(isfinite(E41),2),:);
E42=E42(all(isfinite(E42),2),:); E44=E44(all(isfinite(E44),2),:);

i31=randi(size(E31,1),NexpMC,1); i41=randi(size(E41,1),NexpMC,1);
i42=randi(size(E42,1),NexpMC,1); i44=randi(size(E44,1),NexpMC,1);
A31=E31(i31,:); A41=E41(i41,:); A42=E42(i42,:); A44=E44(i44,:);

Cexp=struct();
Cexp.TF_LeakDiff=A31(:,1)-A41(:,1);
Cexp.TF_DRratio=A31(:,2)./A41(:,2);
Cexp.TF_ECratio=A31(:,3)./A41(:,3);
Cexp.OUT_LeakDiff=A42(:,1)-A44(:,1);
Cexp.OUT_DRratio=A44(:,2)./A42(:,2);
Cexp.OUT_ECratio=A44(:,3)./A42(:,3);

contrastNames={'TF_LeakDiff','TF_DRratio','TF_ECratio', ...
    'OUT_LeakDiff','OUT_DRratio_nominal','OUT_ECratio'};
expField={'TF_LeakDiff','TF_DRratio','TF_ECratio', ...
    'OUT_LeakDiff','OUT_DRratio','OUT_ECratio'};
roles={'IN LIKELIHOOD','IN LIKELIHOOD','IN LIKELIHOOD', ...
    'IN LIKELIHOOD / nuisance','HELD-OUT nominal q','HELD-OUT'};

crow={};
for k=1:numel(contrastNames)
    ep=Cexp.(expField{k}); ep=ep(isfinite(ep));
    pp=Cpost.(contrastNames{k}); pp=pp(isfinite(pp));
    eq=prctile(ep,[2.5 50 97.5]); pq=prctile(pp,[2.5 50 97.5]);
    crow(end+1,:)={string(contrastNames{k}),string(roles{k}), ...
        eq(2),eq(1),eq(3),pq(2),pq(1),pq(3), ...
        local_inside(eq(2),pq(1),pq(3))}; %#ok<AGROW>
end
Tcontrasts=cell2table(crow,'VariableNames',{ ...
    'Contrast','Role','ExperimentalMedian','ExperimentalCI2p5','ExperimentalCI97p5', ...
    'PosteriorModelMedian','PosteriorModelCI2p5','PosteriorModelCI97p5', ...
    'ExperimentalMedianInsidePosteriorCI'});

fprintf('\n============================================================\n');
fprintf('MATCHED CONTRAST DISTRIBUTIONS\n');
fprintf('============================================================\n');
disp(Tcontrasts);

%% Independent qR4 predictive distribution for held-out reporter DR ratio
k3mu=0.1458; k3sd=0.0186;
k4mu=0.0049; k4sd=0.0008;
k3=local_positive_normal(k3mu,k3sd,Nq);
k4=local_positive_normal(k4mu,k4sd,Nq);
qdraw=k4./k3;
qQ=prctile(qdraw,[2.5 50 97.5]);
expOUT=Cexp.OUT_DRratio;
expOUT=expOUT(isfinite(expOUT));
eQ=prctile(expOUT,[2.5 50 97.5]);

fprintf('\n============================================================\n');
fprintf('INDEPENDENT REPORTER-RBS COORDINATE CHECK\n');
fprintf('============================================================\n');
fprintf('Experimental OUT DR ratio: %.5f [%.5f, %.5f]\n',eQ(2),eQ(1),eQ(3));
fprintf('Independent qR4 prediction: %.5f [%.5f, %.5f]\n',qQ(2),qQ(1),qQ(3));
fprintf('Experimental median inside qR4 95%%: %s\n', ...
    string(local_inside(eQ(2),qQ(1),qQ(3))));

%% Derived posterior parameter quantities useful for reporting
qNom=cfg.qR4_nominal;
fold=(1/qNom).^XppcValid(:,7);
kd2=XppcValid(:,3).*XppcValid(:,11);
foldQ=prctile(fold,[2.5 50 97.5]);
kd2Q=prctile(kd2,[2.5 50 97.5]);

fprintf('\nDerived quantities from PPC posterior subset:\n');
fprintf('effective TF fold R3/R4: %.4f [%.4f, %.4f]\n',foldQ(2),foldQ(1),foldQ(3));
fprintf('kdNar Exp2: %.3f [%.3f, %.3f]\n',kd2Q(2),kd2Q(1),kd2Q(3));

%% Save
stamp=datestr(now,'yyyymmdd_HHMMSS');
matName=['Data_pFdeR_final_batchaware_PPC_core_' stamp '.mat'];
csvF=['final_batchaware_PPC_features_' stamp '.csv'];
csvC=['final_batchaware_PPC_contrasts_' stamp '.csv'];

ppc=struct();
ppc.posterior_source=postFile;
ppc.Nrequested=Nppc;
ppc.Nvalid=size(P41,1);
ppc.runtime_seconds=runtime;
ppc.observation_window=cfg.obsWindow;
ppc.qR4_independent_CI95=qQ;
ppc.experimental_OUT_DRratio_CI95=eQ;
ppc.effective_TF_fold_CI95=foldQ;
ppc.kdNar_Exp2_CI95=kd2Q;
ppc.Exp3_status='NOT RUN: new-experiment nuisance/context policy must be declared first.';

save(matName,'ppc','Tfeatures','Tcontrasts','P41','P31','P42','P44', ...
    'XppcValid','Cpost','Cexp','qdraw','-v7.3');
writetable(Tfeatures,csvF);
writetable(Tcontrasts,csvC);

fprintf('\nSaved:\n  %s\n  %s\n  %s\n',matName,csvF,csvC);
fprintf('\nIMPORTANT: R3R3 Exp3 remains a separate external-replication gate.\n');
fprintf('Do not silently borrow B1/B2 or cK2 for Exp3. Declare that policy first.\n');
fprintf('\nDONE.\n');

%% Local helpers
function Z=local_encode_matrix(X)
    Z=nan(size(X));
    Z(:,1)=log(X(:,1)); Z(:,2)=log(X(:,2)); Z(:,3)=log(X(:,3));
    Z(:,4)=log(X(:,4)); Z(:,5)=log(X(:,5)); Z(:,6)=log(X(:,6));
    Z(:,7)=X(:,7); Z(:,8)=log(X(:,8));
    Z(:,9)=log1p(X(:,9)); Z(:,10)=log1p(X(:,10)); Z(:,11)=log(X(:,11));
end

function r=local_feature_row(s)
    r=[s.Leakiness,s.DynamicRange,s.EC50,s.Sensitivity_max,s.Hill_coefficient];
end

function role=local_role(block,feat)
    b=string(block); f=string(feat);
    if b=="R4R3_Exp1" && any(f==["Leakiness","DynamicRange","EC50"])
        role="IN LIKELIHOOD absolute";
    elseif b=="R3R3_Exp1" && any(f==["Leakiness","DynamicRange","EC50"])
        role="IN LIKELIHOOD via matched contrast";
    elseif b=="R4R3_Exp2" && any(f==["Leakiness","EC50"])
        role="IN LIKELIHOOD absolute";
    elseif b=="R4R4_Exp2" && f=="Leakiness"
        role="IN LIKELIHOOD via leak contrast";
    else
        role="HELD-OUT / PPC";
    end
end

function X=local_joint_boot(bs,names)
    n=numel(bs.Bootstrap.(names{1}));
    X=nan(n,numel(names));
    for j=1:numel(names)
        v=bs.Bootstrap.(names{j})(:);
        assert(numel(v)==n,'Bootstrap length mismatch.');
        X(:,j)=v;
    end
end

function x=local_positive_normal(mu,sd,N)
    x=mu+sd*randn(N,1);
    bad=x<=0;
    while any(bad)
        x(bad)=mu+sd*randn(sum(bad),1);
        bad=x<=0;
    end
end

function tf=local_inside(x,lo,hi)
    tf=isfinite(x) && x>=lo && x<=hi;
end
