%% run_R3R3_Exp3_external_replication.m
% Separate external-replication gate for R3R3 Exp3.
%
% PURPOSE
%   Test whether the final posterior transfers to a new experimental batch
%   for the SAME R3R3 architecture without borrowing B1, B2 or cK2.
%
% STRICT POLICY
%   - use the final shared circuit posterior
%   - R3R3 genetic architecture
%   - cK3 = 1 (no experiment-specific potency refit)
%   - no additive B3 is estimated
%   - therefore primary validation is restricted to quantities invariant to
%     an additive observation background: DynamicRange and EC50
%   - Hill and Smax are descriptive PPC only
%   - Leak is NOT claimed as externally predicted because B3 is unknown
%
% CONTEXT CONDITIONING
%   The simulation uses the measured Exp3 growth trajectory and the same
%   state-initialization convention used by the fitted twin. Thus this is an
%   external fluorescence dose-response prediction CONDITIONAL on measured
%   experimental context, not a sequence-only de novo prediction.
%
% Requires first running:
%   freeze_final_FdeR_experimental_blocks.m
%
% NO VBMC / NO BADS / NO REFIT.

clearvars
clc

fprintf('\n============================================================\n');
fprintf('R3R3 EXP3 EXTERNAL REPLICATION GATE\n');
fprintf('STRICT SHARED POTENCY / NO B3 / NO cK3 FIT\n');
fprintf('============================================================\n\n');

rng(20260921,'twister');
Nppc=300;

%% Final posterior
ff=dir('Data_pFdeR_final_batchaware_VBMC_*.mat');
ff=ff(~contains({ff.name},'LAUNCH') & ~contains({ff.name},'metadata_fixed'));
assert(~isempty(ff),'No final batch-aware VBMC file found.');
[~,ix]=max([ff.datenum]);
postFile=ff(ix).name;
P=load(postFile,'Xs','cfg');
Xs=P.Xs;
cfg=P.cfg;

%% Frozen experimental blocks
ef=dir('Data_pFdeR_final_experimental_blocks_*.mat');
assert(~isempty(ef), ...
    'Run freeze_final_FdeR_experimental_blocks.m first.');
[~,ix]=max([ef.datenum]);
expFile=ef(ix).name;
E=load(expFile,'blocks','policy');
assert(isfield(E.blocks,'R3R3_Exp3'),'Frozen file has no R3R3_Exp3 block.');
B3=E.blocks.R3R3_Exp3;

fprintf('Posterior source: %s\n',postFile);
fprintf('Experimental source: %s\n',expFile);
fprintf('R3R3 Exp3: Exp %d | strain %d | %s\n', ...
    B3.experimentIndex,B3.strainIndex,B3.strainId);
fprintf('Observation window: [%d %d]\n',cfg.obsWindow(1),cfg.obsWindow(2));

%% Build Exp3 context from raw experiment
assert(isfile('Data_pFdeR.mat'),'Data_pFdeR.mat not found.');
D=load('Data_pFdeR.mat','datos_Exp_select');
Data=D.datos_Exp_select;
if iscell(Data)
    evol=Data{B3.experimentIndex};
else
    evol=Data(B3.experimentIndex);
end

stepTime=evol.time_OD(2)-evol.time_OD(1);
t1=cfg.obsWindow(1)*stepTime/60;
t2=cfg.obsWindow(2)*stepTime/60;
g3=build_g_from_evol(evol,B3.strainIndex,t1,t2);

assert(cfg.obsWindow(2)<=numel(g3.timeEXP), ...
    'Observation window exceeds Exp3 context.');

fprintf('Exp3 context uses measured growth trajectory and standard twin initialization convention.\n');
fprintf('No B3 and no cK3 are estimated.\n');

%% Experimental distributions
featureNames={'DynamicRange','EC50','Sensitivity_max','Hill_coefficient'};
expQ=nan(numel(featureNames),3);
for k=1:numel(featureNames)
    v=B3.stats.Bootstrap.(featureNames{k})(:);
    v=v(isfinite(v));
    expQ(k,:)=prctile(v,[2.5 50 97.5]);
end

%% Posterior subsample and simulations
Nppc=min(Nppc,size(Xs,1));
sel=randperm(size(Xs,1),Nppc);
Xsub=Xs(sel,:);

Pred=nan(Nppc,4);
valid=false(Nppc,1);
err=cell(Nppc,1);

p0=cfg.p0;
qR4=cfg.qR4_nominal;
obsWindow=cfg.obsWindow;

tRun=tic;
parfor i=1:Nppc
    try
        x=Xsub(i,:);

        etaTF=x(1);
        kG=x(2);
        kdNar=x(3);      % STRICT shared potency; cK3 = 1
        beta=x(4);
        nNar=x(5);
        KI=x(6);
        gamma=x(7);
        rho0=x(8);

        pp=p0;
        qTF_R3eff=qR4^(1-gamma);
        pp.kappa0_TF=qTF_R3eff*p0.kappa0_R3;
        pp.kappa0_OUT=p0.kappa0_R3;

        pars=[etaTF,kG,kdNar,beta,nNar,KI];
        y=local_sim_mean_window(pars,pp,g3,rho0,obsWindow);

        % No B3 is added. DR/EC50/Hill/Smax are invariant to a constant
        % additive observation background under the final feature model.
        st=biosensorFeaturesDeterministic(g3.induction,y);

        Pred(i,:)=[st.DynamicRange,st.EC50,st.Sensitivity_max,st.Hill_coefficient];
        valid(i,:)=all(isfinite(Pred(i,:)));
    catch ME
        err{i}=ME.message;
    end
end
runtime=toc(tRun);

Pred=Pred(valid,:);
fprintf('ODE PPC runtime: %.2f min\n',runtime/60);
fprintf('Valid posterior simulations: %d/%d\n',size(Pred,1),Nppc);
assert(size(Pred,1)>=100,'Too few valid Exp3 PPC simulations.');

%% Summary
rows={};
for k=1:numel(featureNames)
    pq=prctile(Pred(:,k),[2.5 50 97.5]);
    eq=expQ(k,:);
    role="PPC / shape";
    if any(strcmp(featureNames{k},{'DynamicRange','EC50'}))
        role="PRIMARY external replication";
    end

    rows(end+1,:)={string(featureNames{k}),role, ...
        eq(2),eq(1),eq(3),pq(2),pq(1),pq(3), ...
        local_inside(eq(2),pq(1),pq(3)), ...
        local_inside(pq(2),eq(1),eq(3))}; %#ok<AGROW>
end

T=cell2table(rows,'VariableNames',{ ...
    'Feature','Role','ExperimentalMedian','ExperimentalCI2p5','ExperimentalCI97p5', ...
    'PosteriorModelMedian','PosteriorModelCI2p5','PosteriorModelCI97p5', ...
    'ExperimentalMedianInsidePosteriorCI','PosteriorMedianInsideExperimentalCI'});

fprintf('\n============================================================\n');
fprintf('R3R3 EXP3 EXTERNAL PPC\n');
fprintf('============================================================\n');
disp(T);

drRow=T(T.Feature=="DynamicRange",:);
ecRow=T(T.Feature=="EC50",:);
passDR=drRow.ExperimentalMedianInsidePosteriorCI;
passEC=ecRow.ExperimentalMedianInsidePosteriorCI;

fprintf('\nPRIMARY EXTERNAL-REPLICATION DECISION\n');
fprintf('  DynamicRange experimental median inside posterior CI: %s\n',string(passDR));
fprintf('  EC50 experimental median inside posterior CI:         %s\n',string(passEC));

if passDR && passEC
    fprintf('\nPASS: strict shared-potency external replication passes for DR + EC50.\n');
elseif passDR || passEC
    fprintf('\nPARTIAL: one primary external feature passes and one does not.\n');
else
    fprintf('\nFAIL: strict external DR + EC50 replication does not pass.\n');
end

fprintf('\nLeak is intentionally not assessed because no B3 was estimated.\n');
fprintf('Hill/Smax are descriptive only and do not veto the primary gate.\n');

%% Compare experimental Exp3 against Exp1 R3R3
M=load(cfg.source_matched,'stats_R3R3_TF');
fprintf('\n============================================================\n');
fprintf('EXPERIMENTAL BATCH SHIFT: R3R3 EXP3 VS EXP1\n');
fprintf('============================================================\n');

for k=1:numel(featureNames)
    v1=M.stats_R3R3_TF.Bootstrap.(featureNames{k});
    v3=B3.stats.Bootstrap.(featureNames{k});
    q1=prctile(v1(isfinite(v1)),[2.5 50 97.5]);
    q3=prctile(v3(isfinite(v3)),[2.5 50 97.5]);
    fprintf('%-18s Exp1 %.6g [%.6g, %.6g] | Exp3 %.6g [%.6g, %.6g]\n', ...
        featureNames{k},q1(2),q1(1),q1(3),q3(2),q3(1),q3(3));
end

%% Save
stamp=datestr(now,'yyyymmdd_HHMMSS');
matName=['Data_pFdeR_R3R3_Exp3_external_PPC_' stamp '.mat'];
csvName=['R3R3_Exp3_external_PPC_' stamp '.csv'];

gate=struct();
gate.posterior_source=postFile;
gate.experimental_source=expFile;
gate.Nrequested=Nppc;
gate.Nvalid=size(Pred,1);
gate.runtime_seconds=runtime;
gate.policy='shared posterior; cK3=1; no B3; primary DR+EC50; conditional on measured Exp3 context';
gate.passDR=passDR;
gate.passEC50=passEC;
gate.primaryPass=passDR && passEC;

save(matName,'gate','T','Pred','Xsub','B3','g3','-v7.3');
writetable(T,csvName);

fprintf('\nSaved:\n  %s\n  %s\n',matName,csvName);
fprintf('\nDONE. No parameter was fitted to Exp3.\n');

%% ========================================================================
% Local helpers
% ========================================================================

function y=local_sim_mean_window(pars,p,g,rho0,obsWindow)
    etaTF=pars(1);
    kG=pars(2);
    kdNar=pars(3);
    beta=pars(4);
    nNar=pars(5);
    KI=pars(6);

    p.etaTF=etaTF;
    p.kG_R3=kG;
    p.kdNar=kdNar;
    p.beta=beta;
    p.n_nar=nNar;
    p.KI_TF_rel=KI;
    p.obs_background=0;
    p.background_enabled=false;

    p.dg=log(2)/(10*60);
    p.doubling=log(2)/g.mu_null;
    p.rho0_TF=rho0;

    nInd=numel(g.induction);
    y=nan(nInd,1);
    options=g.options;

    for j=1:nInd
        p.Vext=p.Vext_0;
        Initial0=g.Initial;
        Initial0(g.ODindex)=1;

        [~,x0]=ode23t(@(t,x)local_model(t,x,g.Texp0,g.Gexp0,p), ...
            g.tspan0,Initial0,options);

        p.Vext=p.Vext_plate;
        Initial1=x0(end,:);
        Initial1(g.ODindex)=g.parti_initial;
        Initial1(g.GFPindex)=g.gfp_initial;

        [t1,x1]=ode23t(@(t,x)local_model(t,x,g.Texp1,g.Gexp1,p), ...
            g.tspan1,Initial1,options);

        Initial2=x1(end,:);
        Initial2(g.ODindex)=g.parti_induction;
        Initial2(g.GFPindex)=g.gfp_induction;
        Initial2(g.Nare_index)=g.induction(j)*p.nar_to_molec;

        [t2,x2]=ode23s(@(t,x)local_model(t,x,g.Texp2,g.Gexp2,p), ...
            g.tspan2,Initial2,options);

        tv=[t1(1:end-1);t2];
        xv=[x1(1:end-1,:);x2];

        Tsim=[g.Texp1(1:end-1);g.Texp2];
        Tsim(end)=tv(end);
        X=interp1(tv,xv,Tsim);

        y(j)=mean(X(obsWindow(1):obsWindow(2),g.GFPindex),'omitnan');
    end
end

function dxdt=local_model(t,x,Tvector,Gvector,p)
    Ncell=p.Ncell;
    Size=p.Size;
    dxdt=zeros(size(x));

    mu=interp1(Tvector,Gvector,t,'linear','extrap');

    qTF=p.kappa0_TF/p.kappa0_R3;
    qOUT=p.kappa0_OUT/p.kappa0_R3;
    kTL_R3_gauge=p.etaTF*p.kdfO_gauge;

    for k=1:Ncell
        m=Size*(k-1)+1;

        FdeR=max(x(m),0);
        kTL_FdeR=kTL_R3_gauge*qTF;
        FdeR_prod=kTL_FdeR*p.CN(k)*p.omega_J23106/(p.dmR(k)+mu);
        dxdt(m)=FdeR_prod-(p.dR(k)+mu)*FdeR;

        Nar=max(x(m+1),0);
        dxdt(m+1)=p.D*p.Vcell/p.Vext*x(Size*Ncell+1) ...
            -p.D*Nar-(p.dA(k)+mu)*Nar;

        Nar_uM=Nar*p.molec_to_uM;
        FdeR_nM=FdeR*p.molec_to_nM;

        fInduced=Nar_uM.^p.n_nar ./ ...
            (p.kdNar.^p.n_nar + Nar_uM.^p.n_nar + eps);

        rho=min(max(p.rho0_TF,0),0.999999);
        fNar=rho+(1-rho).*fInduced;
        FdeR_active_nM=FdeR_nM.*fNar;

        Hact=FdeR_active_nM.^p.n_fdeO ./ ...
            (p.kdfO_gauge.^p.n_fdeO + FdeR_active_nM.^p.n_fdeO + eps);

        FdeR_rel=FdeR_nM./p.kdfO_gauge;
        TFcapacity=1./(1+(FdeR_rel./p.KI_TF_rel).^p.mI_TF);

        PfdeO=p.beta+(1-p.beta).*Hact.*TFcapacity;

        kG_eff=p.kG_R3*qOUT;
        GFP_prod=kG_eff*p.CN(k)/(p.dmg(k)+mu).*PfdeO;
        dxdt(m+2)=GFP_prod-(p.dg+mu).*max(x(m+2),0);

        dxdt(m+3)=mu*x(m+3);
    end

    m=1;
    Narext=max(x(Size*Ncell+1),0);
    intracellular_Nar_sum=sum(x(m+1:Size:Size*Ncell));

    dxdt(Size*Ncell+1)= ...
        -p.D*x(m+3)*p.Vcell/p.Vext*Narext ...
        +p.D*x(m+3)*intracellular_Nar_sum ...
        -p.dAe*Narext;
end

function tf=local_inside(x,lo,hi)
    tf=isfinite(x) && x>=lo && x<=hi;
end
