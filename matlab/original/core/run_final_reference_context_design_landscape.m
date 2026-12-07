%% run_final_reference_context_design_landscape.m
% FINAL POSTERIOR-PREDICTIVE GENETIC DESIGN LANDSCAPE
%
% Context policy:
%   - canonical context = Exp1 R4R3
%   - shared potency kdNar (cK = 1)
%   - no additive observation background
%   - outputs are circuit-intrinsic
%
% Genetic axes:
%   nominal TF RBS coordinate qTF_nom in [qR4,1]
%   nominal output RBS coordinate qOUT in [qR4,1]
%
% TF transfer:
%   qTF_eff = qR4 * (qTF_nom/qR4)^gamma_TF
%
% Reporter scaling:
%   the reporter coordinate is linear in GFP production. Therefore ODEs are
%   solved only at qOUT=1 and circuit basal output / dynamic range are
%   scaled analytically over qOUT. EC50 is invariant to this pure output
%   scale in the background-free circuit response.
%
% Output:
%   posterior median and 95% intervals for
%       - circuit basal output
%       - dynamic range
%       - operational EC50
%   over the full 2D R4-to-R3 design range.
%
% Optional specification probabilities can be enabled by setting thresholds
% below. Leave NaN when no application threshold has been author-approved.
%
% NO FITTING / NO VBMC / NO BADS.

clearvars
clc

fprintf('\n============================================================\n');
fprintf('FINAL REFERENCE-CONTEXT POSTERIOR DESIGN LANDSCAPE\n');
fprintf('TF x REPORTER RBS COORDINATES\n');
fprintf('NO FITTING\n');
fprintf('============================================================\n\n');

rng(20260921,'twister');

%% ------------------------------------------------------------------------
% User-adjustable numerical resolution
% -------------------------------------------------------------------------
Npost = 150;          % posterior draws used for map uncertainty
Ntf   = 31;           % nominal TF-coordinate grid
Nout  = 31;           % nominal reporter-coordinate grid

% Optional application specifications.
% Keep NaN unless the threshold is scientifically/application justified.
spec.EC50_max   = NaN;
spec.DR_min     = NaN;
spec.Basal_max  = NaN;

%% ------------------------------------------------------------------------
% Load final posterior
% -------------------------------------------------------------------------
ff=dir('Data_pFdeR_final_batchaware_VBMC_*.mat');
ff=ff(~contains({ff.name},'LAUNCH') & ~contains({ff.name},'metadata_fixed'));
assert(~isempty(ff),'No final batch-aware VBMC file found.');
[~,ix]=max([ff.datenum]);
postFile=ff(ix).name;
P=load(postFile,'Xs','cfg');
Xs=P.Xs;
cfg=P.cfg;

Npost=min(Npost,size(Xs,1));
sel=randperm(size(Xs,1),Npost);
Xsub=Xs(sel,:);

qR4=cfg.qR4_nominal;
obsWindow=cfg.obsWindow;

fprintf('Posterior source: %s\n',postFile);
fprintf('Posterior draws: %d\n',Npost);
fprintf('Nominal qR4: %.8g\n',qR4);
fprintf('Observation window: [%d %d]\n',obsWindow(1),obsWindow(2));

%% ------------------------------------------------------------------------
% Canonical reference context = Exp1 R4R3
% -------------------------------------------------------------------------
R=load(cfg.source_context);
ct=R.R4R3_reference_fast.context_table;
row1=find(ct.ExperimentIndex==1,1,'first');
assert(~isempty(row1),'Cannot map Exp1 R4R3 reference context.');
gRef=R.g_all{row1};

fprintf('Reference context: R4R3 Exp1\n');
fprintf('Context policy: shared kdNar (cK=1), no additive B_e.\n');

%% ------------------------------------------------------------------------
% Genetic design grids
% -------------------------------------------------------------------------
qTF_nom=logspace(log10(qR4),0,Ntf);
qOUT=logspace(log10(qR4),0,Nout);

% These arrays store qOUT=1 base features for every draw and TF coordinate.
BasalBase=nan(Npost,Ntf);
DRBase=nan(Npost,Ntf);
EC50Base=nan(Npost,Ntf);
HillBase=nan(Npost,Ntf);
SmaxBase=nan(Npost,Ntf);
qTF_eff_draw=nan(Npost,Ntf);

validDraw=false(Npost,1);
err=cell(Npost,1);

p0=cfg.p0;

fprintf('\nRunning posterior map backbone: %d draws x %d TF coordinates...\n',Npost,Ntf);
fprintf('Reporter axis is applied analytically after ODE simulation.\n');

tRun=tic;

parfor i=1:Npost
    try
        x=Xsub(i,:);

        etaTF=x(1);
        kG=x(2);
        kdNar=x(3);     % shared/reference potency; cK = 1
        beta=x(4);
        nNar=x(5);
        KI=x(6);
        gamma=x(7);
        rho0=x(8);

        b=zeros(1,Ntf);
        d=zeros(1,Ntf);
        e=zeros(1,Ntf);
        h=zeros(1,Ntf);
        sm=zeros(1,Ntf);
        qeff=zeros(1,Ntf);

        for jt=1:Ntf
            qnom=qTF_nom(jt);
            qeff(jt)=qR4*(qnom/qR4)^gamma;

            pp=p0;
            pp.kappa0_TF=qeff(jt)*p0.kappa0_R3;
            pp.kappa0_OUT=p0.kappa0_R3;   % qOUT = 1 backbone

            pars=[etaTF,kG,kdNar,beta,nNar,KI];
            y=local_sim_mean_window(pars,pp,gRef,rho0,obsWindow);

            % Circuit basal output is explicitly the simulated 0-uM response.
            iz=find(abs(gRef.induction)<=1e-12,1,'first');
            assert(~isempty(iz),'Reference context lacks 0-uM induction.');
            b(jt)=y(iz);

            st=biosensorFeaturesDeterministic(gRef.induction,y);
            d(jt)=st.DynamicRange;
            e(jt)=st.EC50;
            h(jt)=st.Hill_coefficient;
            sm(jt)=st.Sensitivity_max;
        end

        BasalBase(i,:)=b;
        DRBase(i,:)=d;
        EC50Base(i,:)=e;
        HillBase(i,:)=h;
        SmaxBase(i,:)=sm;
        qTF_eff_draw(i,:)=qeff;
        validDraw(i)=all(isfinite(b)) && all(isfinite(d)) && all(isfinite(e));
    catch ME
        err{i}=ME.message;
    end
end

runtime=toc(tRun);

BasalBase=BasalBase(validDraw,:);
DRBase=DRBase(validDraw,:);
EC50Base=EC50Base(validDraw,:);
HillBase=HillBase(validDraw,:);
SmaxBase=SmaxBase(validDraw,:);
qTF_eff_draw=qTF_eff_draw(validDraw,:);
Xvalid=Xsub(validDraw,:);

Nv=size(BasalBase,1);

fprintf('ODE runtime: %.2f min\n',runtime/60);
fprintf('Valid posterior map draws: %d/%d\n',Nv,Npost);
assert(Nv>=50,'Too few valid posterior map draws.');

%% ------------------------------------------------------------------------
% Expand analytically over reporter axis
% -------------------------------------------------------------------------
% Output translation scales the full background-free GFP response linearly.
% Therefore basal output, DR and Smax scale with qOUT, while EC50 and Hill
% are unchanged.

BasalDraws=nan(Nv,Ntf,Nout);
DRDraws=nan(Nv,Ntf,Nout);
EC50Draws=nan(Nv,Ntf,Nout);

for jo=1:Nout
    BasalDraws(:,:,jo)=BasalBase*qOUT(jo);
    DRDraws(:,:,jo)=DRBase*qOUT(jo);
    EC50Draws(:,:,jo)=EC50Base;
end

%% ------------------------------------------------------------------------
% Posterior summaries
% -------------------------------------------------------------------------
BasalMedian=squeeze(median(BasalDraws,1));
BasalCIlo=squeeze(prctile(BasalDraws,2.5,1));
BasalCIhi=squeeze(prctile(BasalDraws,97.5,1));

DRMedian=squeeze(median(DRDraws,1));
DRCIlo=squeeze(prctile(DRDraws,2.5,1));
DRCIhi=squeeze(prctile(DRDraws,97.5,1));

EC50Median=squeeze(median(EC50Draws,1));
EC50CIlo=squeeze(prctile(EC50Draws,2.5,1));
EC50CIhi=squeeze(prctile(EC50Draws,97.5,1));

% Ensure orientation [TF x OUT].
BasalMedian=reshape(BasalMedian,[Ntf,Nout]);
BasalCIlo=reshape(BasalCIlo,[Ntf,Nout]);
BasalCIhi=reshape(BasalCIhi,[Ntf,Nout]);
DRMedian=reshape(DRMedian,[Ntf,Nout]);
DRCIlo=reshape(DRCIlo,[Ntf,Nout]);
DRCIhi=reshape(DRCIhi,[Ntf,Nout]);
EC50Median=reshape(EC50Median,[Ntf,Nout]);
EC50CIlo=reshape(EC50CIlo,[Ntf,Nout]);
EC50CIhi=reshape(EC50CIhi,[Ntf,Nout]);

%% ------------------------------------------------------------------------
% Optional robust specification probability
% -------------------------------------------------------------------------
hasSpec=isfinite(spec.EC50_max) || isfinite(spec.DR_min) || isfinite(spec.Basal_max);
Pfeasible=[];

if hasSpec
    ok=true(size(BasalDraws));

    if isfinite(spec.EC50_max)
        ok=ok & EC50Draws<=spec.EC50_max;
    end
    if isfinite(spec.DR_min)
        ok=ok & DRDraws>=spec.DR_min;
    end
    if isfinite(spec.Basal_max)
        ok=ok & BasalDraws<=spec.Basal_max;
    end

    Pfeasible=squeeze(mean(ok,1));
    Pfeasible=reshape(Pfeasible,[Ntf,Nout]);
end

%% ------------------------------------------------------------------------
% Known design-corner summaries
% -------------------------------------------------------------------------
corners=struct( ...
    'Name',{'R4R4','R4R3','R3R4','R3R3'}, ...
    'qTF',{qR4,qR4,1,1}, ...
    'qOUT',{qR4,1,qR4,1});

cornerRows={};

for c=1:numel(corners)
    [~,it]=min(abs(log(qTF_nom)-log(corners(c).qTF)));
    [~,io]=min(abs(log(qOUT)-log(corners(c).qOUT)));

    qb=prctile(BasalDraws(:,it,io),[2.5 50 97.5]);
    qd=prctile(DRDraws(:,it,io),[2.5 50 97.5]);
    qe=prctile(EC50Draws(:,it,io),[2.5 50 97.5]);

    cornerRows(end+1,:)={string(corners(c).Name), ...
        corners(c).qTF,corners(c).qOUT, ...
        qb(2),qb(1),qb(3), ...
        qd(2),qd(1),qd(3), ...
        qe(2),qe(1),qe(3)}; %#ok<AGROW>
end

Tcorners=cell2table(cornerRows,'VariableNames',{ ...
    'Design','qTF_nom','qOUT', ...
    'BasalMedian','BasalCI2p5','BasalCI97p5', ...
    'DRMedian','DRCI2p5','DRCI97p5', ...
    'EC50Median','EC50CI2p5','EC50CI97p5'});

fprintf('\n============================================================\n');
fprintf('REFERENCE-CONTEXT DESIGN CORNERS\n');
fprintf('============================================================\n');
disp(Tcorners);

%% ------------------------------------------------------------------------
% Long-format summary table for final figure scripts
% -------------------------------------------------------------------------
nRows=Ntf*Nout;
TFcol=zeros(nRows,1);
OUTcol=zeros(nRows,1);
bmed=zeros(nRows,1); blo=zeros(nRows,1); bhi=zeros(nRows,1);
dmed=zeros(nRows,1); dlo=zeros(nRows,1); dhi=zeros(nRows,1);
emed=zeros(nRows,1); elo=zeros(nRows,1); ehi=zeros(nRows,1);
if hasSpec, pf=zeros(nRows,1); end

r=0;
for it=1:Ntf
    for io=1:Nout
        r=r+1;
        TFcol(r)=qTF_nom(it);
        OUTcol(r)=qOUT(io);

        bmed(r)=BasalMedian(it,io);
        blo(r)=BasalCIlo(it,io);
        bhi(r)=BasalCIhi(it,io);

        dmed(r)=DRMedian(it,io);
        dlo(r)=DRCIlo(it,io);
        dhi(r)=DRCIhi(it,io);

        emed(r)=EC50Median(it,io);
        elo(r)=EC50CIlo(it,io);
        ehi(r)=EC50CIhi(it,io);

        if hasSpec, pf(r)=Pfeasible(it,io); end
    end
end

Tmap=table(TFcol,OUTcol,bmed,blo,bhi,dmed,dlo,dhi,emed,elo,ehi, ...
    'VariableNames',{'qTF_nom','qOUT', ...
    'BasalMedian','BasalCI2p5','BasalCI97p5', ...
    'DRMedian','DRCI2p5','DRCI97p5', ...
    'EC50Median','EC50CI2p5','EC50CI97p5'});

if hasSpec
    Tmap.Pfeasible=pf;
end

%% ------------------------------------------------------------------------
% Save data products -- plotting intentionally left separate
% -------------------------------------------------------------------------
stamp=datestr(now,'yyyymmdd_HHMMSS');

matName=['Data_pFdeR_final_reference_design_landscape_' stamp '.mat'];
csvMap=['final_reference_design_landscape_' stamp '.csv'];
csvCorners=['final_reference_design_corners_' stamp '.csv'];

landscape=struct();
landscape.posterior_source=postFile;
landscape.reference_context='R4R3 Exp1';
landscape.context_policy='shared kdNar; cK=1; no additive B_e; circuit intrinsic';
landscape.observation_window=obsWindow;
landscape.qR4_nominal=qR4;
landscape.qTF_nom=qTF_nom;
landscape.qOUT=qOUT;
landscape.Nposterior=Nv;
landscape.spec=spec;
landscape.BasalMedian=BasalMedian;
landscape.BasalCI2p5=BasalCIlo;
landscape.BasalCI97p5=BasalCIhi;
landscape.DRMedian=DRMedian;
landscape.DRCI2p5=DRCIlo;
landscape.DRCI97p5=DRCIhi;
landscape.EC50Median=EC50Median;
landscape.EC50CI2p5=EC50CIlo;
landscape.EC50CI97p5=EC50CIhi;
landscape.Pfeasible=Pfeasible;
landscape.Tcorners=Tcorners;
landscape.runtime_seconds=runtime;
landscape.policy_note=[ ...
    'Reference-context / locally validated design landscape. ' ...
    'R3R3 Exp3 strict external replication failed for DR and EC50; ' ...
    'do not claim context-free transferability.'];

save(matName,'landscape','Tmap','Tcorners', ...
    'BasalDraws','DRDraws','EC50Draws','qTF_eff_draw','Xvalid','-v7.3');

writetable(Tmap,csvMap);
writetable(Tcorners,csvCorners);

fprintf('\nSaved:\n');
fprintf('  %s\n',matName);
fprintf('  %s\n',csvMap);
fprintf('  %s\n',csvCorners);

if ~hasSpec
    fprintf('\nNo application thresholds were imposed.\n');
    fprintf('Set spec.EC50_max / spec.DR_min / spec.Basal_max only when author-approved.\n');
end

fprintf('\nDONE. Numerical design landscape is frozen.\n');
fprintf('Next step: publication-quality rendering only.\n');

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
