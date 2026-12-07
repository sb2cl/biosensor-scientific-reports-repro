function [logpost,diagOut] = logPosterior_primary_batchaware_meanwindow(z,cfg)
% LOGPOSTERIOR_PRIMARY_BATCHAWARE_MEANWINDOW
%
% Final batch-aware feature likelihood for the FdeR-PfdeO digital twin.
% Model and experiment use the same temporal observation operator:
% mean over sample indices [72:108].
%
% Likelihood blocks:
%   Exp1 6D: R4R3 absolute Leak/DR/EC50 + matched R3R3/R4R3
%            leak difference, DR ratio, EC50 ratio.
%   Exp2 3D: R4R3 absolute Leak/EC50 + matched R4R3-R4R4 leak difference.
%
% Held out from likelihood:
%   R4R3 Exp2 DR; R4R4 Exp2 DR and EC50; Hill; Smax; R3R3 Exp3.
%
% Priors are uniform in PHYSICAL coordinates within hard bounds. Because
% VBMC samples transformed coordinates z, the appropriate log-Jacobian is
% added below.
%
% 2026-09-21

penalty = cfg.penaltyValue;
diagOut = struct();

try
    x = local_decode(z);

    if any(~isfinite(x)) || any(x<=0 & [true true true true true true false true false false true])
        logpost = penalty;
        return
    end

    if any(x < cfg.physical_LB) || any(x > cfg.physical_UB)
        logpost = penalty;
        return
    end

    etaTF = x(1);
    kG = x(2);
    kdNar = x(3);
    beta = x(4);
    nNar = x(5);
    KI = x(6);
    gamma = x(7);
    rho0 = x(8);
    B1 = x(9);
    B2 = x(10);
    cK2 = x(11);

    p0 = cfg.p0;
    qR4 = cfg.qR4_nominal;

    % RBS definitions.
    p43 = p0;
    p43.kappa0_TF = p0.kappa0_R4;
    p43.kappa0_OUT = p0.kappa0_R3;

    p33 = p0;
    qTF_R3eff = qR4^(1-gamma);
    p33.kappa0_TF = qTF_R3eff*p0.kappa0_R3;
    p33.kappa0_OUT = p0.kappa0_R3;

    p44 = p0;
    p44.kappa0_TF = p0.kappa0_R4;
    p44.kappa0_OUT = p0.kappa0_R4;

    % Common physical core for experiment 1.
    pars1 = [etaTF,kG,kdNar,beta,nNar,KI];
    pars2 = pars1;
    pars2(3) = kdNar*cK2;

    y41c = local_sim_mean_window(pars1,p43,cfg.g1,rho0,cfg.obsWindow);
    y31c = local_sim_mean_window(pars1,p33,cfg.g1,rho0,cfg.obsWindow);
    y42c = local_sim_mean_window(pars2,p43,cfg.g2,rho0,cfg.obsWindow);
    y44c = local_sim_mean_window(pars2,p44,cfg.g2,rho0,cfg.obsWindow);

    if any(~isfinite([y41c;y31c;y42c;y44c])) || ...
       any([y41c;y31c;y42c;y44c] < 0)
        logpost = penalty;
        return
    end

    y41 = y41c + B1;
    y31 = y31c + B1;
    y42 = y42c + B2;
    y44 = y44c + B2;

    s41 = biosensorFeaturesDeterministic(cfg.g1.induction,y41);
    s31 = biosensorFeaturesDeterministic(cfg.g1.induction,y31);
    s42 = biosensorFeaturesDeterministic(cfg.g2.induction,y42);
    s44 = biosensorFeaturesDeterministic(cfg.g2.induction,y44);

    leakDiff1 = s31.Leakiness-s41.Leakiness;
    leakDiff2 = s42.Leakiness-s44.Leakiness;

    if any([s41.Leakiness,s41.DynamicRange,s41.EC50, ...
            s31.DynamicRange,s31.EC50,s42.Leakiness,s42.EC50, ...
            leakDiff1,leakDiff2] <= 0) || ...
       any(~isfinite([s41.Leakiness,s41.DynamicRange,s41.EC50, ...
            s31.DynamicRange,s31.EC50,s42.Leakiness,s42.EC50, ...
            leakDiff1,leakDiff2]))
        logpost = penalty;
        return
    end

    z1 = [ ...
        log(s41.Leakiness); ...
        log(s41.DynamicRange); ...
        log(s41.EC50); ...
        log(leakDiff1); ...
        log(s31.DynamicRange/s41.DynamicRange); ...
        log(s31.EC50/s41.EC50) ...
        ];

    z2 = [ ...
        log(s42.Leakiness); ...
        log(s42.EC50); ...
        log(leakDiff2) ...
        ];

    [ll1,mahal1] = local_mvn_logkernel(z1,cfg.target.exp1);
    [ll2,mahal2] = local_mvn_logkernel(z2,cfg.target.exp2);

    % Uniform priors in physical coordinates -> Jacobian in z-space.
    % gamma is untransformed and contributes zero Jacobian.
    logJac = ...
        log(etaTF) + log(kG) + log(kdNar) + log(beta) + ...
        log(nNar) + log(KI) + log(rho0) + ...
        log(B1+1) + log(B2+1) + log(cK2);

    logpost = ll1 + ll2 + logJac;

    if ~isfinite(logpost)
        logpost = penalty;
        return
    end

    if nargout>1
        diagOut.physical = x;
        diagOut.z1 = z1;
        diagOut.z2 = z2;
        diagOut.loglik_exp1 = ll1;
        diagOut.loglik_exp2 = ll2;
        diagOut.mahal_exp1 = mahal1;
        diagOut.mahal_exp2 = mahal2;
        diagOut.logJacobian = logJac;
        diagOut.stats = struct('R4R3_E1',s41,'R3R3_E1',s31, ...
            'R4R3_E2',s42,'R4R4_E2',s44);
    end

catch ME
    logpost = penalty;
    if nargout>1
        diagOut.error = ME.message;
    end
end

end

%% ========================================================================
% Local helpers
% ========================================================================

function x = local_decode(z)
    x = nan(size(z));
    x(1) = exp(z(1));
    x(2) = exp(z(2));
    x(3) = exp(z(3));
    x(4) = exp(z(4));
    x(5) = exp(z(5));
    x(6) = exp(z(6));
    x(7) = z(7);
    x(8) = exp(z(8));
    x(9) = exp(z(9))-1;
    x(10)= exp(z(10))-1;
    x(11)= exp(z(11));
end

function [ll,mahal] = local_mvn_logkernel(z,B)
    r = z-B.mu;
    q = B.L\r;
    mahal = sum(q.^2);
    d = numel(z);
    ll = -0.5*(mahal + B.logdet + d*log(2*pi));
end

function y = local_sim_mean_window(pars,p,g,rho0,obsWindow)
    etaTF = pars(1);
    kG = pars(2);
    kdNar = pars(3);
    beta = pars(4);
    nNar = pars(5);
    KI = pars(6);

    p.etaTF = etaTF;
    p.kG_R3 = kG;
    p.kdNar = kdNar;
    p.beta = beta;
    p.n_nar = nNar;
    p.KI_TF_rel = KI;
    p.obs_background = 0;
    p.background_enabled = false;

    p.dg = log(2)/(10*60);
    p.doubling = log(2)/g.mu_null;
    p.rho0_TF = rho0;

    nInd = numel(g.induction);
    y = nan(nInd,1);
    options = g.options;

    for j=1:nInd
        p.Vext = p.Vext_0;
        Initial0 = g.Initial;
        Initial0(g.ODindex)=1;

        [~,x0] = ode23t(@(t,x)local_model(t,x,g.Texp0,g.Gexp0,p), ...
            g.tspan0,Initial0,options);

        p.Vext = p.Vext_plate;
        Initial1 = x0(end,:);
        Initial1(g.ODindex)=g.parti_initial;
        Initial1(g.GFPindex)=g.gfp_initial;

        [t1,x1] = ode23t(@(t,x)local_model(t,x,g.Texp1,g.Gexp1,p), ...
            g.tspan1,Initial1,options);

        Initial2 = x1(end,:);
        Initial2(g.ODindex)=g.parti_induction;
        Initial2(g.GFPindex)=g.gfp_induction;
        Initial2(g.Nare_index)=g.induction(j)*p.nar_to_molec;

        [t2,x2] = ode23s(@(t,x)local_model(t,x,g.Texp2,g.Gexp2,p), ...
            g.tspan2,Initial2,options);

        tv=[t1(1:end-1);t2];
        xv=[x1(1:end-1,:);x2];

        Tsim=[g.Texp1(1:end-1);g.Texp2];
        Tsim(end)=tv(end);
        X=interp1(tv,xv,Tsim);

        if obsWindow(2)>size(X,1)
            error('Observation window exceeds simulated time grid.');
        end

        y(j)=mean(X(obsWindow(1):obsWindow(2),g.GFPindex),'omitnan');
    end
end

function dxdt = local_model(t,x,Tvector,Gvector,p)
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

        GFP=max(x(m+2),0);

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
        dxdt(m+2)=GFP_prod-(p.dg+mu).*GFP;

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
