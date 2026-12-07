function [doses,response] = simulate_fder_final_window_curve(x,cfg,experiment,design,addBackground)
% NEW read-only replication of the exact 5-state model used in frozen VBMC.
% Source of ODE: logPosterior_primary_batchaware_meanwindow.m / local_model.
% x: 1x11 PHYSICAL parameter draw; experiment 1 or 2; design e.g. 'R4R3'.
% The uninduced and pre-induction stages are independent of dose, and thus
% are simulated once here, whereas the archived likelihood repeats them.
if nargin<5,addBackground=true;end
assert(numel(x)==11,'Expected 11 physical parameters.');
assert(experiment==1 || experiment==2,'Only matched Exp1/Exp2 supported.');
assert(any(strcmp(design,{'R4R3','R3R3','R4R4','R3R4'})),'Unknown design.');
x=x(:)';
if experiment==1,g=cfg.g1;else,g=cfg.g2;end
p=cfg.p0;q=cfg.qR4_nominal;
if design(2)=='4',qTF=q;else,qTF=q^(1-x(7));end
if design(4)=='4',qOUT=q;else,qOUT=1;end
p.kappa0_TF=qTF*p.kappa0_R3;
p.kappa0_OUT=qOUT*p.kappa0_R3;
p.etaTF=x(1);p.kG_R3=x(2);
p.kdNar=x(3);if experiment==2,p.kdNar=x(3)*x(11);end
p.beta=x(4);p.n_nar=x(5);p.KI_TF_rel=x(6);p.rho0_TF=x(8);
p.dg=log(2)/(10*60);
doses=g.induction(:);
response=nan(numel(doses),1);
p.Vext=p.Vext_0;
Initial0=g.Initial;Initial0(g.ODindex)=1;
[~,z0]=ode23t(@(t,z)local_model(t,z,g.Texp0,g.Gexp0,p),g.tspan0,Initial0,g.options);
p.Vext=p.Vext_plate;
Initial1=z0(end,:);Initial1(g.ODindex)=g.parti_initial;
Initial1(g.GFPindex)=g.gfp_initial;
[t1,z1]=ode23t(@(t,z)local_model(t,z,g.Texp1,g.Gexp1,p),g.tspan1,Initial1,g.options);
for k=1:numel(doses)
    Initial2=z1(end,:);Initial2(g.ODindex)=g.parti_induction;
    Initial2(g.GFPindex)=g.gfp_induction;
    Initial2(g.Nare_index)=doses(k)*p.nar_to_molec;
    [t2,z2]=ode23s(@(t,z)local_model(t,z,g.Texp2,g.Gexp2,p),g.tspan2,Initial2,g.options);
    tv=[t1(1:end-1);t2]; xv=[z1(1:end-1,:);z2];
    Tsim=[g.Texp1(1:end-1);g.Texp2];Tsim(end)=tv(end);
    X=interp1(tv,xv,Tsim);
    response(k)=mean(X(cfg.obsWindow(1):cfg.obsWindow(2),g.GFPindex),'omitnan');
end
if addBackground
    if experiment==1,response=response+x(9);else,response=response+x(10);end
end
end

% local_model below is verbatim from final archived likelihood source.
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
