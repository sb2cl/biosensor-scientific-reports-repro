% Naringenin FdeR-PfdeO biosensor model
% Reduced mechanistic model for specification-driven RBS design
%
% IDENTIFIABLE TF PARAMETERIZATION
% ---------------------------------
% The R3R3 dose-response cannot identify the absolute B0034-FdeR
% translation scale kTL_R3 and the PfdeO activation threshold kdfO
% separately. They enter the promoter activation only through their ratio:
%
%       etaTF = kTL_R3 / kdfO
%
% We therefore infer etaTF directly and fix kdfO to an arbitrary positive
% gauge value (p.kdfO_gauge). The corresponding translation scale used to
% propagate the FdeR state is
%
%       kTL_R3(gauge) = etaTF * kdfO_gauge
%
% Changing the gauge rescales the unobserved absolute FdeR state but leaves
% the predicted biosensor dose-response invariant (up to numerical error).
%
% RBS design coordinates:
%   RBS(TF)  -> qTF  = kappa0_TF  / kappa0_R3
%   RBS(OUT) -> qOUT = kappa0_OUT / kappa0_R3
%
% Therefore:
%   etaTF(RBS) = etaTF_R3 * qTF
%   kG(RBS)    = kG_R3     * qOUT
%
% The constitutive transcription rate omega_J23106 and the kappa0 values
% are inherited from the independent Nature Communications biopart study.

function dxdt = model_exp_biosensor(t,x,Tvector,Gvector,p)

Ncell = p.Ncell;
Size  = p.Size;

dxdt = zeros(size(x));

% Experiment-specific growth rate [min^-1]
p.mu = interp1(Tvector,Gvector,t,'linear','extrap');

% Physical RBS coordinates relative to R3 = B0034
qTF  = p.kappa0_TF  / p.kappa0_R3;
qOUT = p.kappa0_OUT / p.kappa0_R3;

% Gauge-fixed translation scale corresponding to the identifiable etaTF.
kTL_R3_gauge = p.etaTF * p.kdfO_gauge;

for k = 1:Ncell
    m = Size*(k-1)+1;

    %% =============================================================
    % 1) FdeR synthesis
    % ==============================================================
    % x(m) = gauge-dependent FdeR abundance [molecules/cell]
    %
    % mRNA quasi-steady-state:
    %   mR_ss = CN * omega_J23106 / (dmR + mu)
    %
    % The selected TF RBS rescales the effective translation through qTF.

    FdeR = max(x(m),0);

    kTL_FdeR = kTL_R3_gauge * qTF;

    FdeR_prod = ...
        kTL_FdeR * p.CN(k) * p.omega_J23106 / ...
        (p.dmR(k) + p.mu);

    dxdt(m,1) = ...
        FdeR_prod - (p.dR(k) + p.mu)*FdeR;


    %% =============================================================
    % 2) Intracellular naringenin
    % ==============================================================
    % x(m+1) = intracellular naringenin [molecules/cell]

    Nar = max(x(m+1),0);

    dxdt(m+1,1) = ...
        p.D * p.Vcell/p.Vext * x(Size*Ncell+1) ...
        - p.D*Nar ...
        - (p.dA(k) + p.mu)*Nar;


    %% =============================================================
    % 3) FdeR-Nar-PfdeO regulation and GFP synthesis
    % ==============================================================
    % x(m+2) = GFP [molecules/cell]
    %
    % Regulatory structure:
    %   Nar + FdeR -> active FdeR -> PfdeO -> GFP
    %
    % Because FdeR abundance scales with etaTF*qTF while the activation
    % threshold uses the fixed gauge p.kdfO_gauge, weakening the TF RBS
    % shifts the sensing threshold to higher inducer concentrations.

    GFP = max(x(m+2),0);

    % Convert intracellular molecular abundances to concentrations.
    Nar_uM  = Nar  * p.molec_to_uM;
    FdeR_nM = FdeR * p.molec_to_nM;

    % Fraction of FdeR activated by naringenin.
    fNar = Nar_uM.^p.n_nar ./ ...
        (p.kdNar.^p.n_nar + Nar_uM.^p.n_nar + eps);

    % Effective active FdeR concentration [nM].
    FdeR_active_nM = FdeR_nM .* fNar;

    % PfdeO activation by active FdeR.
    Hact = FdeR_active_nM.^p.n_fdeO ./ ...
        (p.kdfO_gauge.^p.n_fdeO + ...
         FdeR_active_nM.^p.n_fdeO + eps);

    % Optional TF-abundance-dependent output-capacity penalty.
    %
    % IMPORTANT: the absolute FdeR concentration is gauge-dependent under
    % the etaTF parameterization. Therefore the penalty is formulated with
    % the gauge-invariant normalized total TF abundance
    %
    %     FdeR_rel = [FdeR] / kdfO_gauge
    %
    % and NOT with absolute [FdeR]. KI_TF_rel is dimensionless.
    % The term acts only on the inducible component, leaving beta as the
    % basal promoter activity. This is an effective high-TF capacity term;
    % it should not yet be interpreted as a specific molecular mechanism.
    TFcapacity = 1.0;
    if isfield(p,'TFpenalty_enabled') && p.TFpenalty_enabled
        FdeR_rel = FdeR_nM ./ p.kdfO_gauge;
        TFcapacity = 1 ./ (1 + (FdeR_rel./p.KI_TF_rel).^p.mI_TF);
    end

    % Promoter activity. With the penalty disabled, this reduces exactly to
    % the previous minimal activation-only model.
    PfdeO = p.beta + (1-p.beta).*Hact.*TFcapacity;

    % Maximal output capacity for the reference PfdeO-B0034-GFP arm.
    % Output RBS changes enter only through the independent kappa0 ratio.
    kG_eff = p.kG_R3 * qOUT;

    GFP_prod = ...
        kG_eff * p.CN(k) / (p.dmg(k) + p.mu) .* PfdeO;

    dxdt(m+2,1) = ...
        GFP_prod - (p.dg + p.mu).*GFP;


    %% =============================================================
    % 4) Experimental cell population
    % ==============================================================
    dxdt(m+3,1) = p.mu*x(m+3);
end


%% =================================================================
% 5) Extracellular naringenin
% ==================================================================
m = 1;
Narext = max(x(Size*Ncell+1),0);

intracellular_Nar_sum = sum(x(m+1:Size:Size*Ncell));

dxdt(Size*Ncell+1,1) = ...
    - p.D*x(m+3)*p.Vcell/p.Vext*Narext ...
    + p.D*x(m+3)*intracellular_Nar_sum ...
    - p.dAe*Narext;

end
