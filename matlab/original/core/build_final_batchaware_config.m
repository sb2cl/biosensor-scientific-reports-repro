function [cfg,z0,LB,UB,PLB,PUB] = build_final_batchaware_config()
% BUILD_FINAL_BATCHAWARE_CONFIG
% Prepare the final feature-based, batch-aware likelihood configuration.
%
% Calibration/discrepancy-identification data entering the likelihood:
%
% EXPERIMENT 1 block (6D, correlated):
%   1 log Leak(R4R3,E1)
%   2 log DR(R4R3,E1)
%   3 log EC50(R4R3,E1)
%   4 log [Leak(R3R3,E1)-Leak(R4R3,E1)]
%   5 log [DR(R3R3,E1)/DR(R4R3,E1)]
%   6 log [EC50(R3R3,E1)/EC50(R4R3,E1)]
%
% EXPERIMENT 2 block (3D, correlated):
%   1 log Leak(R4R3,E2)
%   2 log EC50(R4R3,E2)
%   3 log [Leak(R4R3,E2)-Leak(R4R4,E2)]
%
% Deliberately HELD OUT from the likelihood:
%   - DR(R4R3,E2): cross-context prediction
%   - DR(R4R4,E2): output-axis prediction / independent qR4 validation
%   - EC50(R4R4,E2): output-axis prediction
%   - all Hill and Smax descriptors
%   - R3R3 Exp3: external batch replication diagnostic
%
% The model observation operator is the temporal mean over [72:108].
%
% Parameter vector in PHYSICAL coordinates:
%   [etaTF, kG_R3, kdNar, beta, n_nar, KI_TF_rel,
%    gamma_TF, rho0_TF, B1, B2, cK2]
%
% VBMC operates in transformed coordinates for numerical conditioning.
% Priors are uniform in PHYSICAL coordinates inside the hard bounds;
% the log-Jacobian is added in logPosterior_primary_batchaware_meanwindow.
%
% 2026-09-21

rng(20260921,'twister');

cfg = struct();
cfg.obsWindow = [72 108];
cfg.penaltyValue = -1e12;
cfg.covShrinkage = 0.05;
cfg.NtargetMC = 50000;

%% ------------------------------------------------------------------------
% Sources
% -------------------------------------------------------------------------

mf = dir('Data_pFdeR_matched_experiment_audit_*.mat');
assert(~isempty(mf),'No Data_pFdeR_matched_experiment_audit_*.mat found.');
[~,ix] = max([mf.datenum]);
cfg.source_matched = mf(ix).name;
M = load(cfg.source_matched);

rf = dir('Data_pFdeR_primary_reprofile_meanwindow_*.mat');
assert(~isempty(rf),'No Data_pFdeR_primary_reprofile_meanwindow_*.mat found.');
[~,ix] = max([rf.datenum]);
cfg.source_reprofile = rf(ix).name;
Rprof = load(cfg.source_reprofile);
seed = Rprof.gate.final;

vf = dir('Data_pFdeR_final_VBMC_*.mat');
vf = vf(~contains({vf.name},'CONTINUED'));
assert(~isempty(vf),'No baseline Data_pFdeR_final_VBMC_*.mat found.');
[~,ix] = max([vf.datenum]);
cfg.source_core = vf(ix).name;
V = load(cfg.source_core);
cfg.p0 = V.p;

cf = dir('Data_pFdeR_R4R3_reference_fast_*.mat');
assert(~isempty(cf),'No Data_pFdeR_R4R3_reference_fast_*.mat found.');
[~,ix] = max([cf.datenum]);
cfg.source_context = cf(ix).name;
C = load(cfg.source_context);

ct = C.R4R3_reference_fast.context_table;
row1 = find(ct.ExperimentIndex==1,1,'first');
row2 = find(ct.ExperimentIndex==2,1,'first');
assert(~isempty(row1) && ~isempty(row2),'Could not map Exp1/Exp2 contexts.');
cfg.g1 = C.g_all{row1};
cfg.g2 = C.g_all{row2};

assert(cfg.obsWindow(2)<=numel(cfg.g1.timeEXP) && ...
       cfg.obsWindow(2)<=numel(cfg.g2.timeEXP), ...
       'Observation window exceeds digital-twin time grid.');

%% ------------------------------------------------------------------------
% Experimental bootstrap targets
% -------------------------------------------------------------------------

names = {'Leakiness','DynamicRange','EC50'};
X31 = local_joint_boot(M.stats_R3R3_TF,names);
X41 = local_joint_boot(M.stats_R4R3_TF,names);
X42 = local_joint_boot(M.stats_R4R3_OUT,names);
X44 = local_joint_boot(M.stats_R4R4_OUT,names);

X31 = X31(all(isfinite(X31),2) & all(X31>0,2),:);
X41 = X41(all(isfinite(X41),2) & all(X41>0,2),:);
X42 = X42(all(isfinite(X42),2) & all(X42>0,2),:);
X44 = X44(all(isfinite(X44),2) & all(X44>0,2),:);

N = cfg.NtargetMC;

i31 = randi(size(X31,1),N,1);
i41 = randi(size(X41,1),N,1);
i42 = randi(size(X42,1),N,1);
i44 = randi(size(X44,1),N,1);

A31 = X31(i31,:);
A41 = X41(i41,:);
A42 = X42(i42,:);
A44 = X44(i44,:);

% Experiment 1: reference absolute features + matched TF contrasts.
leakDiff1 = A31(:,1)-A41(:,1);
valid1 = all(A31>0,2) & all(A41>0,2) & leakDiff1>0;
Z1 = [ ...
    log(A41(valid1,1)), ...
    log(A41(valid1,2)), ...
    log(A41(valid1,3)), ...
    log(leakDiff1(valid1)), ...
    log(A31(valid1,2)./A41(valid1,2)), ...
    log(A31(valid1,3)./A41(valid1,3)) ...
    ];

% Experiment 2: reference leak/threshold + OUT leak contrast only.
leakDiff2 = A42(:,1)-A44(:,1);
valid2 = A42(:,1)>0 & A42(:,3)>0 & A44(:,1)>0 & leakDiff2>0;
Z2 = [ ...
    log(A42(valid2,1)), ...
    log(A42(valid2,3)), ...
    log(leakDiff2(valid2)) ...
    ];

cfg.target.exp1 = local_target_block(Z1,cfg.covShrinkage);
cfg.target.exp2 = local_target_block(Z2,cfg.covShrinkage);

cfg.target.exp1.labels = { ...
    'Leak_R4R3_E1', ...
    'DR_R4R3_E1', ...
    'EC50_R4R3_E1', ...
    'LeakDiff_R3R3_minus_R4R3_E1', ...
    'DRratio_R3R3_over_R4R3_E1', ...
    'EC50ratio_R3R3_over_R4R3_E1'};

cfg.target.exp2.labels = { ...
    'Leak_R4R3_E2', ...
    'EC50_R4R3_E2', ...
    'LeakDiff_R4R3_minus_R4R4_E2'};

%% ------------------------------------------------------------------------
% Fixed model structure
% -------------------------------------------------------------------------

cfg.p0.background_enabled = false;
cfg.p0.obs_background = 0;
cfg.p0.TFpenalty_enabled = true;
cfg.p0.mI_TF = 1;
cfg.p0.n_fdeO = 1;

cfg.qR4_nominal = cfg.p0.kappa0_R4/cfg.p0.kappa0_R3;

%% ------------------------------------------------------------------------
% Seed in physical coordinates
% -------------------------------------------------------------------------

physical0 = [ ...
    seed.etaTF, ...
    seed.kG_R3, ...
    seed.kdNar_shared, ...
    seed.beta, ...
    seed.n_nar, ...
    seed.KI_TF_rel, ...
    seed.gamma_TF, ...
    seed.rho0_TF, ...
    seed.B1, ...
    seed.B2, ...
    seed.cK2 ...
    ];

cfg.param_names_physical = { ...
    'etaTF','kG_R3','kdNar_shared','beta','n_nar','KI_TF_rel', ...
    'gamma_TF','rho0_TF','B1','B2','cK2'};

cfg.param_names_transformed = { ...
    'log_etaTF','log_kG_R3','log_kdNar','log_beta','log_n_nar','log_KI', ...
    'gamma_TF','log_rho0','log1p_B1','log1p_B2','log_cK2'};

cfg.seed_physical = physical0;
z0 = local_encode(physical0);

%% ------------------------------------------------------------------------
% Hard and plausible bounds in physical coordinates
% -------------------------------------------------------------------------

physLB = [ ...
    0.010, ...   % etaTF
    3.0, ...     % kG_R3
    300, ...     % kdNar
    1e-6, ...    % beta
    0.80, ...    % n_nar
    3.0, ...     % KI
    0.60, ...    % gamma
    1e-6, ...    % rho0
    0, ...       % B1
    0, ...       % B2
    0.30 ...     % cK2
    ];

physUB = [ ...
    0.20, ...
    40.0, ...
    2500, ...
    5e-3, ...
    3.50, ...
    100, ...
    1.00, ...
    1e-3, ...
    1500, ...
    1800, ...
    1.20 ...
    ];

physPLB = [ ...
    0.030, ...
    8.0, ...
    700, ...
    8e-5, ...
    1.20, ...
    8.0, ...
    0.78, ...
    2e-5, ...
    200, ...
    500, ...
    0.42 ...
    ];

physPUB = [ ...
    0.10, ...
    24.0, ...
    1700, ...
    1.8e-3, ...
    2.50, ...
    45, ...
    0.985, ...
    4e-4, ...
    900, ...
    1300, ...
    0.85 ...
    ];

assert(all(physical0>physLB) && all(physical0<physUB), ...
    'Seed lies outside hard bounds.');

% Ensure algorithmic plausible bounds contain the seed.
physPLB = min(physPLB,0.95*physical0);
physPUB = max(physPUB,1.05*physical0);

cfg.physical_LB = physLB;
cfg.physical_UB = physUB;
cfg.physical_PLB = physPLB;
cfg.physical_PUB = physPUB;

LB = local_encode(physLB);
UB = local_encode(physUB);
PLB = local_encode(physPLB);
PUB = local_encode(physPUB);

% gamma is linear, so local_encode leaves coordinate 7 unchanged.

%% ------------------------------------------------------------------------
% Held-out bookkeeping
% -------------------------------------------------------------------------

cfg.heldout = { ...
    'R4R3 Exp2 DynamicRange', ...
    'R4R4 Exp2 DynamicRange', ...
    'R4R4 Exp2 EC50', ...
    'Hill coefficient for all matched blocks', ...
    'Smax for all matched blocks', ...
    'R3R3 Exp3 external batch replication'};

end

%% ========================================================================
% Local helpers
% ========================================================================

function X = local_joint_boot(bs,names)
    n = numel(bs.Bootstrap.(names{1}));
    X = nan(n,numel(names));
    for j=1:numel(names)
        v = bs.Bootstrap.(names{j})(:);
        assert(numel(v)==n,'Bootstrap length mismatch for %s.',names{j});
        X(:,j)=v;
    end
end

function B = local_target_block(Z,lambda)
    assert(size(Z,1)>100,'Insufficient valid bootstrap-MC draws.');
    B.mu = mean(Z,1)';
    S = cov(Z,1);
    D = diag(diag(S));
    S = (1-lambda)*S + lambda*D;
    jitter = max(1e-10,1e-8*median(diag(S)));
    S = S + jitter*eye(size(S));
    B.Sigma = S;
    B.L = chol(S,'lower');
    B.logdet = 2*sum(log(diag(B.L)));
    B.q = prctile(Z,[2.5 50 97.5],1);
    B.N = size(Z,1);
    B.cond = cond(S);
end

function z = local_encode(x)
    z = nan(size(x));
    z(1) = log(x(1));
    z(2) = log(x(2));
    z(3) = log(x(3));
    z(4) = log(x(4));
    z(5) = log(x(5));
    z(6) = log(x(6));
    z(7) = x(7);
    z(8) = log(x(8));
    z(9) = log1p(x(9));
    z(10)= log1p(x(10));
    z(11)= log(x(11));
end
