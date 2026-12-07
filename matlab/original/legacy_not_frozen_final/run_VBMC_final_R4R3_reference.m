%% RUN_VBMC_FINAL_R4R3_REFERENCE
% Final 7-parameter VBMC inference for the frozen FdeR digital twin.
%
% Posterior parameters (all sampled in log10 coordinates):
%   etaTF, kG_R3, kdNar, beta, n_nar, KI_TF_rel, B
%
% Identification information ONLY:
%   1) R4R3 five native features (joint bootstrap covariance)
%   2) R3R3/R4R3 DynamicRange ratio
%   3) R4R4/R4R3 Leakiness ratio
%
% The seven summaries are represented by one JOINT transformed covariance,
% avoiding double-counting the R4R3 denominators as independent evidence.
%
% Independent kappa0 uncertainty is deliberately NOT added as an eighth
% inferred parameter here. The posterior is conditional on central kappa0;
% kappa0 uncertainty will be propagated in posterior predictive/design-map
% calculations after this inference. This keeps the final mechanistic
% posterior at the pre-declared seven positive parameters.

clearvars -except biosensorResults datos_Exp_select
clc

fprintf('\n============================================================\n');
fprintf('FINAL VBMC -- R4R3 REFERENCE / FROZEN MODEL\n');
fprintf('7 PARAMETERS, JOINT 7D CALIBRATION SUMMARY\n');
fprintf('============================================================\n\n');

%% 1) Load latest background-gate checkpoint
files = dir('Data_pFdeR_background_gate_*.mat');
if isempty(files)
    error(['No Data_pFdeR_background_gate_*.mat found in current folder. ', ...
           'Copy this script into the completed gate folder or add that folder to the path.']);
end
[~,ix] = max([files.datenum]);
bgFile = files(ix).name;
S = load(bgFile);

required = {'background_gate','pBg','g_all','bs3','bs4','bs44'};
for k=1:numel(required)
    if ~isfield(S,required{k})
        error('%s is missing variable %s.',bgFile,required{k});
    end
end

G = S.background_gate;
p = S.pBg;
g_all = S.g_all;

core = G.theta_background_aware(:)';
if numel(core)~=5
    error('Expected theta_background_aware = [etaTF,kG_R3,kdNar,beta,n_nar].');
end

theta0 = [core, p.KI_TF_rel, p.obs_background];
paramNames = {'etaTF','kG_R3','kdNar','beta','n_nar','KI_TF_rel','B'};

p.param_names = {'etaTF','kG_R3','kdNar','beta','n_nar','KI_TF_rel','obs_background'};
p.TFpenalty_enabled = true;
p.background_enabled = true;
p.mI_TF = 1.0;

fprintf('Source checkpoint: %s\n',bgFile);
fprintf('Initial physical point:\n');
disp(array2table(theta0,'VariableNames',paramNames));

%% 2) Prior support / VBMC plausible box
% The statistical prior is uniform in log10 coordinates over [LB,UB].
% PLB/PUB guide VBMC initialization but do not change that prior.
LB_phys  = [1e-5, 0.05,   20, 1e-7, 0.50, 0.1,   10];
UB_phys  = [2.00,  100,  4000, 0.20, 4.00, 1e4, 2000];
PLB_phys = [1e-3, 0.50,   60, 1e-5, 0.80, 5.0,  500];
PUB_phys = [0.50,   40, 2000, 5e-3, 2.50, 100, 1200];

LB = log10(LB_phys);
UB = log10(UB_phys);
PLB = log10(PLB_phys);
PUB = log10(PUB_phys);
x0 = log10(theta0);

if any(x0<=LB) || any(x0>=UB)
    error('Initial point lies on/outside hard bounds.');
end

%% 3) Build the joint experimental calibration distribution once
calib = build_final_calibration_summary(S.bs3,S.bs4,S.bs44, ...
    'NJointBootstrap',20000, ...
    'CovShrinkage',0.10, ...
    'Seed',20260920);

fprintf('Joint bootstrap samples = %d\n',calib.nBootstrap);
fprintf('Joint covariance condition number = %.4g\n',calib.covCondition);

%% 4) Objective and mandatory preflight
fun = @(z) logPosterior_final_model(z,p,g_all,calib,LB,UB,'Verbose',false);
[lp0,d0] = logPosterior_final_model(x0,p,g_all,calib,LB,UB,'Verbose',true);
if lp0 <= -1e11 || isfield(d0,'error')
    if isfield(d0,'error')
        error('Initial final log posterior invalid: %s',d0.error);
    else
        error('Initial final log posterior returned penalty value.');
    end
end

fprintf('\nInitial joint-summary fit:\n');
T0 = table(calib.displayExp(:),d0.displaySim(:), ...
    100*(d0.displaySim(:)-calib.displayExp(:))./calib.displayExp(:), ...
    'VariableNames',{'ExperimentalBootstrapCenter','Simulated','RelativeError_pct'}, ...
    'RowNames',calib.summaryNames);
disp(T0);
fprintf('Initial Mahalanobis^2 = %.4f\n',d0.mahal2);

%% 5) VBMC
options = vbmc('defaults');
options.MaxFunEvals = 320;
options.TolStableCount = 20;
options.Display = 'iter';
options.Plot = true;

fprintf('\nVBMC settings:\n');
fprintf('  MaxFunEvals   = %d\n',options.MaxFunEvals);
fprintf('  TolStableCount= %d\n',options.TolStableCount);
fprintf('  objective simulations use one 6-task parfor batch per evaluation\n');

[vp,elbo,exitflag,output] = vbmc(fun,x0,LB,UB,PLB,PUB,options);

%% 6) Posterior sample and summary in physical coordinates
Nsamp = 10000;
Zs = vbmc_rnd(vp,Nsamp);
Theta = 10.^Zs;

postMean = mean(Theta,1);
postMedian = median(Theta,1);
postStd = std(Theta,0,1);
postCI = prctile(Theta,[2.5 97.5],1);

Tpost = table(postMean(:),postMedian(:),postStd(:),postCI(1,:)',postCI(2,:)', ...
    'VariableNames',{'Mean','Median','Std','CI2p5','CI97p5'}, ...
    'RowNames',paramNames);

fprintf('\n============================================================\n');
fprintf('FINAL CONDITIONAL POSTERIOR SUMMARY\n');
fprintf('ELBO = %.6g | exitflag = %g\n',elbo,exitflag);
fprintf('============================================================\n');
disp(Tpost);

% Evaluate posterior median for a compact deterministic diagnostic.
zMed = log10(postMedian);
[lpMed,dMed] = logPosterior_final_model(zMed,p,g_all,calib,LB,UB,'Verbose',true);
Tmed = table(calib.displayExp(:),dMed.displaySim(:), ...
    100*(dMed.displaySim(:)-calib.displayExp(:))./calib.displayExp(:), ...
    'VariableNames',{'ExperimentalBootstrapCenter','PosteriorMedianPrediction','RelativeError_pct'}, ...
    'RowNames',calib.summaryNames);
fprintf('\nCalibration summaries at posterior median:\n');
disp(Tmed);
fprintf('Posterior-median Mahalanobis^2 = %.4f\n',dMed.mahal2);

%% 7) Lightweight posterior visualization if available
try
    if exist('cornerplot','file')==2
        cornerplot(Theta,paramNames);
    else
        figure('Color','w');
        plotmatrix(log10(Theta));
        sgtitle('Final posterior samples (log10 coordinates)');
    end
catch ME
    warning('Posterior visualization skipped: %s',ME.message);
end

%% 8) Save everything needed for posterior predictive calculations
final_vbmc = struct();
final_vbmc.source_background_gate = bgFile;
final_vbmc.param_names = paramNames;
final_vbmc.theta_initial = theta0;
final_vbmc.LB_phys = LB_phys;
final_vbmc.UB_phys = UB_phys;
final_vbmc.PLB_phys = PLB_phys;
final_vbmc.PUB_phys = PUB_phys;
final_vbmc.elbo = elbo;
final_vbmc.exitflag = exitflag;
final_vbmc.output = output;
final_vbmc.posterior_table = Tpost;
final_vbmc.posterior_mean = postMean;
final_vbmc.posterior_median = postMedian;
final_vbmc.posterior_CI95 = postCI;
final_vbmc.median_logpost = lpMed;
final_vbmc.median_mahal2 = dMed.mahal2;
final_vbmc.kappa_uncertainty_status = ...
    'Conditional posterior at central kappa0; propagate independent kappa0 uncertainty in posterior predictive stage.';

outname = ['Data_pFdeR_final_VBMC_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
save(outname,'final_vbmc','vp','Zs','Theta','calib','p','g_all','-v7.3');

fprintf('\nSaved final posterior: %s\n',outname);
fprintf('NEXT: posterior predictive checks with independent kappa0 propagation.\n');
