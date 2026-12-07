%% run_final_batchaware_vbmc.m
% FINAL VBMC FOR THE FdeR-PfdeO BATCH-AWARE DIGITAL TWIN
%
% Uses:
%   build_final_batchaware_config.m
%   logPosterior_primary_batchaware_meanwindow.m
%
% Model/data observation operator:
%   mean over sample indices [72:108]
%
% Likelihood:
%   Exp1 correlated 6D block
%   Exp2 correlated 3D block
%
% Held out:
%   R4R3 Exp2 DR
%   R4R4 Exp2 DR and EC50
%   all Hill/Smax
%   R3R3 Exp3 external batch replication
%
% No BADS.
%
% 2026-09-21

clearvars
clc

fprintf('\n============================================================\n');
fprintf('FINAL BATCH-AWARE VBMC\n');
fprintf('MEAN-WINDOW OBSERVATION [72:108]\n');
fprintf('============================================================\n\n');

rng(20260921,'twister');

%% ------------------------------------------------------------------------
% 1) Build configuration
% -------------------------------------------------------------------------

[cfg,z0,LB,UB,PLB,PUB] = build_final_batchaware_config();

fun = @(z) logPosterior_primary_batchaware_meanwindow(z,cfg);

fprintf('Sources:\n');
fprintf('  matched   : %s\n',cfg.source_matched);
fprintf('  reprofile : %s\n',cfg.source_reprofile);
fprintf('  core      : %s\n',cfg.source_core);
fprintf('  context   : %s\n',cfg.source_context);
fprintf('Observation window: [%d %d]\n',cfg.obsWindow(1),cfg.obsWindow(2));

fprintf('\nTarget covariance diagnostics:\n');
fprintf('  Exp1 6D: N=%d | cond(Sigma)=%.4g\n', ...
    cfg.target.exp1.N,cfg.target.exp1.cond);
fprintf('  Exp2 3D: N=%d | cond(Sigma)=%.4g\n', ...
    cfg.target.exp2.N,cfg.target.exp2.cond);

%% ------------------------------------------------------------------------
% 2) Preflight at the re-profiled seed
% -------------------------------------------------------------------------

fprintf('\nPreflight at seed...\n');
t0=tic;
[lp0,D0] = logPosterior_primary_batchaware_meanwindow(z0,cfg);
preflightTime=toc(t0);

fprintf('  log posterior(seed) = %.8g\n',lp0);
fprintf('  elapsed             = %.2f s\n',preflightTime);

if lp0 <= cfg.penaltyValue/10 || ~isfinite(lp0)
    error('Seed preflight failed. Do not launch VBMC.');
end
if isfield(D0,'error')
    error('Seed preflight error: %s',D0.error);
end

fprintf('  Mahalanobis^2 Exp1  = %.4f (6D)\n',D0.mahal_exp1);
fprintf('  Mahalanobis^2 Exp2  = %.4f (3D)\n',D0.mahal_exp2);

%% ------------------------------------------------------------------------
% 3) VBMC options
% -------------------------------------------------------------------------

options = vbmc('defaults');
% 11-dimensional fit with a strong, already-profiled seed.
% At ~8 s/evaluation in the smoke test, 500 evaluations are a substantial
% final run while remaining manageable.
options.MaxFunEvals = 500;
options.TolStableCount = 25;
options.Display = 'iter';

% No graphical updates during the expensive run
options.Plot = 'off';

% Force the same setting during warm-up
if ~isfield(options,'WarmupOptions') || isempty(options.WarmupOptions)
    options.WarmupOptions = struct();
end
options.WarmupOptions.Plot = 'off';


fprintf('\nVBMC settings:\n');
fprintf('  dimensions      = %d\n',numel(z0));
fprintf('  MaxFunEvals     = %d\n',options.MaxFunEvals);
fprintf('  TolStableCount  = %d\n',options.TolStableCount);
fprintf('  seed eval time  = %.2f s\n',preflightTime);
fprintf('  rough serial upper-scale estimate = %.1f min for %d evaluations\n', ...
    preflightTime*options.MaxFunEvals/60,options.MaxFunEvals);

%% ------------------------------------------------------------------------
% 4) Save launch state BEFORE the expensive run
% -------------------------------------------------------------------------

stamp0=datestr(now,'yyyymmdd_HHMMSS');
launchFile=['Data_pFdeR_final_batchaware_VBMC_LAUNCH_' stamp0 '.mat'];

save(launchFile,'cfg','z0','LB','UB','PLB','PUB','lp0','D0','options','-v7.3');
fprintf('\nLaunch state saved: %s\n',launchFile);

%% ------------------------------------------------------------------------
% 5) Run VBMC
% -------------------------------------------------------------------------

fprintf('\n============================================================\n');
fprintf('STARTING VBMC\n');
fprintf('============================================================\n\n');

tRun=tic;

[vp,elbo,exitflag,output] = vbmc(fun,z0,LB,UB,PLB,PUB,options);

runtimeSeconds=toc(tRun);

fprintf('\n============================================================\n');
fprintf('VBMC FINISHED\n');
fprintf('============================================================\n');
fprintf('Runtime  = %.2f min\n',runtimeSeconds/60);
fprintf('ELBO     = %.6f',elbo);
if isfield(output,'elbo_sd')
    fprintf(' +/- %.6f',output.elbo_sd);
end
fprintf('\n');
fprintf('Exitflag = %d\n',exitflag);

%% ------------------------------------------------------------------------
% 6) Posterior samples and physical-coordinate summaries
% -------------------------------------------------------------------------

Ns_post=20000;
fprintf('\nDrawing %d posterior samples...\n',Ns_post);

Zs=vbmc_rnd(vp,Ns_post);

% Be robust to orientation.
if size(Zs,2)~=numel(z0) && size(Zs,1)==numel(z0)
    Zs=Zs';
end
assert(size(Zs,2)==numel(z0),'Unexpected vbmc_rnd sample dimensions.');

Xs=local_decode_matrix(Zs);

theta_mean=mean(Xs,1);
theta_median=median(Xs,1);
theta_std=std(Xs,0,1);
theta_ci=prctile(Xs,[2.5 97.5],1);

Tposterior=table( ...
    string(cfg.param_names_physical(:)), ...
    theta_median(:), ...
    theta_mean(:), ...
    theta_std(:), ...
    theta_ci(1,:)', ...
    theta_ci(2,:)', ...
    cfg.physical_LB(:), ...
    cfg.physical_UB(:), ...
    'VariableNames',{'Parameter','Median','Mean','Std','CI2p5','CI97p5','HardLB','HardUB'});

fprintf('\nPosterior physical-parameter summary:\n');
disp(Tposterior);

% Posterior correlation matrix in physical coordinates.
Rphys=corrcoef(Xs);

%% ------------------------------------------------------------------------
% 7) Evaluate posterior median once
% -------------------------------------------------------------------------

zMedian=local_encode(theta_median);
[lpMedian,Dmedian]=logPosterior_primary_batchaware_meanwindow(zMedian,cfg);

fprintf('\nPosterior-median diagnostic:\n');
fprintf('  log posterior = %.8g\n',lpMedian);

if ~isfield(Dmedian,'error')
    fprintf('  Mahalanobis^2 Exp1 = %.4f (6D)\n',Dmedian.mahal_exp1);
    fprintf('  Mahalanobis^2 Exp2 = %.4f (3D)\n',Dmedian.mahal_exp2);

    s42=Dmedian.stats.R4R3_E2;
    s44=Dmedian.stats.R4R4_E2;

    fprintf('\nHeld-out values at posterior median:\n');
    fprintf('  R4R3 Exp2 DR   = %.8g\n',s42.DynamicRange);
    fprintf('  R4R4 Exp2 DR   = %.8g\n',s44.DynamicRange);
    fprintf('  OUT DR ratio   = %.8g\n',s44.DynamicRange/s42.DynamicRange);
    fprintf('  R4R4 Exp2 EC50 = %.8g\n',s44.EC50);
    fprintf('  OUT EC50 ratio = %.8g\n',s44.EC50/s42.EC50);
end

%% ------------------------------------------------------------------------
% 8) Boundary diagnostics
% -------------------------------------------------------------------------

rangePhys=cfg.physical_UB-cfg.physical_LB;
distLB=(theta_median-cfg.physical_LB)./rangePhys;
distUB=(cfg.physical_UB-theta_median)./rangePhys;

nearBoundary=(distLB<0.03) | (distUB<0.03);

Tboundary=table( ...
    string(cfg.param_names_physical(:)), ...
    theta_median(:), ...
    distLB(:), ...
    distUB(:), ...
    nearBoundary(:), ...
    'VariableNames',{'Parameter','PosteriorMedian','FractionFromLB','FractionFromUB','NearHardBoundary'});

fprintf('\nHard-boundary diagnostic (<3%% of hard range):\n');
disp(Tboundary);

%% ------------------------------------------------------------------------
% 9) Save
% -------------------------------------------------------------------------

stamp=datestr(now,'yyyymmdd_HHMMSS');
outFile=['Data_pFdeR_final_batchaware_VBMC_' stamp '.mat'];
csvPosterior=['final_batchaware_VBMC_posterior_' stamp '.csv'];
csvBoundary=['final_batchaware_VBMC_boundaries_' stamp '.csv'];
csvCorr=['final_batchaware_VBMC_corr_' stamp '.csv'];

final_vbmc=struct();
final_vbmc.vp=vp;
final_vbmc.elbo=elbo;
final_vbmc.exitflag=exitflag;
final_vbmc.output=output;
final_vbmc.runtime_seconds=runtimeSeconds;
final_vbmc.Ns_post=Ns_post;
final_vbmc.posterior_median=theta_median;
final_vbmc.posterior_mean=theta_mean;
final_vbmc.posterior_std=theta_std;
final_vbmc.posterior_CI95=theta_ci;
final_vbmc.logpost_seed=lp0;
final_vbmc.logpost_median=lpMedian;
final_vbmc.seed_diag=D0;
final_vbmc.median_diag=Dmedian;
final_vbmc.param_names=cfg.param_names_physical;
final_vbmc.observation_window=cfg.obsWindow;
final_vbmc.heldout=cfg.heldout;

save(outFile, ...
    'final_vbmc','cfg','z0','LB','UB','PLB','PUB', ...
    'Zs','Xs','Tposterior','Tboundary','Rphys','-v7.3');

writetable(Tposterior,csvPosterior);
writetable(Tboundary,csvBoundary);

Tcorr=array2table(Rphys, ...
    'VariableNames',matlab.lang.makeValidName(cfg.param_names_physical), ...
    'RowNames',cfg.param_names_physical);
writetable(Tcorr,csvCorr,'WriteRowNames',true);

fprintf('\nSaved:\n');
fprintf('  %s\n',outFile);
fprintf('  %s\n',csvPosterior);
fprintf('  %s\n',csvBoundary);
fprintf('  %s\n',csvCorr);

fprintf('\nNEXT: posterior predictive checks with qR4 uncertainty and all held-out observables.\n');
fprintf('DONE.\n');

%% ========================================================================
% LOCAL HELPERS
% ========================================================================

function X=local_decode_matrix(Z)
    X=nan(size(Z));
    X(:,1)=exp(Z(:,1));
    X(:,2)=exp(Z(:,2));
    X(:,3)=exp(Z(:,3));
    X(:,4)=exp(Z(:,4));
    X(:,5)=exp(Z(:,5));
    X(:,6)=exp(Z(:,6));
    X(:,7)=Z(:,7);
    X(:,8)=exp(Z(:,8));
    X(:,9)=exp(Z(:,9))-1;
    X(:,10)=exp(Z(:,10))-1;
    X(:,11)=exp(Z(:,11));
end

function z=local_encode(x)
    z=nan(size(x));
    z(1)=log(x(1));
    z(2)=log(x(2));
    z(3)=log(x(3));
    z(4)=log(x(4));
    z(5)=log(x(5));
    z(6)=log(x(6));
    z(7)=x(7);
    z(8)=log(x(8));
    z(9)=log1p(x(9));
    z(10)=log1p(x(10));
    z(11)=log(x(11));
end
