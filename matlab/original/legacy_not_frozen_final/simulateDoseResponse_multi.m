function [gfp_sim_global, gfp_sim_each] = simulateDoseResponse_multi(theta, p, g_all, aggMode)
% SIMULATEDOSERESPONSE_MULTI
% Simulate one dose-response curve per experiment and aggregate them.
%
% INPUTS
%   theta   : parameter vector
%   p       : parameter structure
%   g_all   : cell array of g structures, one per experiment
%   aggMode : 'median' or 'mean' (default = 'median')
%
% OUTPUTS
%   gfp_sim_global : [nInd x 1] aggregated simulated curve
%   gfp_sim_each   : [nInd x nExp] one simulated curve per experiment

if nargin < 4
    aggMode = 'median';
end

nExp = numel(g_all);
nInd = numel(g_all{1}.induction);

gfp_sim_each = nan(nInd, nExp);

parfor e = 1:nExp
    gfp_sim_each(:,e) = simulateDoseResponse_single(theta, p, g_all{e});
end

switch lower(aggMode)
    case 'median'
        gfp_sim_global = median(gfp_sim_each, 2, 'omitnan');
    case 'mean'
        gfp_sim_global = mean(gfp_sim_each, 2, 'omitnan');
    otherwise
        error('aggMode must be ''median'' or ''mean''.');
end

end