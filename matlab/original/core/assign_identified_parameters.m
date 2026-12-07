function p = assign_identified_parameters(theta, p)
% ASSIGN_IDENTIFIED_PARAMETERS
%
% Map the inference vector into the R3R3 reference digital twin.
%
% Supported identifiable parameterizations:
%   theta = [etaTF, kG_R3, kdNar, beta]
%   theta = [etaTF, kG_R3, kdNar, beta, n_nar]
%
% The 5D form releases the naringenin cooperativity exponent so that the
% experimentally observed Hill coefficient can constrain the regulatory
% shape instead of fixing n_nar=2 a priori.

if ~isfield(p,'param_names') || isempty(p.param_names)
    error('p.param_names is missing or empty.');
end

theta = theta(:)';
if numel(theta) ~= numel(p.param_names)
    error('Length of theta (%d) must match number of p.param_names (%d).', ...
        numel(theta), numel(p.param_names));
end

for i = 1:numel(p.param_names)
    pname = p.param_names{i};
    if ~(ischar(pname) || isstring(pname))
        error('p.param_names{%d} must be a char or string.',i);
    end
    p.(char(pname)) = theta(i);
end

requiredInferred = {'etaTF','kG_R3','kdNar','beta'};
for i = 1:numel(requiredInferred)
    name = requiredInferred{i};
    if ~isfield(p,name)
        error('Required inferred parameter p.%s is missing after assignment.',name);
    end
end

if ~isfield(p,'kdfO_gauge')
    error('Fixed gauge p.kdfO_gauge is missing.');
end

requiredRBS = {'kappa0_R3','kappa0_TF','kappa0_OUT'};
for i = 1:numel(requiredRBS)
    name = requiredRBS{i};
    if ~isfield(p,name)
        error('Required inherited RBS parameter p.%s is missing.',name);
    end
end

if ~isfield(p,'omega_J23106')
    error('Inherited promoter parameter p.omega_J23106 is missing.');
end

positiveFields = {'etaTF','kG_R3','kdNar','kdfO_gauge', ...
                  'kappa0_R3','kappa0_TF','kappa0_OUT','omega_J23106'};
for i = 1:numel(positiveFields)
    name = positiveFields{i};
    value = p.(name);
    if ~isscalar(value) || ~isfinite(value) || value <= 0
        error('p.%s must be a positive finite scalar.',name);
    end
end

if ~isscalar(p.beta) || ~isfinite(p.beta) || p.beta <= 0 || p.beta >= 1
    error('p.beta must be a finite scalar in the interval (0,1).');
end

if isfield(p,'n_nar')
    if ~isscalar(p.n_nar) || ~isfinite(p.n_nar) || p.n_nar <= 0
        error('p.n_nar must be a positive finite scalar.');
    end
end
end
