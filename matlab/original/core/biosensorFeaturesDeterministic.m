function stats = biosensorFeaturesDeterministic(inductions, expression, varargin)
% BIOSENSORFEATURESDETERMINISTIC
%
% Compute deterministic biosensor features from a single dose-response curve,
% aligned with biosensorStats4 semantics.
%
% INPUTS
%   inductions : [nInd x 1] or [1 x nInd]
%   expression : [nInd x 1] or [1 x nInd]
%
% OPTIONAL NAME-VALUE PAIRS
%   'AutoFluo'                  : autofluorescence baseline (default = 800)
%   'MaxFluo'                   : maximum fluorescence reference (default = 1e6)
%   'SensitivityThresholdFrac'  : usable-range threshold fraction of max sensitivity (default = 0.5)
%   'SwitchWidthThresholdLog10' : threshold for switch-like classification (default = 0.25)
%   'SwitchHillThreshold'       : fallback threshold for switch-like classification (default = 4.5)
%   'ForceBiosensorType'        : '', 'gradual', or 'switch_like' (default = '')
%
% OUTPUT
%   stats : struct with deterministic feature values
%
% COMMON FEATURES:
%   Leakiness
%   DynamicRange
%   DynamicRange_Relative
%   Leakiness_Relative
%   EC50
%   Hill_coefficient
%   TransitionWidth_log10
%
% GRADUAL-SPECIFIC FEATURES:
%   Sensitivity_max
%   Induction_max_sens          (kept for backward compatibility)
%   UsableRange_Low
%   UsableRange_High
%   UsableRange_Width
%   UsableRange_Width_log10
%   UsableOutput_Low
%   UsableOutput_High
%   UsableOutput_Width
%
% SWITCH-LIKE FEATURES:
%   ONOFF_Ratio
%   ONOFF_Ratio_log10

%% Parse inputs
p = inputParser;
addParameter(p, 'AutoFluo', 800, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MaxFluo', 1e6, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'SensitivityThresholdFrac', 0.5, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'SwitchWidthThresholdLog10', 0.25, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'SwitchHillThreshold', 4.5, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'ForceBiosensorType', '', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});

auto_fluo = p.Results.AutoFluo;
max_fluo = p.Results.MaxFluo;
alphaSens = p.Results.SensitivityThresholdFrac;
switchWidthThr = p.Results.SwitchWidthThresholdLog10;
switchHillThr = p.Results.SwitchHillThreshold;
forceType = char(p.Results.ForceBiosensorType);

%% Validate inputs
inductions = inductions(:);
expression = expression(:);

if numel(inductions) ~= numel(expression)
    error('Inductions and expression must have the same length.');
end

if any(~isfinite(expression)) || any(expression < 0)
    error('Expression contains invalid values.');
end

[inductionsSorted, idxSort] = sort(inductions);
expressionSorted = expression(idxSort);

if numel(unique(inductionsSorted)) < 3
    error('At least 3 induction points are recommended for deterministic feature extraction.');
end

max_range = max_fluo - auto_fluo;

%% Basic features
leakiness = expressionSorted(1);
dynamicRange = max(expressionSorted) - min(expressionSorted);
dynamicRangeRelative = 100 * dynamicRange / max_range;

if abs(dynamicRange) < eps
    leakinessRelative = NaN;
else
    leakinessRelative = 100 * (leakiness - auto_fluo) / dynamicRange;
end

%% Hill fit
xdata = inductionsSorted;
ydata = expressionSorted;

hill_fun = @(pp, x) pp(4) .* (pp(1) + (1 - pp(1)) .* (x.^pp(2)) ./ (pp(3).^pp(2) + x.^pp(2)));

p0 = [0.1, 2, median(xdata), max(ydata)];
lb = [0, 0, 0, 0];
ub = [1, Inf, Inf, Inf];

options = optimset('Display', 'off');

p_fit = lsqcurvefit(hill_fun, p0, xdata, ydata, lb, ub, options);

if any(~isfinite(p_fit))
    error('Hill fit returned non-finite parameters.');
end

xFine = linspace(min(xdata), max(xdata), 1000);
yFit = hill_fun(p_fit, xFine);

if any(~isfinite(yFit))
    error('Hill fit returned non-finite fitted curve.');
end

%% Hill parameters
b0 = p_fit(1);
n = p_fit(2);
k = p_fit(3);
KK = p_fit(4);

%% Analytic derivative
hill_derivative = @(x) KK .* (1 - b0) .* (n .* k.^n .* x.^(n-1)) ./ ((k.^n + x.^n).^2);
sensitivityFine = hill_derivative(xFine);

if any(~isfinite(sensitivityFine))
    error('Sensitivity curve contains non-finite values.');
end

[sensMax, idxMaxSens] = max(sensitivityFine);
inductionMaxSens = xFine(idxMaxSens);

%% EC50
yMin = min(yFit);
yMax = max(yFit);
yTarget = yMin + (yMax - yMin)/2;
[~, idxEC50] = min(abs(yFit - yTarget));
ec50 = xFine(idxEC50);

%% Transition width (10%% to 90%%)
y10 = yMin + 0.10 * (yMax - yMin);
y90 = yMin + 0.90 * (yMax - yMin);

[~, idx10] = min(abs(yFit - y10));
[~, idx90] = min(abs(yFit - y90));

x10 = max(xFine(idx10), eps);
x90 = max(xFine(idx90), eps);

if x90 >= x10
    transitionWidthLog10 = max(log10(x90) - log10(x10), 0);
else
    transitionWidthLog10 = NaN;
end

%% Usable range from sensitivity threshold
sensThresh = alphaSens * sensMax;
idxUsable = find(sensitivityFine >= sensThresh);

if isempty(idxUsable)
    usableLow = NaN;
    usableHigh = NaN;
    usableWidth = NaN;
    usableWidthLog10 = NaN;
    usableOutLow = NaN;
    usableOutHigh = NaN;
    usableOutWidth = NaN;
else
    usableLow = xFine(idxUsable(1));
    usableHigh = xFine(idxUsable(end));
    usableWidth = usableHigh - usableLow;

    if usableLow > 0 && usableHigh > 0 && usableHigh >= usableLow
        usableWidthLog10 = max(log10(usableHigh) - log10(usableLow), 0);
    else
        usableWidthLog10 = NaN;
    end

    usableOutLow = hill_fun(p_fit, usableLow);
    usableOutHigh = hill_fun(p_fit, usableHigh);
    usableOutWidth = usableOutHigh - usableOutLow;
end

%% ON/OFF ratio
yOff = min(yFit);
yOn = max(yFit);

if yOff > 0
    onoff = yOn / yOff;
    onoffLog10 = log10(onoff);
else
    onoff = NaN;
    onoffLog10 = NaN;
end

%% Classify biosensor type
if ~isempty(forceType)
    biosensorType = forceType;
else
    if isfinite(transitionWidthLog10)
        if transitionWidthLog10 < switchWidthThr
            biosensorType = 'switch_like';
        else
            biosensorType = 'gradual';
        end
    else
        if n >= switchHillThr
            biosensorType = 'switch_like';
        else
            biosensorType = 'gradual';
        end
    end
end

%% Output
stats = struct();

% Metadata
stats.BiosensorType = biosensorType;
stats.SwitchWidthThresholdLog10 = switchWidthThr;
stats.SwitchHillThreshold = switchHillThr;
stats.UsableRangeThresholdFrac = alphaSens;

% Common features
stats.Leakiness = leakiness;
stats.Leakiness_Relative = leakinessRelative;
stats.DynamicRange = dynamicRange;
stats.DynamicRange_Relative = dynamicRangeRelative;
stats.MaxRange = max_range;
stats.EC50 = ec50;
stats.Hill_coefficient = n;
stats.TransitionWidth_log10 = transitionWidthLog10;

% Gradual-specific
stats.Sensitivity_max = sensMax;
stats.Induction_max_sens = inductionMaxSens; % backward compatibility
stats.UsableRange_Low = usableLow;
stats.UsableRange_High = usableHigh;
stats.UsableRange_Width = usableWidth;
stats.UsableRange_Width_log10 = usableWidthLog10;
stats.UsableOutput_Low = usableOutLow;
stats.UsableOutput_High = usableOutHigh;
stats.UsableOutput_Width = usableOutWidth;

% Switch-specific
stats.ONOFF_Ratio = onoff;
stats.ONOFF_Ratio_log10 = onoffLog10;

% Fit / curves
stats.HillParams = p_fit;
stats.HillFit = struct();
stats.HillFit.basal_fraction = p_fit(1);
stats.HillFit.hill_coefficient = p_fit(2);
stats.HillFit.K = p_fit(3);
stats.HillFit.scale = p_fit(4);

stats.Inductions = inductionsSorted;
stats.Expression = expressionSorted;
stats.xFine = xFine;
stats.yFit = yFit;
stats.SensitivityFine = sensitivityFine;
end