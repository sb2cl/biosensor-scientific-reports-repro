function biosensorStats = biosensorStats4(inductions, expressionSamples, varargin)
% BIOSENSORSTATS4
%
% Feature extraction with automatic regime classification:
%   - gradual biosensors
%   - switch-like biosensors
%
% COMMON FEATURES:
%   Leakiness
%   DynamicRange
%   EC50
%   Hill_coefficient
%   TransitionWidth_log10
%
% GRADUAL-SPECIFIC FEATURES:
%   Sensitivity_max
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

%% ---------------------- Parse inputs ----------------------
p = inputParser;
addParameter(p, 'Nboot', 1000, @(x) isnumeric(x) && isscalar(x) && x > 10);
addParameter(p, 'AutoFluo', 800, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MaxFluo', 1e6, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MakePlots', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'UseMedianSummary', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'SmoothFrac', 0.03, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'SensitivityThresholdFrac', 0.5, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'SwitchWidthThresholdLog10', 0.25, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'SwitchHillThreshold', 4.5, ...
    @(x) isnumeric(x) && isscalar(x) && x > 0);
parse(p, varargin{:});

Nboot = p.Results.Nboot;
auto_fluo = p.Results.AutoFluo;
max_fluo = p.Results.MaxFluo;
makePlots = logical(p.Results.MakePlots);
useMedianSummary = logical(p.Results.UseMedianSummary);
smoothFrac = p.Results.SmoothFrac;
alphaSens = p.Results.SensitivityThresholdFrac;
switchWidthThr = p.Results.SwitchWidthThresholdLog10;
switchHillThr = p.Results.SwitchHillThreshold;

%% ---------------------- Validate inputs ----------------------
inductions = inductions(:);
nInd = numel(inductions);

dims = size(expressionSamples);
if dims(1) ~= nInd
    error('The first dimension of expressionSamples must match length(inductions).');
end

if ndims(expressionSamples) == 2
    expressionSamples = reshape(expressionSamples, size(expressionSamples,1), size(expressionSamples,2), 1);
elseif ndims(expressionSamples) ~= 3
    error('expressionSamples must be [nInd x nRep] or [nInd x nRep x nExp].');
end

[inductionsSorted, idxSort] = sort(inductions);
expressionSamples = expressionSamples(idxSort, :, :);

nRep = size(expressionSamples, 2);
nExp = size(expressionSamples, 3);
max_range = max_fluo - auto_fluo;

%% ---------------------- Pool observations ----------------------
pooledObs = cell(nInd, 1);

for i = 1:nInd
    yi = squeeze(expressionSamples(i,:,:));
    yi = yi(:);
    yi = yi(~isnan(yi));
    yi = yi(isfinite(yi));
    yi = yi(yi >= 0);

    if isempty(yi)
        error('Induction index %d has no valid observations.', i);
    end

    pooledObs{i} = yi;
end

%% ---------------------- Central tendency ----------------------
expressionCenter = zeros(nInd,1);
expressionStd = zeros(nInd,1);
expressionCI95 = zeros(nInd,2);

for i = 1:nInd
    yi = pooledObs{i};

    if useMedianSummary
        expressionCenter(i) = median(yi);
    else
        expressionCenter(i) = mean(yi);
    end

    expressionStd(i) = std(yi, 0, 1);

    if numel(yi) > 1
        expressionCI95(i,:) = prctile(yi, [2.5 97.5]);
    else
        expressionCI95(i,:) = [yi yi];
    end
end

%% ---------------------- Bootstrap containers ----------------------
bootLeakiness = nan(Nboot,1);
bootDynamicRange = nan(Nboot,1);
bootDynamicRangeRel = nan(Nboot,1);
bootLeakinessRel = nan(Nboot,1);
bootEC50 = nan(Nboot,1);
bootHillCoeff = nan(Nboot,1);
bootTransitionWidthLog10 = nan(Nboot,1);

bootSensMax = nan(Nboot,1);
bootUsableLow = nan(Nboot,1);
bootUsableHigh = nan(Nboot,1);
bootUsableWidth = nan(Nboot,1);
bootUsableWidthLog10 = nan(Nboot,1);
bootUsableOutLow = nan(Nboot,1);
bootUsableOutHigh = nan(Nboot,1);
bootUsableOutWidth = nan(Nboot,1);

bootONOFF = nan(Nboot,1);
bootONOFFlog10 = nan(Nboot,1);

bootHillParams = nan(Nboot,4);

xFineCommon = linspace(min(inductionsSorted), max(inductionsSorted), 1000);
bootYfit = nan(Nboot, numel(xFineCommon));
bootSensitivityFine = nan(Nboot, numel(xFineCommon));

hill_fun = @(pp, x) pp(4) .* (pp(1) + (1 - pp(1)) .* (x.^pp(2)) ./ (pp(3).^pp(2) + x.^pp(2)));
options = optimset('Display','off');

%% ---------------------- Bootstrap loop ----------------------
for b = 1:Nboot

    yBoot = zeros(nInd,1);

    for i = 1:nInd
        yi = pooledObs{i};

        idx = randi(numel(yi), [numel(yi), 1]);
        yResampled = yi(idx);

        sigma = std(yi);
        if sigma > 0 && isfinite(sigma)
            yResampled = yResampled + smoothFrac * sigma * randn(size(yResampled));
        end

        yResampled = max(yResampled, 0);

        if useMedianSummary
            yBoot(i) = median(yResampled);
        else
            yBoot(i) = mean(yResampled);
        end
    end

    leakiness = yBoot(1);
    dynRange = max(yBoot) - min(yBoot);
    dynRangeRel = 100 * dynRange / max_range;

    if abs(dynRange) < eps
        leakinessRel = NaN;
    else
        leakinessRel = 100 * (leakiness - auto_fluo) / dynRange;
    end

    p0 = [0.1, 2, median(inductionsSorted), max(yBoot)];
    lb = [0, 0, 0, 0];
    ub = [1, Inf, Inf, Inf];

    try
        p_fit = lsqcurvefit(hill_fun, p0, inductionsSorted, yBoot, lb, ub, options);
        yfit = hill_fun(p_fit, xFineCommon);

        b0 = p_fit(1);
        n = p_fit(2);
        k = p_fit(3);
        KK = p_fit(4);

        hill_derivative = @(x) KK .* (1 - b0) .* (n .* k.^n .* x.^(n-1)) ./ ((k.^n + x.^n).^2);
        sensFine = hill_derivative(xFineCommon);

        % EC50
        yMin = min(yfit);
        yMax = max(yfit);
        yTarget = yMin + (yMax - yMin)/2;
        [~, idxEC50] = min(abs(yfit - yTarget));
        ec50 = xFineCommon(idxEC50);

        % Sensitivity max
        sensMax = max(sensFine);

        % Transition width (10% to 90%)
        y10 = yMin + 0.10 * (yMax - yMin);
        y90 = yMin + 0.90 * (yMax - yMin);

        [~, idx10] = min(abs(yfit - y10));
        [~, idx90] = min(abs(yfit - y90));

        x10 = max(xFineCommon(idx10), eps);
        x90 = max(xFineCommon(idx90), eps);

        if x90 >= x10
            transitionWidthLog10 = max(log10(x90) - log10(x10), 0);
        else
            transitionWidthLog10 = NaN;
        end

        % Usable range from sensitivity threshold
        sensThresh = alphaSens * sensMax;
        idxUsable = find(sensFine >= sensThresh);

        if isempty(idxUsable)
            usableLow = NaN;
            usableHigh = NaN;
            usableWidth = NaN;
            usableWidthLog10 = NaN;
            usableOutLow = NaN;
            usableOutHigh = NaN;
            usableOutWidth = NaN;
        else
            usableLow = xFineCommon(idxUsable(1));
            usableHigh = xFineCommon(idxUsable(end));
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

        % ON/OFF ratio
        yOff = min(yfit);
        yOn = max(yfit);

        if yOff > 0
            onoff = yOn / yOff;
            onoffLog10 = log10(onoff);
        else
            onoff = NaN;
            onoffLog10 = NaN;
        end

    catch
        continue
    end

    %% -------- permissive plausibility filters --------
    if any(~isfinite(p_fit)) || any(~isfinite(yfit))
        continue
    end

    if dynRange <= 0
        continue
    end

    if p_fit(2) <= 0 || ~isfinite(p_fit(2))
        continue
    end

    if p_fit(1) < 0 || p_fit(1) > 1 || ~isfinite(p_fit(1))
        continue
    end

    if ~isfinite(ec50)
        continue
    end

    %% -------- save common --------
    bootLeakiness(b) = leakiness;
    bootDynamicRange(b) = dynRange;
    bootDynamicRangeRel(b) = dynRangeRel;
    bootLeakinessRel(b) = leakinessRel;
    bootEC50(b) = ec50;
    bootHillCoeff(b) = p_fit(2);
    bootTransitionWidthLog10(b) = transitionWidthLog10;

    %% -------- save gradual-specific --------
    bootSensMax(b) = sensMax;
    bootUsableLow(b) = usableLow;
    bootUsableHigh(b) = usableHigh;
    bootUsableWidth(b) = usableWidth;
    bootUsableWidthLog10(b) = usableWidthLog10;
    bootUsableOutLow(b) = usableOutLow;
    bootUsableOutHigh(b) = usableOutHigh;
    bootUsableOutWidth(b) = usableOutWidth;

    %% -------- save switch-specific --------
    bootONOFF(b) = onoff;
    bootONOFFlog10(b) = onoffLog10;

    bootHillParams(b,:) = p_fit;
    bootYfit(b,:) = yfit;
    bootSensitivityFine(b,:) = sensFine;
end

%% ---------------------- Remove failed fits ----------------------
validCommon = ...
    isfinite(bootLeakiness) & ...
    isfinite(bootDynamicRange) & ...
    isfinite(bootEC50) & ...
    isfinite(bootHillCoeff);

bootLeakiness = bootLeakiness(validCommon);
bootDynamicRange = bootDynamicRange(validCommon);
bootDynamicRangeRel = bootDynamicRangeRel(validCommon);
bootLeakinessRel = bootLeakinessRel(validCommon);
bootEC50 = bootEC50(validCommon);
bootHillCoeff = bootHillCoeff(validCommon);
bootTransitionWidthLog10 = bootTransitionWidthLog10(validCommon);

bootSensMax = bootSensMax(validCommon);
bootUsableLow = bootUsableLow(validCommon);
bootUsableHigh = bootUsableHigh(validCommon);
bootUsableWidth = bootUsableWidth(validCommon);
bootUsableWidthLog10 = bootUsableWidthLog10(validCommon);
bootUsableOutLow = bootUsableOutLow(validCommon);
bootUsableOutHigh = bootUsableOutHigh(validCommon);
bootUsableOutWidth = bootUsableOutWidth(validCommon);

bootONOFF = bootONOFF(validCommon);
bootONOFFlog10 = bootONOFFlog10(validCommon);

bootHillParams = bootHillParams(validCommon,:);
bootYfit = bootYfit(validCommon,:);
bootSensitivityFine = bootSensitivityFine(validCommon,:);

if isempty(bootLeakiness)
    error('All bootstrap fits failed after filtering.');
end

%% ---------------------- Regime classification ----------------------
validTW = bootTransitionWidthLog10(isfinite(bootTransitionWidthLog10));

if numel(validTW) >= max(20, round(0.1 * numel(bootLeakiness)))
    transitionWidthMedian = median(validTW, 'omitnan');
    if transitionWidthMedian < switchWidthThr
        biosensorType = 'switch_like';
    else
        biosensorType = 'gradual';
    end
else
    hillCoeffMedian = median(bootHillCoeff, 'omitnan');
    if hillCoeffMedian >= switchHillThr
        biosensorType = 'switch_like';
    else
        biosensorType = 'gradual';
    end
    transitionWidthMedian = NaN;
end

%% ---------------------- Summaries ----------------------
summ = @(x) struct( ...
    'Median', median(x, 'omitnan'), ...
    'Mean', mean(x, 'omitnan'), ...
    'Std', std(x, 0, 'omitnan'), ...
    'CI95', prctile(x(isfinite(x)), [2.5 97.5]) );

biosensorStats = struct();

% Metadata
biosensorStats.BiosensorType = biosensorType;
biosensorStats.SwitchWidthThresholdLog10 = switchWidthThr;
biosensorStats.SwitchHillThreshold = switchHillThr;
biosensorStats.UsableRangeThresholdFrac = alphaSens;
biosensorStats.TransitionWidthMedianForClassification = transitionWidthMedian;

% Raw data summaries
biosensorStats.Inductions = inductionsSorted;
biosensorStats.ExpressionCentral = expressionCenter;
biosensorStats.ExpressionStd = expressionStd;
biosensorStats.ExpressionCI95 = expressionCI95;
biosensorStats.NExperiments = nExp;
biosensorStats.NReplicates = nRep;
biosensorStats.NObservationsPerInduction = cellfun(@numel, pooledObs);

% Common features
biosensorStats.Leakiness = summ(bootLeakiness);
biosensorStats.DynamicRange = summ(bootDynamicRange);
biosensorStats.DynamicRange_Relative = summ(bootDynamicRangeRel);
biosensorStats.Leakiness_Relative = summ(bootLeakinessRel);
biosensorStats.EC50 = summ(bootEC50);
biosensorStats.Hill_coefficient = summ(bootHillCoeff);
biosensorStats.TransitionWidth_log10 = summ(bootTransitionWidthLog10);

% Gradual-specific
biosensorStats.Sensitivity_max = summ(bootSensMax);
biosensorStats.UsableRange_Low = summ(bootUsableLow);
biosensorStats.UsableRange_High = summ(bootUsableHigh);
biosensorStats.UsableRange_Width = summ(bootUsableWidth);
biosensorStats.UsableRange_Width_log10 = summ(bootUsableWidthLog10);
biosensorStats.UsableOutput_Low = summ(bootUsableOutLow);
biosensorStats.UsableOutput_High = summ(bootUsableOutHigh);
biosensorStats.UsableOutput_Width = summ(bootUsableOutWidth);

% Switch-specific
biosensorStats.ONOFF_Ratio = summ(bootONOFF);
biosensorStats.ONOFF_Ratio_log10 = summ(bootONOFFlog10);

% Hill parameter uncertainty
biosensorStats.HillFit.basal_fraction = summ(bootHillParams(:,1));
biosensorStats.HillFit.hill_coefficient = summ(bootHillParams(:,2));
biosensorStats.HillFit.K = summ(bootHillParams(:,3));
biosensorStats.HillFit.scale = summ(bootHillParams(:,4));

% Curves
biosensorStats.HillFit.xFine = xFineCommon;
biosensorStats.HillFit.yFitMedian = median(bootYfit, 1, 'omitnan');
biosensorStats.HillFit.yFitCI95 = prctile(bootYfit, [2.5 97.5], 1);

biosensorStats.SensitivityCurve.xFine = xFineCommon;
biosensorStats.SensitivityCurve.Median = median(bootSensitivityFine, 1, 'omitnan');
biosensorStats.SensitivityCurve.CI95 = prctile(bootSensitivityFine, [2.5 97.5], 1);

% Bootstrap matrices
biosensorStats.Bootstrap.CommonFeatureMatrix = [ ...
    bootLeakiness, ...
    bootDynamicRange, ...
    bootEC50, ...
    bootHillCoeff, ...
    bootTransitionWidthLog10];

biosensorStats.Bootstrap.GradualFeatureMatrix = [ ...
    bootLeakiness, ...
    bootDynamicRange, ...
    bootEC50, ...
    bootSensMax, ...
    bootUsableWidthLog10, ...
    bootUsableOutWidth];

biosensorStats.Bootstrap.SwitchFeatureMatrix = [ ...
    bootLeakiness, ...
    bootDynamicRange, ...
    bootEC50, ...
    bootHillCoeff, ...
    bootTransitionWidthLog10, ...
    bootONOFFlog10];

biosensorStats.Bootstrap.Leakiness = bootLeakiness;
biosensorStats.Bootstrap.DynamicRange = bootDynamicRange;
biosensorStats.Bootstrap.EC50 = bootEC50;
biosensorStats.Bootstrap.Hill_coefficient = bootHillCoeff;
biosensorStats.Bootstrap.TransitionWidth_log10 = bootTransitionWidthLog10;

biosensorStats.Bootstrap.Sensitivity_max = bootSensMax;
biosensorStats.Bootstrap.UsableRange_Width_log10 = bootUsableWidthLog10;
biosensorStats.Bootstrap.UsableOutput_Width = bootUsableOutWidth;

biosensorStats.Bootstrap.ONOFF_Ratio = bootONOFF;
biosensorStats.Bootstrap.ONOFF_Ratio_log10 = bootONOFFlog10;

%% ---------------------- Plots ----------------------
if makePlots
    figure;

    % -------- Dose-response --------
    subplot(2,1,1);
    hold on;

    for i = 1:nInd
        yi = pooledObs{i};
        xi = inductionsSorted(i) * ones(size(yi));
        plot(xi, yi, 'o', 'MarkerSize', 4, 'Color', [0.7 0.7 0.7], ...
            'HandleVisibility', 'off');
    end

    errorbar(inductionsSorted, expressionCenter, ...
        expressionCenter - expressionCI95(:,1), ...
        expressionCI95(:,2) - expressionCenter, ...
        'ko', 'LineWidth', 1.2, 'MarkerFaceColor', 'k', ...
        'DisplayName', 'Observed summary');

    yCI = biosensorStats.HillFit.yFitCI95;
    fill([xFineCommon fliplr(xFineCommon)], ...
        [yCI(1,:) fliplr(yCI(2,:))], ...
        [0.8 0.8 1], 'EdgeColor', 'none', 'FaceAlpha', 0.45, ...
        'DisplayName', '95% uncertainty band');

    plot(xFineCommon, biosensorStats.HillFit.yFitMedian, 'r-', 'LineWidth', 2, ...
        'DisplayName', 'Median Hill fit');

    xline(biosensorStats.EC50.Median, 'k--', ...
        'DisplayName', sprintf('EC_{50} median = %.3g', biosensorStats.EC50.Median));

    xlabel('Induction');
    ylabel('Expression');
    title(sprintf('Dose-response (%s)', biosensorType));
    legend('Location', 'best');
    grid on;
    hold off;

    % -------- Secondary plot depends on biosensor type --------
    subplot(2,1,2);
    hold on;

    if strcmp(biosensorType, 'gradual')
        sCI = biosensorStats.SensitivityCurve.CI95;
        fill([xFineCommon fliplr(xFineCommon)], ...
            [sCI(1,:) fliplr(sCI(2,:))], ...
            [0.8 1 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.45, ...
            'DisplayName', '95% uncertainty band');

        plot(xFineCommon, biosensorStats.SensitivityCurve.Median, 'g-', 'LineWidth', 2, ...
            'DisplayName', 'Median sensitivity');

        thr = alphaSens * biosensorStats.Sensitivity_max.Median;
        yline(thr, 'k--', ...
            'DisplayName', sprintf('%.0f%% max sensitivity threshold', 100*alphaSens));

        title('Sensitivity + usable range');
        ylabel('Sensitivity');
    else
        plot(xFineCommon, biosensorStats.HillFit.yFitMedian, 'b-', 'LineWidth', 2, ...
            'DisplayName', 'Median Hill fit');

        yMed = biosensorStats.HillFit.yFitMedian;
        yMin = min(yMed);
        yMax = max(yMed);

        y10 = yMin + 0.10*(yMax-yMin);
        y90 = yMin + 0.90*(yMax-yMin);

        yline(y10, 'k--', 'DisplayName', '10% output');
        yline(y90, 'k-.', 'DisplayName', '90% output');

        title('Switch-like transition region');
        ylabel('Expression');
    end

    xlabel('Induction');
    legend('Location', 'best');
    grid on;
    hold off;
end

end