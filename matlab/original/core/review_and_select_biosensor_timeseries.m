function reviewOut = review_and_select_biosensor_timeseries(Data, setime, endtime, varargin)
% REVIEW_AND_SELECT_BIOSENSOR_TIMESERIES
%
% Version with adaptive per-induction window selection using candidate windows.
%
% Uses only strains 1 and 2.

p = inputParser;
addParameter(p, 'SignalField', 'MEFLcell', @(x) ischar(x) || isstring(x));
addParameter(p, 'PhiField', 'Phi', @(x) ischar(x) || isstring(x));
addParameter(p, 'SmoothWindow', 5, @(x) isnumeric(x) && isscalar(x) && x >= 3);
addParameter(p, 'MakeFigures', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'ShowTimecourses', true, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'UseAdaptiveWindow', true, @(x) islogical(x) || isnumeric(x));

% Local criteria
addParameter(p, 'MaxWindowCV', 0.45, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'MaxDeltaRel', 0.40, @(x) isnumeric(x) && isscalar(x) && x > 0);

% Global curve criteria
addParameter(p, 'MaxDoseDropFrac', 0.35, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'TailStartFrac', 0.60, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);

% Selection criteria
addParameter(p, 'MinMonotonicity', 0.75, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MaxMeanCV', 0.50, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MinRelativeRange', 0.15, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'MinValidIndFrac', 0.60, @(x) isnumeric(x) && isscalar(x));

addParameter(p, 'SelectionMetric', 'GFP', @(x) ischar(x) || isstring(x));

% Window score weights
addParameter(p, 'WeightCV', 1.0, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'WeightDrift', 0.8, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'WeightSignal', 0.25, @(x) isnumeric(x) && isscalar(x));

% Force window
addParameter(p, 'ForceWindow', false, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'ForcedWindow', [72 108], @(x) isnumeric(x) && numel(x) == 2);

parse(p, varargin{:});

signalField      = char(p.Results.SignalField);
phiField         = char(p.Results.PhiField);
smoothWindow     = p.Results.SmoothWindow;
makeFigures      = logical(p.Results.MakeFigures);
showTimecourses  = logical(p.Results.ShowTimecourses);
useAdaptiveWindow = logical(p.Results.UseAdaptiveWindow);

maxWindowCV      = p.Results.MaxWindowCV;
maxDeltaRel      = p.Results.MaxDeltaRel;

maxDoseDropFrac  = p.Results.MaxDoseDropFrac;
tailStartFrac    = p.Results.TailStartFrac;

minMonotonicity  = p.Results.MinMonotonicity;
maxMeanCV        = p.Results.MaxMeanCV;
minRelativeRange = p.Results.MinRelativeRange;
minValidIndFrac  = p.Results.MinValidIndFrac;

selectionMetric  = lower(string(p.Results.SelectionMetric));

wCV     = p.Results.WeightCV;
wDrift  = p.Results.WeightDrift;
wSignal = p.Results.WeightSignal;

forceWindow = logical(p.Results.ForceWindow);
forcedWindow = round(p.Results.ForcedWindow(:)');

if iscell(Data)
    nExperiments = numel(Data);
    getExp = @(k) Data{k};
else
    nExperiments = numel(Data);
    getExp = @(k) Data(k);
end

reviewOut = struct();
outCount = 0;

for e = 1:nExperiments
    evol = getExp(e);

    if ~isfield(evol, 'medios') || ~isfield(evol.medios, 'strains')
        continue
    end

    strainIdxToUse = intersect([1 2], 1:numel(evol.medios.strains));

    for s = strainIdxToUse
        strain = evol.medios.strains(s);
        strainId = char(strain.Id);

        if ~isfield(strain, 'data') || isempty(strain.data)
            continue
        end

        nInd = numel(strain.data);

        inductions = nan(nInd,1);

        tStart_vec = nan(nInd,1);
        tEnd_vec   = nan(nInd,1);
        isValidWindow = false(nInd,1);
        bestScore_vec = nan(nInd,1);

        gfp_mean = nan(nInd,1);
        gfp_std  = nan(nInd,1);

        phi_mean = nan(nInd,1);
        phi_std  = nan(nInd,1);
        phi_p95  = nan(nInd,1);

        timecourseSummary = cell(nInd,1);

        for j = 1:nInd
            if isfield(strain.data(j), 'Inducc')
                inductions(j) = str2double(strtrim(char(strain.data(j).Inducc)));
            else
                inductions(j) = j;
            end

            if ~isfield(strain.data(j), signalField)
                continue
            end

            Yg = strain.data(j).(signalField);
            if isempty(Yg)
                continue
            end

            if isfield(evol, 'time_OD') && numel(evol.time_OD) >= size(Yg,1)
                t = evol.time_OD(1:size(Yg,1));
            else
                t = (1:size(Yg,1))';
            end
            t = t(:);

            yMean = mean(Yg, 2, 'omitnan');

            % -------- adaptive window selection --------
            if forceWindow
                tStart = max(1, min(forcedWindow(1), size(Yg,1)));
                tEnd   = max(tStart, min(forcedWindow(2), size(Yg,1)));

                [slopeW, cvW, deltaRelW, scoreW, isValid] = ...
                    local_window_metrics(yMean, Yg, tStart, tEnd, ...
                    maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal);
            elseif useAdaptiveWindow
                [tStart, tEnd, isValid, slopeW, cvW, deltaRelW, scoreW] = ...
                    local_best_window(yMean, Yg, maxWindowCV, maxDeltaRel, ...
                    wCV, wDrift, wSignal);
            else
                tStart = max(1, min(setime, size(Yg,1)));
                tEnd   = max(tStart, min(endtime, size(Yg,1)));

                [slopeW, cvW, deltaRelW, scoreW, isValid] = ...
                    local_window_metrics(yMean, Yg, tStart, tEnd, ...
                    maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal);
            end

            tStart_vec(j) = tStart;
            tEnd_vec(j)   = tEnd;
            isValidWindow(j) = isValid;
            bestScore_vec(j) = scoreW;

            % -------- GFP summary --------
            Ygw = Yg(tStart:tEnd, :);
            vg = Ygw(:);
            vg = vg(isfinite(vg) & vg >= 0);

            if ~isempty(vg)
                gfp_mean(j) = mean(vg);
                gfp_std(j)  = std(vg);
            end

            % -------- Phi summary --------
            if isfield(strain.data(j), phiField)
                Yp = strain.data(j).(phiField);

                if ~isempty(Yp)
                    % window mean/std
                    Ypw = Yp(tStart:tEnd, :);
                    vpw = Ypw(:);
                    vpw = vpw(isfinite(vpw));

                    if ~isempty(vpw)
                        phi_mean(j) = mean(vpw);
                        phi_std(j)  = std(vpw);
                    end

                    % global p95 on full smoothed trace
                    nRep = size(Yp,2);
                    p95_rep = nan(nRep,1);

                    for r = 1:nRep
                        yr = Yp(:,r);
                        yr = yr(:);
                        yr = yr(isfinite(yr));
                        if isempty(yr)
                            continue
                        end

                        yr_s = smoothdata(yr, 'movmean', smoothWindow);
                        yr_s = yr_s(isfinite(yr_s));
                        if isempty(yr_s)
                            continue
                        end

                        p95_rep(r) = prctile(yr_s, 95);
                    end

                    p95_rep = p95_rep(isfinite(p95_rep));
                    if ~isempty(p95_rep)
                        phi_p95(j) = median(p95_rep, 'omitnan');
                    end
                end
            end

            timecourseSummary{j} = struct( ...
                't', t, ...
                'yMean', yMean, ...
                'tStart', tStart, ...
                'tEnd', tEnd, ...
                'slopeWindow', slopeW, ...
                'cvWindow', cvW, ...
                'deltaRelWindow', deltaRelW, ...
                'scoreWindow', scoreW, ...
                'isValidWindow', isValid);
        end

        % -------- sort by induction --------
        [inductions, idx] = sort(inductions);
        tStart_vec = tStart_vec(idx);
        tEnd_vec   = tEnd_vec(idx);
        isValidWindow = isValidWindow(idx);
        bestScore_vec = bestScore_vec(idx);

        gfp_mean = gfp_mean(idx);
        gfp_std  = gfp_std(idx);

        phi_mean = phi_mean(idx);
        phi_std  = phi_std(idx);
        phi_p95  = phi_p95(idx);

        timecourseSummary = timecourseSummary(idx);

        % -------- global consistency --------
        isDoseConsistent_GFP = local_dose_consistency(gfp_mean, inductions, maxDoseDropFrac, tailStartFrac);
        isDoseConsistent_Phi_window = local_dose_consistency(phi_mean, inductions, maxDoseDropFrac, tailStartFrac);
        isDoseConsistent_Phi_p95 = local_dose_consistency(phi_p95, inductions, maxDoseDropFrac, tailStartFrac);

        isUsable_GFP = isValidWindow & isDoseConsistent_GFP;
        isUsable_Phi_window = isValidWindow & isDoseConsistent_Phi_window;
        isUsable_Phi_p95 = isValidWindow & isDoseConsistent_Phi_p95;

        % -------- summaries --------
        summary = struct();
        summary.GFP = local_curve_quality(gfp_mean(isUsable_GFP), gfp_std(isUsable_GFP));
        summary.Phi_window = local_curve_quality(phi_mean(isUsable_Phi_window), phi_std(isUsable_Phi_window));
        summary.Phi_p95 = local_curve_quality(phi_p95(isUsable_Phi_p95), phi_std(isUsable_Phi_p95));

        summary.ValidInductionFraction = mean(isValidWindow, 'omitnan');
        summary.UsableFraction.GFP = mean(isUsable_GFP, 'omitnan');
        summary.UsableFraction.Phi_window = mean(isUsable_Phi_window, 'omitnan');
        summary.UsableFraction.Phi_p95 = mean(isUsable_Phi_p95, 'omitnan');

        summary.Pass.GFP = local_pass(summary.GFP, summary.UsableFraction.GFP, ...
            minMonotonicity, maxMeanCV, minRelativeRange, minValidIndFrac);

        summary.Pass.Phi_window = local_pass(summary.Phi_window, summary.UsableFraction.Phi_window, ...
            minMonotonicity, maxMeanCV, minRelativeRange, minValidIndFrac);

        summary.Pass.Phi_p95 = local_pass(summary.Phi_p95, summary.UsableFraction.Phi_p95, ...
            minMonotonicity, maxMeanCV, minRelativeRange, minValidIndFrac);

        switch selectionMetric
            case "gfp"
                selected = summary.Pass.GFP;
            case "phi_window"
                selected = summary.Pass.Phi_window;
            case "phi_p95"
                selected = summary.Pass.Phi_p95;
            case "all"
                selected = summary.Pass.GFP && summary.Pass.Phi_window && summary.Pass.Phi_p95;
            otherwise
                error('SelectionMetric must be GFP, Phi_window, Phi_p95, or all.');
        end

        % -------- save --------
        outCount = outCount + 1;
        reviewOut(outCount).experiment = e;
        reviewOut(outCount).strainIndex = s;
        reviewOut(outCount).strainId = strainId;
        reviewOut(outCount).inductions = inductions;

        reviewOut(outCount).Window.tStart = tStart_vec;
        reviewOut(outCount).Window.tEnd   = tEnd_vec;
        reviewOut(outCount).Window.isValid = isValidWindow;
        reviewOut(outCount).Window.bestScore = bestScore_vec;

        reviewOut(outCount).DoseConsistency.GFP = isDoseConsistent_GFP;
        reviewOut(outCount).DoseConsistency.Phi_window = isDoseConsistent_Phi_window;
        reviewOut(outCount).DoseConsistency.Phi_p95 = isDoseConsistent_Phi_p95;

        reviewOut(outCount).Usable.GFP = isUsable_GFP;
        reviewOut(outCount).Usable.Phi_window = isUsable_Phi_window;
        reviewOut(outCount).Usable.Phi_p95 = isUsable_Phi_p95;

        reviewOut(outCount).GFP_window_mean = gfp_mean;
        reviewOut(outCount).GFP_window_std  = gfp_std;

        reviewOut(outCount).Phi_window_mean = phi_mean;
        reviewOut(outCount).Phi_window_std  = phi_std;
        reviewOut(outCount).Phi_global_p95_smooth = phi_p95;

        reviewOut(outCount).TimecourseSummary = timecourseSummary;
        reviewOut(outCount).Summary = summary;
        reviewOut(outCount).Selected = selected;

        % -------- figures --------
        if makeFigures
            figure('Color','w', ...
                'Name', sprintf('Review | Exp %d | Strain %d | %s', e, s, strainId), ...
                'Position', [80 80 1350 850]);

            tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

            % GFP
            nexttile; hold on
            errorbar(inductions, gfp_mean, gfp_std, 'o-', 'LineWidth', 1.7, ...
                'DisplayName', 'GFP window mean');
            badG = ~isUsable_GFP & isfinite(gfp_mean);
            plot(inductions(badG), gfp_mean(badG), 'rx', 'MarkerSize', 10, 'LineWidth', 1.8, ...
                'DisplayName', 'Rejected GFP points');
            xlabel('Induction');
            ylabel('GFP response');
            title('GFP summary by induction');
            grid on; box on
            legend('Location','best')

            % Phi
            nexttile; hold on
            errorbar(inductions, phi_mean, phi_std, 's-', 'LineWidth', 1.7, ...
                'DisplayName', 'Phi window mean');
            plot(inductions, phi_p95, 'd--', 'LineWidth', 1.7, ...
                'DisplayName', 'Phi global p95 smooth');
            badP = ~isUsable_Phi_p95 & isfinite(phi_p95);
            plot(inductions(badP), phi_p95(badP), 'rx', 'MarkerSize', 10, 'LineWidth', 1.8, ...
                'DisplayName', 'Rejected Phi p95 points');
            xlabel('Induction');
            ylabel('\Phi response');
            title('Phi summary by induction');
            grid on; box on
            legend('Location','best')

            % normalized
            nexttile; hold on
            plot(inductions, local_norm(gfp_mean), 'o-', 'LineWidth',1.7, ...
                'DisplayName','GFP window mean / max');
            plot(inductions, local_norm(phi_mean), 's-', 'LineWidth',1.7, ...
                'DisplayName','Phi window mean / max');
            plot(inductions, local_norm(phi_p95), 'd--', 'LineWidth',1.7, ...
                'DisplayName','Phi global p95 smooth / max');
            xlabel('Induction');
            ylabel('Normalized response');
            title('Normalized comparison');
            grid on; box on
            legend('Location','best')

            % noise
            nexttile; hold on
            cv_g = gfp_std ./ max(gfp_mean, eps);
            cv_p = phi_std ./ max(phi_mean, eps);
            plot(inductions, cv_g, 'o-', 'LineWidth',1.5, 'DisplayName','CV GFP');
            plot(inductions, cv_p, 's-', 'LineWidth',1.5, 'DisplayName','CV Phi');
            xlabel('Induction');
            ylabel('CV');
            title('Noise comparison');
            grid on; box on
            legend('Location','best')

            title(tl, sprintf('Review | Exp %d | Strain %d | %s | Selected = %d', ...
                e, s, strainId, selected), 'Interpreter','none');

            if showTimecourses
                nCols = min(3, nInd);
                nRows = ceil(nInd / nCols);

                figure('Color','w', ...
                    'Name', sprintf('Timecourse review | Exp %d | Strain %d | %s', e, s, strainId), ...
                    'Position', [100 80 1450 920]);

                tl2 = tiledlayout(nRows, nCols, 'TileSpacing','compact', 'Padding','compact');

                for j = 1:nInd
                    nexttile; hold on

                    Yg = strain.data(idx(j)).(signalField);
                    tc = timecourseSummary{j};
                    t = tc.t;

                    for r = 1:size(Yg,2)
                        plot(t, Yg(:,r), '-', 'Color', [0.82 0.82 0.82], 'LineWidth', 0.8);
                    end

                    plot(t, tc.yMean, 'k-', 'LineWidth', 1.8);

                    x1 = t(tc.tStart);
                    x2 = t(tc.tEnd);
                    yl = ylim;
                    patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], ...
                        'b', 'FaceAlpha', 0.08, 'EdgeColor', 'none');

                    if isUsable_GFP(j)
                        titleColor = [0.0 0.55 0.0];
                    elseif tc.isValidWindow
                        titleColor = [0.85 0.45 0.0];
                    else
                        titleColor = [0.8 0.1 0.1];
                    end

                    title(sprintf('Ind = %.3g | win=%d | dose=%d | CV=%.2f', ...
                        inductions(j), tc.isValidWindow, isDoseConsistent_GFP(j), tc.cvWindow), ...
                        'Color', titleColor);

                    xlabel('Time');
                    ylabel(signalField, 'Interpreter','none');
                    grid on; box on
                end

                title(tl2, sprintf('Timecourse review | Exp %d | Strain %d | %s', e, s, strainId), ...
                    'Interpreter','none');
            end
        end
    end
end
end

% ==================== helpers ====================

function [tStart, tEnd, isValid, slopeW, cvW, deltaRelW, bestScore] = ...
    local_best_window(yMean, Yraw, maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal)

nT = numel(yMean);

% Candidate windows as fractions of the experiment
candFrac = [
    0.40 0.60
    0.50 0.70
    0.60 0.80
    0.70 0.90
    0.80 1.00
    0.50 0.85
    0.60 0.95
    ];

bestScore = inf;
best = [];

for k = 1:size(candFrac,1)
    t1 = max(1, round(candFrac(k,1) * nT));
    t2 = min(nT, round(candFrac(k,2) * nT));

    if t2 <= t1 + 3
        continue
    end

    [slopeW, cvW, deltaRelW, scoreW, isValid] = ...
        local_window_metrics(yMean, Yraw, t1, t2, maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal);

    % Prefer valid windows, but still choose the best score overall
    if isValid
        scoreEff = scoreW - 1.0;   % bonus for valid window
    else
        scoreEff = scoreW;
    end

    if scoreEff < bestScore
        bestScore = scoreEff;
        best = struct('tStart', t1, 'tEnd', t2, 'isValid', isValid, ...
            'slopeW', slopeW, 'cvW', cvW, 'deltaRelW', deltaRelW, ...
            'scoreW', scoreW);
    end
end

if isempty(best)
    tStart = round(0.60*nT);
    tEnd = nT;
    [slopeW, cvW, deltaRelW, bestScore, isValid] = ...
        local_window_metrics(yMean, Yraw, tStart, tEnd, maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal);
else
    tStart = best.tStart;
    tEnd = best.tEnd;
    isValid = best.isValid;
    slopeW = best.slopeW;
    cvW = best.cvW;
    deltaRelW = best.deltaRelW;
    bestScore = best.scoreW;
end
end

function [slopeW, cvW, deltaRelW, scoreW, isValid] = ...
    local_window_metrics(yMean, Yraw, tStart, tEnd, maxWindowCV, maxDeltaRel, wCV, wDrift, wSignal)

tStart = max(1, min(tStart, size(Yraw,1)));
tEnd   = max(tStart, min(tEnd, size(Yraw,1)));

window = tStart:tEnd;
yW = Yraw(window,:);
yFlat = yW(:);
yFlat = yFlat(isfinite(yFlat));

mu = mean(yFlat, 'omitnan');
sigma = std(yFlat, 0, 'omitnan');
cvW = sigma / max(mu, eps);

p = polyfit(window(:), yMean(window), 1);
slopeW = p(1);

windowMean = mean(yMean(window), 'omitnan');
deltaAbsW = abs(yMean(tEnd) - yMean(tStart));
deltaRelW = deltaAbsW / max(windowMean, eps);

globalScale = max(yMean, [], 'omitnan');
signalNorm = windowMean / max(globalScale, eps);

% Hybrid stability rule
deltaAbsTol = 0.05 * globalScale;
slopeAbsTol = 0.0005 * globalScale;

isStable = cvW < maxWindowCV;
isPositive = mu > 0;
isNotTooDrifty = (deltaRelW < maxDeltaRel) || ...
    (deltaAbsW < deltaAbsTol) || ...
    (abs(slopeW) < slopeAbsTol);

isValid = isStable && isPositive && isNotTooDrifty;

% Score to choose best window
scoreW = wCV * cvW + wDrift * deltaRelW - wSignal * signalNorm;
end

function isConsistent = local_dose_consistency(y, inductions, maxDoseDropFrac, tailStartFrac)
y = y(:);
inductions = inductions(:);

isConsistent = true(size(y));
valid = isfinite(y) & isfinite(inductions);

if sum(valid) < 3
    isConsistent(:) = false;
    return
end

yv = y(valid);
indv = inductions(valid);

tailThreshold = min(indv) + tailStartFrac * (max(indv) - min(indv));
validIdx = find(valid);

for k = 2:numel(yv)
    prevY = yv(k-1);
    currY = yv(k);

    if prevY > 0
        dropFrac = (prevY - currY) / prevY;
    else
        dropFrac = 0;
    end

    if dropFrac > maxDoseDropFrac
        if indv(k) >= tailThreshold || indv(k-1) >= tailThreshold
            isConsistent(validIdx(k)) = false;
        end
    end
end
end

function q = local_curve_quality(y, ystd)
valid = isfinite(y);
yv = y(valid);

if isempty(yv) || numel(yv) < 3
    q.monotonicFrac = NaN;
    q.meanCV = NaN;
    q.relativeRange = NaN;
    q.nValid = numel(yv);
    return
end

dy = diff(yv);
q.monotonicFrac = mean(dy >= -1e-12);

if nargin < 2 || isempty(ystd)
    q.meanCV = NaN;
else
    ystdv = ystd(valid);
    q.meanCV = mean(ystdv ./ max(yv, eps), 'omitnan');
end

q.relativeRange = (max(yv) - min(yv)) / max(max(yv), eps);
q.nValid = numel(yv);
end

function yn = local_norm(y)
if all(~isfinite(y)) || max(y,[],'omitnan') <= 0
    yn = y;
else
    yn = y ./ max(y,[],'omitnan');
end
end

function pass = local_pass(q, usableFrac, minMonotonicity, maxMeanCV, minRelativeRange, minValidIndFrac)
pass = ...
    isfinite(q.monotonicFrac) && ...
    isfinite(q.meanCV) && ...
    isfinite(q.relativeRange) && ...
    (q.monotonicFrac >= minMonotonicity) && ...
    (q.meanCV <= maxMeanCV) && ...
    (q.relativeRange >= minRelativeRange) && ...
    (usableFrac >= minValidIndFrac);
end