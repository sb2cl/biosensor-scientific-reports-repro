%% make_NCE_F5_pLux_freeze_v1.m
% NCE Figure 5 draft from the frozen pLux analysis.
%
% PURPOSE
%   Freeze the empirical pLux narrative after P3k/P3l. This is NOT a new
%   model fit and NOT a new statistical gate. It visualizes:
%     (a) coupled copy-number perturbation of LuxR and GFP dosage;
%     (b) empirical realization of independent CN scaling;
%     (c-e) normalized HC-vs-LC dose-response geometry for clean core RBSs;
%     (f) EC10/EC50/EC90 HC/LC ratios.
%
% REQUIRED INPUTS
%   Latest MAT files from:
%     pLux_P2_features
%     pLux_P3k_empirical_copy_scaling_freeze
%     pLux_P3l_empirical_shape_collapse
%
% RUN
%   make_NCE_F5_pLux_freeze_v1
%
% OUTPUT
%   ./NCE_F5_pLux_freeze_v1/
%       NCE_F5_pLux_freeze_v1.svg
%       NCE_F5_pLux_freeze_v1.pdf
%       NCE_F5_pLux_freeze_v1.png
%       pLux_F5_frozen_summary_*.csv
%       Data_NCE_F5_pLux_freeze_v1_*.mat
%
% 2026-09-26

clearvars
clc
rng(20260926,'twister');

fprintf('\n============================================================\n');
fprintf('NCE F5 pLux FROZEN EMPIRICAL TRANSFER FIGURE\n');
fprintf('NO REFIT | NO NEW MECHANISM | P3k + P3l FREEZE\n');
fprintf('============================================================\n\n');

%% ------------------------------------------------------------------------
% SETTINGS
% -------------------------------------------------------------------------
outDir = fullfile(pwd,'NCE_F5_pLux_freeze_v1');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

nBootFig = 3000;
cleanNames = ["B0032","B0034","J61101"];
lowEdgeName = "J61100";
collapseName = "B0030";

cLow  = [0.0000 0.4470 0.7410];
cHigh = [0.8500 0.3250 0.0980];
cEdge = [0.45 0.45 0.45];
cRef  = [0.25 0.25 0.25];

%% ------------------------------------------------------------------------
% LOCATE AND LOAD FROZEN INPUTS
% -------------------------------------------------------------------------
p2File = local_find_latest('Data_pLux_P2_features_*.mat','pLux_P2_features');
p3kFile = local_find_latest('Data_pLux_P3k_empirical_copy_scaling_freeze_*.mat','pLux_P3k_empirical_copy_scaling_freeze');
p3lFile = local_find_latest('Data_pLux_P3l_empirical_shape_collapse_*.mat','pLux_P3l_empirical_shape_collapse');

S2 = load(p2File,'P2');
SK = load(p3kFile,'Tfreeze','CNlow','CNhigh_mean','CNhigh_sd');
SL = load(p3lFile,'Tshape');

assert(isfield(S2,'P2'),'P2 MAT does not contain P2.');
assert(isfield(SK,'Tfreeze'),'P3k MAT does not contain Tfreeze.');
assert(isfield(SL,'Tshape'),'P3l MAT does not contain Tshape.');

P2 = S2.P2;
Tfreeze = SK.Tfreeze;
Tshape = SL.Tshape;

assert(all(ismember(cleanNames,string(Tfreeze.RBS))),'Clean-core RBS missing from P3k table.');
assert(all(ismember(cleanNames,string(Tshape.RBS))),'Clean-core RBS missing from P3l table.');

fprintf('Using P2 source:\n  %s\n',p2File);
fprintf('Using P3k source:\n  %s\n',p3kFile);
fprintf('Using P3l source:\n  %s\n\n',p3lFile);

%% ------------------------------------------------------------------------
% BOOTSTRAP NORMALIZED CURVES FOR VISUAL UNCERTAINTY ONLY
% -------------------------------------------------------------------------
Curve = struct();
for i = 1:numel(cleanNames)
    rbs = cleanNames(i);
    rowK = find(string(Tfreeze.RBS)==rbs,1);
    assert(~isempty(rowK),'No P3k row for %s.',rbs);
    e = Tfreeze.Experiment(rowK);

    keyH = sprintf('Pair%d_High',e);
    keyL = sprintf('Pair%d_Low',e);
    assert(isfield(P2,keyH) && isfield(P2,keyL),'P2 pair missing for %s.',rbs);

    H = P2.(keyH);
    L = P2.(keyL);
    [dH,oH] = sort(H.Doses(:));
    [dL,oL] = sort(L.Doses(:));
    assert(numel(dH)==numel(dL) && all(abs(dH-dL)<1e-9),'Dose-grid mismatch for %s.',rbs);

    obsH = H.Observations(oH);
    obsL = L.Observations(oL);
    yH = cellfun(@(v)median(v(isfinite(v)),'omitnan'),obsH(:));
    yL = cellfun(@(v)median(v(isfinite(v)),'omitnan'),obsL(:));

    SH = local_normalized_shape(dH,yH);
    SLc = local_normalized_shape(dL,yL);
    assert(SH.Valid && SLc.Valid,'Invalid normalized point curve for %s.',rbs);

    bootH = nan(nBootFig,numel(dH));
    bootL = nan(nBootFig,numel(dL));
    for b = 1:nBootFig
        bh = local_normalized_shape(dH,local_resample_curve(obsH));
        bl = local_normalized_shape(dL,local_resample_curve(obsL));
        if bh.Valid
            bootH(b,:) = bh.Monotone(:)';
        end
        if bl.Valid
            bootL(b,:) = bl.Monotone(:)';
        end
    end

    key = matlab.lang.makeValidName(char(rbs));
    Curve.(key) = struct();
    Curve.(key).Experiment = e;
    Curve.(key).Doses = dH;
    Curve.(key).PointHigh = SH.Monotone;
    Curve.(key).PointLow = SLc.Monotone;
    Curve.(key).HighLo = local_col_quantile(bootH,2.5);
    Curve.(key).HighHi = local_col_quantile(bootH,97.5);
    Curve.(key).LowLo = local_col_quantile(bootL,2.5);
    Curve.(key).LowHi = local_col_quantile(bootL,97.5);
end

%% ------------------------------------------------------------------------
% FROZEN SUMMARY TABLE
% -------------------------------------------------------------------------
rows = cell(height(Tfreeze),16);
for i = 1:height(Tfreeze)
    e = Tfreeze.Experiment(i);
    j = find(Tshape.Experiment==e,1);
    assert(~isempty(j),'P3l row missing for experiment %d.',e);
    rows(i,:) = { ...
        e,string(Tfreeze.RBS(i)),string(Tfreeze.Role(i)), ...
        Tfreeze.ScaleRealMedian(i),Tfreeze.ScaleRealCI2p5(i),Tfreeze.ScaleRealCI97p5(i), ...
        string(Tfreeze.CNScalingClass(i)),Tfreeze.CompressionFactorMedian(i), ...
        string(Tshape.ShapeClass(j)),Tshape.CrossMonoDistMedian(j),Tshape.WithinMonoDistQ95(j), ...
        Tshape.EC10RatioMedian(j),Tshape.EC50RatioMedian(j),Tshape.EC90RatioMedian(j), ...
        Tshape.DeltaLog10WidthMedian(j),Tshape.Shape95Compatible(j)};
end

Tsummary = cell2table(rows,'VariableNames',{ ...
    'Experiment','RBS','Role', ...
    'CNScaleRealMedian','CNScaleRealCI2p5','CNScaleRealCI97p5','CNScalingClass','CompressionFactor', ...
    'ShapeClass','CrossMonoDistMedian','WithinMonoDistQ95', ...
    'EC10HighLow','EC50HighLow','EC90HighLow','DeltaLog10WidthHighLow','Shape95Compatible'});

%% ------------------------------------------------------------------------
% FIGURE
% -------------------------------------------------------------------------
fig = figure('Color','w','Units','centimeters','Position',[2 2 27 18]);
tl = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');

% -------------------------------------------------------------------------
% (a) Coupled perturbation schematic
% -------------------------------------------------------------------------
ax = nexttile(tl,1);
axis(ax,[0 1 0 1]);
axis(ax,'off');
hold(ax,'on');
text(ax,0.02,0.96,'a','FontWeight','bold','FontSize',12,'VerticalAlignment','top');
text(ax,0.10,0.94,'Coupled copy-number perturbation','FontWeight','bold','FontSize',10,'VerticalAlignment','top');

rectangle(ax,'Position',[0.10 0.60 0.31 0.13],'Curvature',0.04,'LineWidth',1.0);
text(ax,0.255,0.665,'J23106  \rightarrow  LuxR','HorizontalAlignment','center','FontSize',9);
rectangle(ax,'Position',[0.49 0.60 0.38 0.13],'Curvature',0.04,'LineWidth',1.0);
text(ax,0.68,0.665,'P_{lux}  \rightarrow  RBS_i  \rightarrow  GFP','HorizontalAlignment','center','FontSize',9,'Interpreter','tex');
plot(ax,[0.41 0.49],[0.665 0.665],'-','Color',cRef,'LineWidth',1.0);
text(ax,0.485,0.695,'same plasmid','HorizontalAlignment','center','FontSize',8);

text(ax,0.12,0.44,sprintf('Low copy:  N_L = %.3g',SK.CNlow),'FontSize',9);
text(ax,0.12,0.34,sprintf('High copy: N_H = %.2f \\pm %.3f',SK.CNhigh_mean,SK.CNhigh_sd),'FontSize',9,'Interpreter','tex');
plot(ax,[0.73 0.73],[0.32 0.50],'-','Color',cRef,'LineWidth',1.2);
plot(ax,[0.70 0.73 0.76],[0.47 0.50 0.47],'-','Color',cRef,'LineWidth',1.2);
text(ax,0.78,0.41,sprintf('N changes both\nLuxR and reporter dosage'),'FontSize',8.5,'HorizontalAlignment','left');
text(ax,0.10,0.14,'Independent coordinate: plasmid copy number','FontSize',8.5,'FontAngle','italic');

% -------------------------------------------------------------------------
% (b) Empirical realization of independent CN scaling
% -------------------------------------------------------------------------
ax = nexttile(tl,2);
hold(ax,'on');
text(ax,0.01,0.98,'b','Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');
plotNames = ["B0032","B0034","J61100","J61101"];
x = 1:numel(plotNames);
for i = 1:numel(plotNames)
    r = find(string(Tfreeze.RBS)==plotNames(i),1);
    med = Tfreeze.ScaleRealMedian(r);
    lo = Tfreeze.ScaleRealCI2p5(r);
    hi = Tfreeze.ScaleRealCI97p5(r);
    if plotNames(i)==lowEdgeName
        col = cEdge;
        mk = 's';
    else
        col = cRef;
        mk = 'o';
    end
    errorbar(ax,x(i),med,med-lo,hi-med,mk,'LineStyle','none','LineWidth',1.2,'MarkerSize',6, ...
        'Color',col,'MarkerFaceColor',col);
end
yline(ax,1,'--','CN-proportional','Color',[0.35 0.35 0.35],'LineWidth',1.0,'LabelHorizontalAlignment','left');
set(ax,'YScale','log','XTick',x,'XTickLabel',cellstr(plotNames));
ylabel(ax,'(DR_H/DR_L) / (N_H/N_L)');
title(ax,'Independent CN scaling realization','FontSize',10);
grid(ax,'on');
box(ax,'off');
ylim(ax,[0.12 1.6]);
text(ax,0.02,0.05,sprintf('%s collapse edge: %.2g',collapseName, ...
    Tfreeze.ScaleRealMedian(string(Tfreeze.RBS)==collapseName)), ...
    'Units','normalized','FontSize',7.5,'Color',cEdge);

% -------------------------------------------------------------------------
% (c-e) Clean-core normalized curve geometry
% -------------------------------------------------------------------------
for i = 1:numel(cleanNames)
    ax = nexttile(tl,2+i);
    hold(ax,'on');
    letters = ['c','d','e'];
    text(ax,0.01,0.98,letters(i),'Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');

    rbs = cleanNames(i);
    key = matlab.lang.makeValidName(char(rbs));
    Q = Curve.(key);
    d = Q.Doses(:);
    xp = local_log_x(d);

    local_band(ax,xp,Q.LowLo,Q.LowHi,cLow);
    local_band(ax,xp,Q.HighLo,Q.HighHi,cHigh);
    plot(ax,xp,Q.PointLow,'o-','Color',cLow,'MarkerFaceColor',cLow,'LineWidth',1.3,'MarkerSize',4,'DisplayName','Low copy');
    plot(ax,xp,Q.PointHigh,'s-','Color',cHigh,'MarkerFaceColor',cHigh,'LineWidth',1.3,'MarkerSize',4,'DisplayName','High copy');

    set(ax,'XScale','log');
    ylim(ax,[-0.04 1.05]);
    xlim(ax,[min(xp)*0.85 max(xp)*1.15]);
    grid(ax,'on');
    box(ax,'off');
    xlabel(ax,'AHL (nM)');
    ylabel(ax,'Normalized response');

    rowS = find(string(Tshape.RBS)==rbs,1);
    rowK = find(string(Tfreeze.RBS)==rbs,1);
    title(ax,sprintf('%s | %s',char(rbs),char(string(Tfreeze.CNScalingClass(rowK)))),'Interpreter','none','FontSize',9);
    text(ax,0.04,0.10,sprintf('shape d = %.3f\nwithin q95 = %.3f', ...
        Tshape.CrossMonoDistMedian(rowS),Tshape.WithinMonoDistQ95(rowS)), ...
        'Units','normalized','FontSize',7.5,'VerticalAlignment','bottom');

    local_zero_tick(ax,d,xp);
    if i==1
        legend(ax,'Location','southeast','Box','off');
    end
end

% -------------------------------------------------------------------------
% (f) Threshold-geometry summary
% -------------------------------------------------------------------------
ax = nexttile(tl,6);
hold(ax,'on');
text(ax,0.01,0.98,'f','Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');

offsets = [-0.20 0 0.20];
markers = {'^','o','v'};
labels = {'EC10','EC50','EC90'};
cols = {[0.25 0.25 0.25],[0.05 0.05 0.05],[0.55 0.55 0.55]};
for k = 1:3
    for i = 1:numel(cleanNames)
        r = find(string(Tshape.RBS)==cleanNames(i),1);
        if k==1
            med = Tshape.EC10RatioMedian(r); lo = Tshape.EC10RatioCI2p5(r); hi = Tshape.EC10RatioCI97p5(r);
        elseif k==2
            med = Tshape.EC50RatioMedian(r); lo = Tshape.EC50RatioCI2p5(r); hi = Tshape.EC50RatioCI97p5(r);
        else
            med = Tshape.EC90RatioMedian(r); lo = Tshape.EC90RatioCI2p5(r); hi = Tshape.EC90RatioCI97p5(r);
        end
        errorbar(ax,i+offsets(k),med,med-lo,hi-med,markers{k},'LineStyle','none','LineWidth',1.0, ...
            'MarkerSize',5,'Color',cols{k},'MarkerFaceColor',cols{k});
    end
end
yline(ax,1,'--','No threshold shift','Color',[0.35 0.35 0.35],'LineWidth',1.0,'LabelHorizontalAlignment','left');
set(ax,'XTick',1:numel(cleanNames),'XTickLabel',cellstr(cleanNames));
ylabel(ax,'High-copy / low-copy threshold');
title(ax,'Response geometry shifts despite near-EC50 conservation','FontSize',9);
grid(ax,'on');
box(ax,'off');
ylim(ax,[0.25 1.35]);

% Dummy handles for legend
hleg = gobjects(3,1);
for k = 1:3
    hleg(k) = plot(ax,nan,nan,markers{k},'LineStyle','none','Color',cols{k},'MarkerFaceColor',cols{k},'MarkerSize',5);
end
legend(ax,hleg,labels,'Location','southwest','Box','off');

% Global title
sgtitle(tl,'pLux: copy-number scaling is architecture-dependent and does not preserve normalized response geometry','FontWeight','bold','FontSize',12);

%% ------------------------------------------------------------------------
% EXPORT
% -------------------------------------------------------------------------
stamp = datestr(now,'yyyymmdd_HHMMSS');
svgFile = fullfile(outDir,'NCE_F5_pLux_freeze_v1.svg');
pdfFile = fullfile(outDir,'NCE_F5_pLux_freeze_v1.pdf');
pngFile = fullfile(outDir,'NCE_F5_pLux_freeze_v1.png');
csvFile = fullfile(outDir,sprintf('pLux_F5_frozen_summary_%s.csv',stamp));
matFile = fullfile(outDir,sprintf('Data_NCE_F5_pLux_freeze_v1_%s.mat',stamp));

writetable(Tsummary,csvFile);
save(matFile,'Tsummary','Curve','Tfreeze','Tshape','p2File','p3kFile','p3lFile','nBootFig','-v7.3');

try
    exportgraphics(fig,svgFile,'ContentType','vector');
catch ME
    warning('F5:SVGExport','SVG export failed: %s',ME.message);
end
try
    exportgraphics(fig,pdfFile,'ContentType','vector');
catch ME
    warning('F5:PDFExport','PDF export failed: %s',ME.message);
end
try
    exportgraphics(fig,pngFile,'Resolution',300);
catch ME
    warning('F5:PNGExport','PNG export failed: %s',ME.message);
end

fprintf('\nFrozen pLux F5 summary:\n');
for i = 1:height(Tsummary)
    fprintf('  %-8s | CN %-24s | shape %-31s | scale %.4g [%.4g, %.4g]\n', ...
        char(string(Tsummary.RBS(i))),char(string(Tsummary.CNScalingClass(i))),char(string(Tsummary.ShapeClass(i))), ...
        Tsummary.CNScaleRealMedian(i),Tsummary.CNScaleRealCI2p5(i),Tsummary.CNScaleRealCI97p5(i));
end
fprintf('\nSaved figure outputs to:\n  %s\n',outDir);
fprintf('DONE. pLux analysis remains frozen; this script performs no refit.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================
function file = local_find_latest(pattern,preferredDirName)
    roots = {pwd,fileparts(pwd)};
    hits = [];
    for r = 1:numel(roots)
        preferred = fullfile(roots{r},preferredDirName);
        if exist(preferred,'dir')
            d = dir(fullfile(preferred,pattern));
            if ~isempty(d)
                hits = [hits; d(:)]; %#ok<AGROW>
            end
        end
    end
    if isempty(hits)
        for r = 1:numel(roots)
            d = dir(fullfile(roots{r},'**',pattern));
            if ~isempty(d)
                hits = [hits; d(:)]; %#ok<AGROW>
            end
        end
    end
    assert(~isempty(hits),'Could not find %s under pwd or parent.',pattern);
    [~,idx] = max([hits.datenum]);
    file = fullfile(hits(idx).folder,hits(idx).name);
end

function y = local_resample_curve(obs)
    nDose = numel(obs);
    y = nan(nDose,1);
    for j = 1:nDose
        v = obs{j};
        v = v(isfinite(v));
        if isempty(v)
            continue;
        end
        ii = randi(numel(v),numel(v),1);
        y(j) = median(v(ii),'omitnan');
    end
end

function S = local_normalized_shape(doses,y)
    doses = doses(:);
    y = y(:);
    [doses,ord] = sort(doses);
    y = y(ord);
    i0 = find(abs(doses)<=1e-12,1);
    if isempty(i0) || any(~isfinite(y))
        S = local_invalid_shape(size(y));
        return;
    end
    basal = y(i0);
    exc = max(y)-basal;
    if ~isfinite(exc) || exc<=0
        S = local_invalid_shape(size(y));
        return;
    end
    zRaw = (y-basal)./exc;
    zMono = cummax(zRaw);
    zMono = min(max(zMono,0),1);
    S = struct('Valid',true,'Raw',zRaw,'Monotone',zMono);
end

function S = local_invalid_shape(sz)
    S = struct('Valid',false,'Raw',nan(sz),'Monotone',nan(sz));
end

function q = local_col_quantile(X,p)
    q = nan(1,size(X,2));
    for j = 1:size(X,2)
        v = X(:,j);
        v = v(isfinite(v));
        q(j) = local_q(v,p);
    end
    q = q(:);
end

function q = local_q(x,p)
    x = x(isfinite(x));
    if isempty(x)
        q = NaN;
        return;
    end
    x = sort(x(:));
    if numel(x)==1
        q = x;
        return;
    end
    pos = 1 + (numel(x)-1)*(p/100);
    lo = floor(pos);
    hi = ceil(pos);
    if lo==hi
        q = x(lo);
    else
        q = x(lo) + (pos-lo)*(x(hi)-x(lo));
    end
end

function xp = local_log_x(d)
    xp = d(:);
    pos = xp(xp>0 & isfinite(xp));
    assert(~isempty(pos),'Dose grid contains no positive doses.');
    x0 = min(pos)/3;
    xp(xp<=0) = x0;
end

function local_zero_tick(ax,d,xp)
    pos = d(d>0 & isfinite(d));
    if isempty(pos)
        return;
    end
    x0 = min(pos)/3;
    baseTicks = get(ax,'XTick');
    ticks = unique([x0 baseTicks]);
    labels = strings(size(ticks));
    for i = 1:numel(ticks)
        if abs(ticks(i)-x0) <= max(eps(x0)*10,1e-12)
            labels(i) = "0";
        else
            labels(i) = string(sprintf('%.3g',ticks(i)));
        end
    end
    set(ax,'XTick',ticks,'XTickLabel',cellstr(labels));
    xlim(ax,[min(xp)*0.85 max(xp)*1.15]);
end

function local_band(ax,x,lo,hi,col)
    good = isfinite(x) & isfinite(lo) & isfinite(hi);
    if nnz(good)<2
        return;
    end
    xx = x(good);
    yy1 = lo(good);
    yy2 = hi(good);
    patch(ax,[xx(:);flipud(xx(:))],[yy1(:);flipud(yy2(:))],col, ...
        'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
end
