%% make_NCE_F3_design_landscape_final_v1.m
% NCE Figure 3 final-data export.
%
% CENTRAL CLAIM
%   A reference-context genetic landscape separates TF-RBS threshold tuning
%   from reporter-RBS amplitude scaling, while the measured R3R4 construct
%   marks a boundary of quantitative transfer.
%
% REQUIRED INPUTS
%   Data_pFdeR_final_reference_design_landscape_*.mat
%   Data_pFdeR_final_batchaware_VBMC_*.mat
%   Data_pFdeR.mat
% OPTIONAL BUT PREFERRED
%   Data_pFdeR_final_batchaware_PPC_core_*.mat  (independent qR4 draws)
%   Data_R3R4_same_batch_collapse_*.mat         (frozen boundary summary)
%
% OUTPUTS
%   ./NCE_F3_design_landscape_final_v1/
%       NCE_F3_design_landscape_final_v1.svg
%       NCE_F3_design_landscape_final_v1.pdf
%       NCE_F3_design_landscape_final_v1.png
%       NCE_F3_panel_data_*.mat
%       NCE_F3_R3R4_boundary_*.csv
%       NCE_F3_export_manifest.txt
%
% NO FITTING. NO NEW LANDSCAPE CALCULATION.
% 2026-09-26

clearvars
clc
rng(20260926,'twister');

fprintf('\n============================================================\n');
fprintf('NCE F3 FINAL REFERENCE-CONTEXT DESIGN LANDSCAPE EXPORT\n');
fprintf('NO FITTING | NO NEW LANDSCAPE CALCULATION\n');
fprintf('============================================================\n\n');

%% Settings
outDir = fullfile(pwd,'NCE_F3_design_landscape_final_v1');
if ~exist(outDir,'dir'), mkdir(outDir); end

NbootBoundary = 5000;
NmapGamma = 5000;
displayLim = [0.01 2];

cR4R3 = [0.10 0.10 0.10];
cR3R3 = [0.00 0.45 0.70];
cR4R4 = [0.85 0.33 0.10];
cR3R4 = [0.45 0.45 0.45];
cBand = [0.55 0.55 0.55];

%% Locate frozen sources
landFile = local_find_latest('Data_pFdeR_final_reference_design_landscape_*.mat','');
postFile = local_find_latest('Data_pFdeR_final_batchaware_VBMC_*.mat','');
rawFile  = local_find_latest_exact('Data_pFdeR.mat');

L = load(landFile,'landscape','Tcorners');
P = load(postFile,'Xs','cfg');
assert(isfield(L,'landscape') && isfield(L,'Tcorners'),'Landscape MAT missing landscape/Tcorners.');
assert(isfield(P,'Xs') && isfield(P,'cfg'),'Posterior MAT missing Xs/cfg.');

landscape = L.landscape;
Tcorners = L.Tcorners;
Xs = P.Xs;
cfg = P.cfg;
qR4 = landscape.qR4_nominal;
obsWindow = landscape.observation_window;

fprintf('Landscape source:\n  %s\n',landFile);
fprintf('Posterior source:\n  %s\n',postFile);
fprintf('Raw FdeR source:\n  %s\n',rawFile);
fprintf('Observation window: [%d %d]\n',obsWindow(1),obsWindow(2));
fprintf('Anchored nominal domain: qR4=%.6g to 1\n',qR4);

%% Independent qR4 uncertainty: prefer frozen PPC qdraw
qdraw = [];
ppcFile = '';
try
    ppcFile = local_find_latest('Data_pFdeR_final_batchaware_PPC_core_*.mat','');
    Q = load(ppcFile,'qdraw','ppc');
    if isfield(Q,'qdraw')
        qdraw = Q.qdraw(:);
    elseif isfield(Q,'ppc') && isfield(Q.ppc,'qR4_independent_CI95')
        qdraw = [];
    end
catch
    ppcFile = '';
end

sameBatchFile = '';
TboundarySummary = table();
qCI_from_audit = [NaN NaN NaN];
try
    sameBatchFile = local_find_latest('Data_R3R4_same_batch_collapse_*.mat','R3R4_same_batch_collapse_audit');
    A = load(sameBatchFile,'T','qCI','primary');
    if isfield(A,'T'), TboundarySummary = A.T; end
    if isfield(A,'qCI'), qCI_from_audit = A.qCI; end
catch
    sameBatchFile = '';
end

if isempty(qdraw)
    if all(isfinite(qCI_from_audit))
        qCI = qCI_from_audit;
    else
        qdraw = local_positive_normal(0.0049,0.0008,100000) ./ local_positive_normal(0.1458,0.0186,100000);
        qCI = prctile(qdraw,[2.5 50 97.5]);
    end
else
    qdraw = qdraw(isfinite(qdraw) & qdraw>0);
    qCI = prctile(qdraw,[2.5 50 97.5]);
end
fprintf('Independent qR4: %.6g [%.6g, %.6g]\n',qCI(2),qCI(1),qCI(3));

%% Posterior TF-coordinate conversion band
assert(size(Xs,2)>=7,'Posterior does not contain gamma_TF in column 7.');
gamma = Xs(:,7);
gamma = gamma(isfinite(gamma));
if numel(gamma)>NmapGamma
    gamma = gamma(randperm(numel(gamma),NmapGamma));
end
qNomGrid = logspace(log10(qR4),0,140);
qEffDraw = nan(numel(gamma),numel(qNomGrid));
for i=1:numel(gamma)
    qEffDraw(i,:) = qR4 .* (qNomGrid./qR4).^gamma(i);
end
qEffMed = median(qEffDraw,1,'omitnan');
qEffLo = prctile(qEffDraw,2.5,1);
qEffHi = prctile(qEffDraw,97.5,1);
foldDraw = (1/qR4).^gamma;
foldQ = prctile(foldDraw,[2.5 50 97.5]);

%% R3R4 Exp3 boundary dose-response from raw observations
R = load(rawFile,'datos_Exp_select');
Data = R.datos_Exp_select;
if iscell(Data), evol3 = Data{3}; else, evol3 = Data(3); end
idx34 = local_find_strain(evol3,'r3r4');
[dose34,obs34] = local_extract_window_reps(evol3.medios.strains(idx34),obsWindow);
TboundaryDose = local_boot_delta_table(dose34,obs34,NbootBoundary);

% Frozen same-batch primary ratios, if available.
primaryRangeRatio = NaN;
primaryRangeLo = NaN;
primaryRangeHi = NaN;
primaryPosRatio = NaN;
if ~isempty(TboundarySummary)
    ip = find(TboundarySummary.StartIndex==obsWindow(1) & TboundarySummary.EndIndex==obsWindow(2),1);
    if ~isempty(ip)
        primaryRangeRatio = TboundarySummary.RangeRatioMedian(ip);
        primaryRangeLo = TboundarySummary.RangeRatioCI2p5(ip);
        primaryRangeHi = TboundarySummary.RangeRatioCI97p5(ip);
        primaryPosRatio = TboundarySummary.PositiveExcursionRatioMedian(ip);
    end
end

%% Figure
fig = figure('Color','w','Units','centimeters','Position',[1 1 28 18]);
tl = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');

% a | design plane / historical trajectories
ax = nexttile(tl,1);
hold(ax,'on');
set(ax,'XScale','log','YScale','log','Color',[0.94 0.94 0.94]);
axis(ax,[displayLim displayLim]);
rectangle(ax,'Position',[qR4 qR4 1-qR4 1-qR4],'FaceColor','w','EdgeColor',[0.35 0.35 0.35],'LineWidth',1.0);
plot(ax,[qR4 1],[1 1],'-','Color',[0.55 0.55 0.55],'LineWidth',1.0);
plot(ax,[qR4 qR4],[qR4 1],'-','Color',[0.55 0.55 0.55],'LineWidth',1.0);
quiver(ax,qR4,1,1-qR4,0,0,'Color',cR3R3,'LineWidth',1.4,'MaxHeadSize',0.25);
quiver(ax,qR4,1,0,qR4-1,0,'Color',cR4R4,'LineWidth',1.4,'MaxHeadSize',0.25);
scatter(ax,qR4,1,55,'o','filled','MarkerFaceColor',cR4R3,'MarkerEdgeColor','w');
scatter(ax,1,1,55,'o','filled','MarkerFaceColor',cR3R3,'MarkerEdgeColor','w');
scatter(ax,qR4,qR4,55,'o','filled','MarkerFaceColor',cR4R4,'MarkerEdgeColor','w');
scatter(ax,1,qR4,62,'d','MarkerFaceColor','none','MarkerEdgeColor',cR3R4,'LineWidth',1.4);
text(ax,qR4*1.08,1/1.08,'R4R3','FontSize',8,'VerticalAlignment','top');
text(ax,1/1.05,1/1.08,'R3R3','FontSize',8,'HorizontalAlignment','right','VerticalAlignment','top');
text(ax,qR4*1.08,qR4*1.15,'R4R4','FontSize',8);
text(ax,1/1.05,qR4*1.15,'R3R4','FontSize',8,'HorizontalAlignment','right','Color',cR3R4);
text(ax,0.012,1.55,'not evaluated','FontSize',7.5,'Color',[0.45 0.45 0.45]);
xlabel(ax,'TF RBS nominal coordinate');
ylabel(ax,'Reporter RBS coordinate');
title(ax,'a  Local genetic design domain','FontWeight','bold');
grid(ax,'on'); box(ax,'on');

% b-d surfaces
local_surface_panel(nexttile(tl,2),landscape.qTF_nom,landscape.qOUT,landscape.EC50Median, ...
    'b  Operational EC50','EC50 (\muM)',false,qR4,cR4R3,cR3R3,cR4R4,cR3R4);
local_surface_panel(nexttile(tl,3),landscape.qTF_nom,landscape.qOUT,log10(landscape.DRMedian), ...
    'c  Dynamic range','log_{10} DR (MEFL cell^{-1})',true,qR4,cR4R3,cR3R3,cR4R4,cR3R4);
local_surface_panel(nexttile(tl,4),landscape.qTF_nom,landscape.qOUT,log10(landscape.BasalMedian), ...
    'd  Circuit basal output','log_{10} basal (MEFL cell^{-1})',true,qR4,cR4R3,cR3R3,cR4R4,cR3R4);

% e | independent genetic uncertainty vs posterior transfer mapping
ax = nexttile(tl,5);
hold(ax,'on');
set(ax,'XScale','log','YScale','log');
local_band(ax,qNomGrid,qEffLo,qEffHi,[0.15 0.45 0.70],0.18);
plot(ax,qNomGrid,qEffMed,'-','Color',[0.05 0.30 0.55],'LineWidth',1.5);
patch(ax,[qCI(1) qCI(3) qCI(3) qCI(1)],[qR4/1.5 qR4/1.5 1.2 1.2],cBand, ...
    'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
plot(ax,[qR4 1],[qR4 1],'--','Color',[0.55 0.55 0.55],'LineWidth',1.0);
scatter(ax,qR4,qR4,45,'s','filled','MarkerFaceColor',cR4R3);
qR3effMed = qEffMed(end);
scatter(ax,1,qR3effMed,48,'o','filled','MarkerFaceColor',cR3R3);
xlim(ax,[qR4/1.35 1.15]);
ylim(ax,[qR4/1.35 1.15]);
xlabel(ax,'Nominal TF coordinate');
ylabel(ax,'Effective TF coordinate');
title(ax,'e  Coordinate uncertainty is not response uncertainty','FontWeight','bold');
grid(ax,'on'); box(ax,'off');
text(ax,0.04,0.96,sprintf('R3/R4 effective TF fold\n%.2f [%.2f, %.2f]',foldQ(2),foldQ(1),foldQ(3)), ...
    'Units','normalized','VerticalAlignment','top','FontSize',8);
text(ax,0.04,0.15,sprintf('external q_{R4}: %.4f\n[%.4f, %.4f]',qCI(2),qCI(1),qCI(3)), ...
    'Units','normalized','FontSize',7.5,'Color',[0.35 0.35 0.35]);

% f | measured R3R4 boundary
ax = nexttile(tl,6);
hold(ax,'on');
xp = local_log_x(TboundaryDose.Induction_uM);
local_band(ax,xp,TboundaryDose.DeltaCI2p5,TboundaryDose.DeltaCI97p5,cR3R4,0.18);
plot(ax,xp,TboundaryDose.DeltaMedian,'d-','Color',cR3R4,'MarkerFaceColor',cR3R4,'LineWidth',1.2,'MarkerSize',4);
yline(ax,0,'--','Color',[0.45 0.45 0.45]);
set(ax,'XScale','log');
local_zero_tick(ax,TboundaryDose.Induction_uM,xp);
xlabel(ax,'Naringenin (\muM)');
ylabel(ax,'R3R4 response above 0-\muM basal');
title(ax,'f  Measured R3R4 boundary in Exp3','FontWeight','bold');
grid(ax,'on'); box(ax,'off');
text(ax,0.04,0.96,sprintf('0-\muM median = %.1f MEFL cell^{-1}',TboundaryDose.AbsoluteMedian(TboundaryDose.Induction_uM==0)), ...
    'Units','normalized','VerticalAlignment','top','FontSize',7.5);
if isfinite(primaryRangeRatio)
    text(ax,0.04,0.12,sprintf('same-batch range ratio = %.4f [%.4f, %.4f]\nindependent q_{R4} = %.4f [%.4f, %.4f]', ...
        primaryRangeRatio,primaryRangeLo,primaryRangeHi,qCI(2),qCI(1),qCI(3)), ...
        'Units','normalized','FontSize',7.4,'VerticalAlignment','bottom');
end

sgtitle(tl,'A local genetic landscape separates design directions and exposes a measured transfer boundary', ...
    'FontWeight','bold','FontSize',12);

%% Save panel data and exports
stamp = datestr(now,'yyyymmdd_HHMMSS');
svgFile = fullfile(outDir,'NCE_F3_design_landscape_final_v1.svg');
pdfFile = fullfile(outDir,'NCE_F3_design_landscape_final_v1.pdf');
pngFile = fullfile(outDir,'NCE_F3_design_landscape_final_v1.png');
csvFile = fullfile(outDir,['NCE_F3_R3R4_boundary_' stamp '.csv']);
matFile = fullfile(outDir,['NCE_F3_panel_data_' stamp '.mat']);

writetable(TboundaryDose,csvFile);
save(matFile,'landscape','Tcorners','qCI','qNomGrid','qEffMed','qEffLo','qEffHi','foldQ', ...
    'TboundaryDose','TboundarySummary','primaryRangeRatio','primaryRangeLo','primaryRangeHi', ...
    'landFile','postFile','rawFile','ppcFile','sameBatchFile','-v7.3');

exportgraphics(fig,svgFile,'ContentType','vector');
exportgraphics(fig,pdfFile,'ContentType','vector');
exportgraphics(fig,pngFile,'Resolution',300);

manifestFile = fullfile(outDir,'NCE_F3_export_manifest.txt');
fid = fopen(manifestFile,'w');
if fid>0
    fprintf(fid,'Figure: NCE F3 final-data export\n');
    fprintf(fid,'Landscape source: %s\n',landFile);
    fprintf(fid,'Posterior source: %s\n',postFile);
    fprintf(fid,'Raw FdeR source: %s\n',rawFile);
    fprintf(fid,'PPC qR4 source: %s\n',ppcFile);
    fprintf(fid,'R3R4 audit source: %s\n',sameBatchFile);
    fprintf(fid,'Observation window: [%d %d]\n',obsWindow(1),obsWindow(2));
    fprintf(fid,'Numerical landscape domain: [qR4,1] x [qR4,1]\n');
    fprintf(fid,'Displayed panel-a domain: [%.4g,%.4g] x [%.4g,%.4g]; outside numerical domain marked not evaluated.\n',displayLim(1),displayLim(2),displayLim(1),displayLim(2));
    fprintf(fid,'No new fitting or extended landscape calculation.\n');
    fclose(fid);
end

fprintf('\nSaved final F3 exports to:\n  %s\n',outDir);
fprintf('  SVG: %s\n',svgFile);
fprintf('  PDF: %s\n',pdfFile);
fprintf('  PNG: %s\n',pngFile);
fprintf('DONE.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================
function file = local_find_latest(pattern,preferredDirName)
    roots = {pwd,fileparts(pwd)};
    hits = [];
    for r=1:numel(roots)
        if ~isempty(preferredDirName)
            pdir = fullfile(roots{r},preferredDirName);
            if exist(pdir,'dir')
                d = dir(fullfile(pdir,pattern));
                if ~isempty(d), hits = [hits; d(:)]; end %#ok<AGROW>
            end
        end
        d = dir(fullfile(roots{r},pattern));
        if ~isempty(d), hits = [hits; d(:)]; end %#ok<AGROW>
    end
    if isempty(hits)
        for r=1:numel(roots)
            d = dir(fullfile(roots{r},'**',pattern));
            if ~isempty(d), hits = [hits; d(:)]; end %#ok<AGROW>
        end
    end
    assert(~isempty(hits),'Could not find %s under pwd or parent.',pattern);
    [~,ix] = max([hits.datenum]);
    file = fullfile(hits(ix).folder,hits(ix).name);
end

function file = local_find_latest_exact(name)
    roots = {pwd,fileparts(pwd)};
    hits = [];
    for r=1:numel(roots)
        d = dir(fullfile(roots{r},name));
        if ~isempty(d), hits = [hits; d(:)]; end %#ok<AGROW>
    end
    if isempty(hits)
        for r=1:numel(roots)
            d = dir(fullfile(roots{r},'**',name));
            if ~isempty(d), hits = [hits; d(:)]; end %#ok<AGROW>
        end
    end
    assert(~isempty(hits),'Could not find %s under pwd or parent.',name);
    [~,ix] = max([hits.datenum]);
    file = fullfile(hits(ix).folder,hits(ix).name);
end

function idx = local_find_strain(evol,pattern)
    idx = [];
    for s=1:numel(evol.medios.strains)
        sid = lower(string(evol.medios.strains(s).Id));
        if contains(sid,lower(string(pattern)))
            idx = s;
            break;
        end
    end
    assert(~isempty(idx),'Cannot find strain containing %s.',pattern);
end

function [doses,obs] = local_extract_window_reps(strain,w)
    entries = {};
    for j=1:numel(strain.data)
        dose = NaN;
        if isfield(strain.data(j),'Inducc')
            dose = str2double(strtrim(char(strain.data(j).Inducc)));
        end
        if ~isfinite(dose) || ~isfield(strain.data(j),'MEFLcell'), continue; end
        Y = strain.data(j).MEFLcell;
        if isempty(Y) || w(2)>size(Y,1), continue; end
        v = mean(Y(w(1):w(2),:),1,'omitnan');
        v = v(isfinite(v) & v>=0);
        if isempty(v), continue; end
        E = struct('dose',dose,'rep',v(:)');
        entries{end+1} = E; %#ok<AGROW>
    end
    assert(~isempty(entries),'No usable dose observations extracted.');
    dv = cellfun(@(e)e.dose,entries);
    [doses,ord] = sort(dv(:));
    entries = entries(ord);
    obs = cell(numel(entries),1);
    for i=1:numel(entries), obs{i} = entries{i}.rep(:); end
end

function T = local_boot_delta_table(doses,obs,Nboot)
    doses = doses(:);
    i0 = find(abs(doses)<=1e-12,1);
    assert(~isempty(i0),'No explicit zero-dose observation.');
    n = numel(doses);
    absMed = nan(n,1); absLo = nan(n,1); absHi = nan(n,1);
    delMed = nan(n,1); delLo = nan(n,1); delHi = nan(n,1);
    base = obs{i0};
    for j=1:n
        v = obs{j};
        absMed(j) = median(v,'omitnan');
        bAbs = nan(Nboot,1);
        bDel = nan(Nboot,1);
        for b=1:Nboot
            vv = v(randi(numel(v),numel(v),1));
            bb = base(randi(numel(base),numel(base),1));
            bAbs(b) = median(vv,'omitnan');
            bDel(b) = median(vv,'omitnan') - median(bb,'omitnan');
        end
        qA = prctile(bAbs,[2.5 97.5]);
        qD = prctile(bDel,[2.5 50 97.5]);
        absLo(j)=qA(1); absHi(j)=qA(2);
        delLo(j)=qD(1); delMed(j)=qD(2); delHi(j)=qD(3);
    end
    T = table(doses,absMed,absLo,absHi,delMed,delLo,delHi, ...
        'VariableNames',{'Induction_uM','AbsoluteMedian','AbsoluteCI2p5','AbsoluteCI97p5', ...
        'DeltaMedian','DeltaCI2p5','DeltaCI97p5'});
end

function local_surface_panel(ax,qTF,qOUT,Z,ttl,cblab,isLogValue,qR4,c43,c33,c44,c34)
    hold(ax,'on');
    [X,Y] = meshgrid(qTF,qOUT);
    surf(ax,X,Y,Z','EdgeColor','none');
    view(ax,2);
    set(ax,'XScale','log','YScale','log');
    xlim(ax,[qR4 1]); ylim(ax,[qR4 1]);
    xlabel(ax,'TF RBS nominal coordinate');
    ylabel(ax,'Reporter RBS coordinate');
    title(ax,ttl,'FontWeight','bold');
    cb = colorbar(ax);
    ylabel(cb,cblab);
    scatter(ax,qR4,1,35,'o','filled','MarkerFaceColor',c43,'MarkerEdgeColor','w');
    scatter(ax,1,1,35,'o','filled','MarkerFaceColor',c33,'MarkerEdgeColor','w');
    scatter(ax,qR4,qR4,35,'o','filled','MarkerFaceColor',c44,'MarkerEdgeColor','w');
    scatter(ax,1,qR4,40,'d','MarkerFaceColor','none','MarkerEdgeColor',c34,'LineWidth',1.1);
    if isLogValue
        grid(ax,'off');
    end
    box(ax,'on');
end

function local_band(ax,x,lo,hi,col,alphaVal)
    good = isfinite(x) & isfinite(lo) & isfinite(hi) & x>0;
    if nnz(good)<2, return; end
    xx=x(good); yl=lo(good); yh=hi(good);
    patch(ax,[xx(:);flipud(xx(:))],[yl(:);flipud(yh(:))],col, ...
        'FaceAlpha',alphaVal,'EdgeColor','none','HandleVisibility','off');
end

function xp = local_log_x(d)
    xp = d(:);
    pos = xp(xp>0 & isfinite(xp));
    assert(~isempty(pos),'No positive doses.');
    x0 = min(pos)/3;
    xp(xp<=0)=x0;
end

function local_zero_tick(ax,d,xp)
    pos = d(d>0 & isfinite(d));
    if isempty(pos), return; end
    x0 = min(pos)/3;
    ticks = get(ax,'XTick');
    ticks = unique([x0 ticks]);
    labs = strings(size(ticks));
    for i=1:numel(ticks)
        if abs(ticks(i)-x0)<=max(1e-12,eps(x0)*10)
            labs(i) = "0";
        else
            labs(i) = string(sprintf('%.3g',ticks(i)));
        end
    end
    set(ax,'XTick',ticks,'XTickLabel',cellstr(labs));
    xlim(ax,[min(xp)*0.85 max(xp)*1.15]);
end

function x = local_positive_normal(mu,sd,N)
    x = mu + sd*randn(N,1);
    bad = x<=0;
    while any(bad)
        x(bad) = mu + sd*randn(sum(bad),1);
        bad = x<=0;
    end
end
