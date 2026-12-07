%% export_NCE_F3_vector_data_v1.m
% Clean data-only export for manual/vector composition of NCE Figure 3.
%
% NO FIGURE RENDERING.
% NO FITTING.
% NO NEW LANDSCAPE CALCULATION.
% NO INVENTED ELLIPSES OR JOINT GENETIC-UNCERTAINTY OBJECTS.
%
% Exports:
%   - frozen corner table exactly as stored
%   - EC50 / DR / basal landscape medians in long CSV format
%   - nominal -> effective TF-coordinate posterior band
%   - independent qR4 summary
%   - R3R4 Exp3 measured boundary dose-response with bootstrap intervals
%   - design-point coordinates and historical trajectories
%   - a manifest with source paths and field inventory
%
% 2026-09-27

clearvars
clc
rng(20260927,'twister');

fprintf('\n============================================================\n');
fprintf('NCE F3 DATA-ONLY EXPORT FOR VECTOR COMPOSITION\n');
fprintf('NO FIGURE | NO FITTING | NO NEW LANDSCAPE\n');
fprintf('============================================================\n\n');

%% Settings
outDir = fullfile(pwd,'NCE_F3_vector_data_v1');
if ~exist(outDir,'dir'), mkdir(outDir); end

NbootBoundary = 5000;
NmapGamma = 5000;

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
qR4 = landscape.qR4_nominal;
obsWindow = landscape.observation_window;

fprintf('Landscape source:\n  %s\n',landFile);
fprintf('Posterior source:\n  %s\n',postFile);
fprintf('Raw FdeR source:\n  %s\n',rawFile);
fprintf('Observation window: [%d %d]\n',obsWindow(1),obsWindow(2));
fprintf('Anchored nominal domain: qR4=%.7g to 1\n\n',qR4);

%% Independent qR4 uncertainty
qdraw = [];
ppcFile = '';
sameBatchFile = '';
TboundarySummary = table();
qCI_from_audit = [NaN NaN NaN];

try
    ppcFile = local_find_latest('Data_pFdeR_final_batchaware_PPC_core_*.mat','');
    Q = load(ppcFile,'qdraw','ppc');
    if isfield(Q,'qdraw')
        qdraw = Q.qdraw(:);
    end
catch
    ppcFile = '';
end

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
        qdraw = local_positive_normal(0.0049,0.0008,100000) ./ ...
                local_positive_normal(0.1458,0.0186,100000);
        qCI = prctile(qdraw,[2.5 50 97.5]);
    end
else
    qdraw = qdraw(isfinite(qdraw) & qdraw>0);
    qCI = prctile(qdraw,[2.5 50 97.5]);
end

Tq = table(qCI(2),qCI(1),qCI(3), ...
    'VariableNames',{'qR4_median','qR4_CI2p5','qR4_CI97p5'});
writetable(Tq,fullfile(outDir,'F3_independent_qR4.csv'));

%% Posterior nominal -> effective TF coordinate mapping
assert(size(Xs,2)>=7,'Posterior does not contain gamma_TF in column 7.');
gamma = Xs(:,7);
gamma = gamma(isfinite(gamma));
if numel(gamma)>NmapGamma
    gamma = gamma(randperm(numel(gamma),NmapGamma));
end

qNomGrid = logspace(log10(qR4),0,140)';
qEffDraw = nan(numel(gamma),numel(qNomGrid));
for i=1:numel(gamma)
    qEffDraw(i,:) = qR4 .* (qNomGrid'./qR4).^gamma(i);
end

qEffMed = median(qEffDraw,1,'omitnan')';
qEffLo  = prctile(qEffDraw,2.5,1)';
qEffHi  = prctile(qEffDraw,97.5,1)';

foldDraw = (1/qR4).^gamma;
foldQ = prctile(foldDraw,[2.5 50 97.5]);

Tmap = table(qNomGrid,qEffMed,qEffLo,qEffHi,qNomGrid, ...
    'VariableNames',{'qTF_nominal','qTF_effective_median','qTF_effective_CI2p5', ...
                     'qTF_effective_CI97p5','identity'});
writetable(Tmap,fullfile(outDir,'F3_TF_coordinate_mapping.csv'));

Tfold = table(foldQ(2),foldQ(1),foldQ(3), ...
    'VariableNames',{'effective_R3_R4_fold_median','CI2p5','CI97p5'});
writetable(Tfold,fullfile(outDir,'F3_TF_effective_fold.csv'));

%% Frozen corner table exactly as stored
writetable(Tcorners,fullfile(outDir,'F3_reference_context_corners_RAW.csv'));

%% Design coordinates only; no editorial displacement
Tpoints = table( ...
    ["R4R3";"R3R3";"R4R4";"R3R4"], ...
    [qR4;1;qR4;1], ...
    [1;1;qR4;qR4], ...
    ["historical_start";"historical_TF_intervention"; ...
     "historical_reporter_intervention";"attempted_boundary"], ...
    'VariableNames',{'Design','qTF_nominal','qReporter_nominal','Role'});
writetable(Tpoints,fullfile(outDir,'F3_design_coordinates.csv'));

Ttraj = table( ...
    ["TF";"TF";"Reporter";"Reporter"], ...
    [1;2;1;2], ...
    [qR4;1;qR4;qR4], ...
    [1;1;1;qR4], ...
    ["R4R3";"R3R3";"R4R3";"R4R4"], ...
    'VariableNames',{'Trajectory','Order','qTF_nominal','qReporter_nominal','Design'});
writetable(Ttraj,fullfile(outDir,'F3_historical_trajectories.csv'));

%% Frozen median landscape grids
assert(isfield(landscape,'qTF_nom') && isfield(landscape,'qOUT'), ...
    'Landscape missing qTF_nom/qOUT.');
assert(isfield(landscape,'EC50Median') && isfield(landscape,'DRMedian') && ...
       isfield(landscape,'BasalMedian'), ...
    'Landscape missing one or more median surfaces.');

TEC50 = local_grid_long(landscape.qTF_nom,landscape.qOUT,landscape.EC50Median,'EC50_median');
TDR   = local_grid_long(landscape.qTF_nom,landscape.qOUT,landscape.DRMedian,'DR_median');
TBas  = local_grid_long(landscape.qTF_nom,landscape.qOUT,landscape.BasalMedian,'Basal_median');

writetable(TEC50,fullfile(outDir,'F3_landscape_EC50_median_long.csv'));
writetable(TDR,fullfile(outDir,'F3_landscape_DR_median_long.csv'));
writetable(TBas,fullfile(outDir,'F3_landscape_Basal_median_long.csv'));

%% Also export axes and matrices exactly, for easy SVG reconstruction
writematrix(landscape.qTF_nom(:),fullfile(outDir,'F3_axis_qTF_nominal.csv'));
writematrix(landscape.qOUT(:),fullfile(outDir,'F3_axis_qReporter_nominal.csv'));
writematrix(landscape.EC50Median,fullfile(outDir,'F3_matrix_EC50_median.csv'));
writematrix(landscape.DRMedian,fullfile(outDir,'F3_matrix_DR_median.csv'));
writematrix(landscape.BasalMedian,fullfile(outDir,'F3_matrix_Basal_median.csv'));

%% Export any stored 95% landscape surfaces without guessing their semantics
fn = fieldnames(landscape);
optionalFields = strings(0,1);
for i=1:numel(fn)
    name = fn{i};
    lowname = lower(name);
    if contains(lowname,'lower') || contains(lowname,'upper') || ...
       contains(lowname,'lo') || contains(lowname,'hi') || ...
       contains(lowname,'ci') || contains(lowname,'2p5') || contains(lowname,'97p5')
        v = landscape.(name);
        if isnumeric(v)
            optionalFields(end+1,1) = string(name); %#ok<SAGROW>
            writematrix(v,fullfile(outDir,['F3_optional_landscape_' name '.csv']));
        end
    end
end

%% R3R4 Exp3 measured boundary
R = load(rawFile,'datos_Exp_select');
Data = R.datos_Exp_select;
if iscell(Data), evol3 = Data{3}; else, evol3 = Data(3); end
idx34 = local_find_strain(evol3,'r3r4');
[dose34,obs34] = local_extract_window_reps(evol3.medios.strains(idx34),obsWindow);
TboundaryDose = local_boot_delta_table(dose34,obs34,NbootBoundary);
writetable(TboundaryDose,fullfile(outDir,'F3_R3R4_Exp3_boundary_dose_response.csv'));

if ~isempty(TboundarySummary)
    writetable(TboundarySummary,fullfile(outDir,'F3_R3R4_same_batch_audit_RAW.csv'));
end

%% Manifest / field inventory
manifestFile = fullfile(outDir,'F3_vector_data_manifest.txt');
fid = fopen(manifestFile,'w');
assert(fid>0,'Could not create manifest.');
fprintf(fid,'NCE F3 vector-data export\n');
fprintf(fid,'Generated: %s\n\n',datestr(now));
fprintf(fid,'Landscape source: %s\n',landFile);
fprintf(fid,'Posterior source: %s\n',postFile);
fprintf(fid,'Raw source: %s\n',rawFile);
fprintf(fid,'PPC source: %s\n',ppcFile);
fprintf(fid,'R3R4 audit source: %s\n',sameBatchFile);
fprintf(fid,'Observation window: [%d %d]\n',obsWindow(1),obsWindow(2));
fprintf(fid,'qR4 nominal: %.9g\n',qR4);
fprintf(fid,'qR4 independent median/95%%: %.9g [%.9g, %.9g]\n',qCI(2),qCI(1),qCI(3));
fprintf(fid,'Effective R3/R4 TF fold median/95%%: %.9g [%.9g, %.9g]\n',foldQ(2),foldQ(1),foldQ(3));
fprintf(fid,'\nLandscape fields present:\n');
for i=1:numel(fn)
    v = landscape.(fn{i});
    sz = size(v);
    fprintf(fid,'  %-32s %s [%s]\n',fn{i},class(v),num2str(sz));
end
fprintf(fid,'\nOptional uncertainty-like fields exported:\n');
for i=1:numel(optionalFields)
    fprintf(fid,'  %s\n',optionalFields(i));
end
fprintf(fid,'\nImportant: no uncertainty ellipse or joint genetic covariance was invented.\n');
fprintf(fid,'All design coordinates are the actual nominal q coordinates.\n');
fclose(fid);

save(fullfile(outDir,'F3_vector_data_bundle.mat'), ...
    'landscape','Tcorners','Tpoints','Ttraj','Tmap','Tfold','Tq', ...
    'TboundaryDose','TboundarySummary','qCI','foldQ', ...
    'landFile','postFile','rawFile','ppcFile','sameBatchFile','-v7.3');

fprintf('Independent qR4: %.7g [%.7g, %.7g]\n',qCI(2),qCI(1),qCI(3));
fprintf('Effective R3/R4 TF fold: %.4f [%.4f, %.4f]\n',foldQ(2),foldQ(1),foldQ(3));
fprintf('\nDONE. Data-only F3 export written to:\n  %s\n',outDir);
fprintf('Upload the CSV files (or zip the whole folder) for SVG composition.\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function T = local_grid_long(qTF,qOUT,Z,valueName)
    [X,Y] = meshgrid(qTF,qOUT);
    if isequal(size(Z),size(X))
        ZZ = Z;
    elseif isequal(size(Z'),size(X))
        ZZ = Z';
    else
        error('Grid size mismatch for %s.',valueName);
    end
    T = table(X(:),Y(:),ZZ(:),'VariableNames',{'qTF_nominal','qReporter_nominal',valueName});
end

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

function x = local_positive_normal(mu,sd,N)
    x = mu + sd*randn(N,1);
    bad = x<=0;
    while any(bad)
        x(bad) = mu + sd*randn(sum(bad),1);
        bad = x<=0;
    end
end
