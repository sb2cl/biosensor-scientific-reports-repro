function g = build_g_from_evol(evol, m, t1, t2)
% BUILD_G_FROM_EVOL
% Build structure g from one experimental dataset.

%% Basic settings
g.Inductors = 1;
g.promoters = {'PfdeO'};
g.species = {'FdeR','Nar','GFP','OD600','Nare'};
g.States = length(g.species);
g.Initial = zeros(1,g.States);

[~,g.ODindex]   = find(strcmp('OD600',g.species)==1);
[~,g.Narindex]  = find(strcmp('Nar',g.species)==1);
[~,g.GFPindex]  = find(strcmp('GFP',g.species)==1);
[~,g.Nare_index]= find(strcmp('Nare',g.species)==1);

g.TFs = g.species(g.Narindex);
g.f = @model_exp_biosensor;
g.m = m;

%% Experimental time
startpoint = 1;
g.stepTime = evol.time_OD(2) - evol.time_OD(1);   % minutes
g.timeEXP = evol.time_OD(startpoint:end) - evol.time_OD(startpoint);

g.time_hill0 = round(t1*60/g.stepTime);
g.time_hill  = round(t2*60/g.stepTime);

%% Inductions
NAR = char(evol.medios.strains(g.m).data.Inducc);
g.NAR = NAR;
g.induction = str2num(NAR(:,:)); %#ok<ST2NM>

g.Label_induction = cell(1,length(g.induction));
for j = 1:length(g.induction)
    g.Label_induction{j} = deblank(strrep(NAR(j,:), '.', '_'));
end

g.Tinducer1 = evol.npre;

%% Growth rate
Instant = length(g.timeEXP);
Column = length(g.induction);

mu_matrix = zeros(Instant,Column);
for j = 1:Column
    mu_matrix(:,j) = evol.medios.strains(g.m).data(j).mu;
end

g.muEXP = mean(mu_matrix,2);
g.mu_null = median(g.muEXP);

%% Experimental matrices
g.parti_matrix = zeros(Instant,Column);
g.od_matrix    = zeros(Instant,Column);
g.gfp_matrix   = zeros(Instant,Column);

g.Std_parti_matrix = zeros(Instant,Column);
g.Std_od_matrix    = zeros(Instant,Column);
g.Std_gfp_matrix   = zeros(Instant,Column);

g.Logfp_matrix     = zeros(Instant,Column);
g.LogStd_gfp_matrix= zeros(Instant,Column);

for j = 1:Column
    d = evol.medios.strains(g.m).data(j);

    g.parti_matrix(:,j) = mean(d.Particles,2);
    g.od_matrix(:,j)    = mean(d.ODblank,2);
    g.gfp_matrix(:,j)   = median(d.MEFLcell,2);

    g.Std_parti_matrix(:,j) = std(d.Particles,0,2);
    g.Std_od_matrix(:,j)    = std(d.ODblank,0,2);
    g.Std_gfp_matrix(:,j)   = std(d.MEFLcell,0,2);

    g.Logfp_matrix(:,j)      = median(d.LogMEFcell,2);
    g.LogStd_gfp_matrix(:,j) = std(d.LogMEFcell,0,2);
end

%% Average particles and OD
parti_exp = mean(g.parti_matrix,2);
od_exp    = mean(g.od_matrix,2);

%% ODE options
g.options = odeset('AbsTol',1e-7,'RelTol',1e-6);
g.ODmax = max(od_exp);

%% Simulation time grids
step_sim = 0.1;
tfin = 60*16;

g.tspan0 = 0:step_sim:tfin;
g.Texp0 = g.tspan0;
g.Gexp0 = g.mu_null .* ones(length(g.Texp0),1);

g.tspan1 = g.timeEXP(1):step_sim:g.timeEXP(g.Tinducer1);
g.Texp1 = g.timeEXP(1:g.Tinducer1,1);
g.Gexp1 = g.muEXP(1:length(g.Texp1));

g.tspan2 = g.timeEXP(g.Tinducer1):step_sim:g.timeEXP(end);
g.Texp2 = g.timeEXP(g.Tinducer1:end);
g.Gexp2 = g.muEXP(g.Tinducer1:end);

g.Gsim = g.muEXP;

%% Initial conditions around induction
g.parti_initial   = parti_exp(1);
g.gfp_initial     = median(g.gfp_matrix(1,:));
g.parti_induction = parti_exp(g.Tinducer1);
g.gfp_induction   = median(g.gfp_matrix(g.Tinducer1,:));

%% Experimental endpoint summary used historically
g.hill_gfp = median(g.gfp_matrix(g.time_hill0:g.time_hill,:),1);

end