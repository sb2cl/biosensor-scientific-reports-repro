function gfp_simulated = simulateDoseResponse_single(theta, p, g)
% SIMULATEDOSERESPONSE_SINGLE
% Simulate one experimental digital twin and return one GFP value per induction.
%
% INPUTS
%   theta : parameter vector to infer
%   p     : parameter structure
%   g     : one experiment-specific digital twin structure
%
% OUTPUT
%   gfp_simulated : [nInd x 1] simulated GFP response

%% Assign inferred parameters
p.dg = log(2)/(10*60);
p.doubling = log(2)/g.mu_null;

p = assign_identified_parameters(theta, p);

options = g.options;
nInd = length(g.induction);
gfp_simulated = nan(nInd,1);

% Observation-layer additive background.  It is not a molecular state.
bg = 0;
if isfield(p,'background_enabled') && p.background_enabled
    if ~isfield(p,'obs_background') || ~isscalar(p.obs_background) || ...
            ~isfinite(p.obs_background) || p.obs_background < 0
        error('p.obs_background must be a finite non-negative scalar.');
    end
    bg = p.obs_background;
end

for j = 1:nInd
    % Label for this induction
    g.Label_induction{j} = deblank(strrep(g.NAR(j,:), '.', '_'));

    %% 0) Null initial conditions
    p.Vext = p.Vext_0;
    Cellinitial = 1;
    Initial0 = g.Initial;
    Initial0(g.ODindex) = Cellinitial;

    [~, x0] = ode23t(@(t,x) g.f(t,x,g.Texp0,g.Gexp0,p), ...
                     g.tspan0, Initial0, options);

    %% 1) Pre-induction growth
    p.Vext = p.Vext_plate;
    Initial1 = x0(end,:);
    % Keep the pre-equilibrated FdeR state from stage 0.
    % Do not overwrite it: TF abundance must emerge from kTL_R3,
    % omega_J23106 and the selected TF RBS (kappa0_TF).
    Initial1(g.ODindex) = g.parti_initial;
    % Convert the observed initial fluorescence to the latent circuit state.
    Initial1(g.GFPindex) = max(g.gfp_initial - bg,0);

    [t1, x1] = ode23t(@(t,x) g.f(t,x,g.Texp1,g.Gexp1,p), ...
                      g.tspan1, Initial1, options);

    %% 2) Add extracellular inducer
    nare0 = g.induction(j) .* p.nar_to_molec;
    Initial2 = x1(end,:);
    Initial2(g.ODindex) = g.parti_induction;
    Initial2(g.GFPindex) = max(g.gfp_induction - bg,0);
    Initial2(g.Nare_index) = nare0;

    [t2, x2] = ode23s(@(t,x) g.f(t,x,g.Texp2,g.Gexp2,p), ...
                      g.tspan2, Initial2, options);

    %% Merge trajectories and interpolate to experimental grid
    tv = [t1(1:end-1); t2];
    xv = [x1(1:end-1,:); x2];

    g.Tsim = [g.Texp1(1:end-1); g.Texp2];
    g.Tsim(end) = tv(end);

    X = interp1(tv, xv, g.Tsim);

    % Use your structure function
    outj = Structure_Nar_out(X, g, p);

    field2 = char(g.species(g.GFPindex));

    % Endpoint summary, consistent with your previous workflow
    % Observation equation: measured fluorescence = circuit GFP + background.
    gfp_simulated(j) = outj.molec.(field2)(g.time_hill) + bg;

    % Alternative: final-window mean
    % idxW = g.time_hill0:g.time_hill;
    % gfp_simulated(j) = mean(outj.molec.(field2)(idxW));
end

end