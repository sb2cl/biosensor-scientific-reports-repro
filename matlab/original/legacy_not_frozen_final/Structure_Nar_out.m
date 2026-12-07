function S = Structure_Nar_out(X,g,p)

%Create tables for saving data
Tmolec=table;
Tconc=table;
phi={'Phi'};

for k=1:length(g.species)
    data=X(:,k);
    %Changing units
    if (g.Inductors>1 && k==g.Nare_index)
        data2 = data.*p.narmolec_to_uM;
    elseif k==g.ODindex
        data2=data./(p.OD_to_cells*p.Vext);  %particules_to_od(data,p);
    elseif k==g.Nare_index %%aquí antes AHLe
        data2 = data.*p.narmolec_to_uM;
    else
        data2 = data.*p.molec_to_nM;
    end
    Tmolec(:,k) =table(data);
    Tconc(:,k) =table(data2);
end
            
Tmolec.Properties.VariableNames = g.species;
Tconc.Properties.VariableNames = g.species;
S.molec=table2struct(Tmolec,"ToScalar",true);
S.conc=table2struct(Tconc,"ToScalar",true);

%dpdt for PHI
[~, dpdt, mu_filtered]=compute_derivative(g.Tsim,Tmolec.GFP,11, 2); %fROM ALE
%dpdt=Mu_estimate(Tmolec.GFP,g.stepTime);
Phi=dpdt+Tmolec.GFP.*(p.dg+g.Gsim);
S.molec.(char(phi))=Phi;
S.conc.(char(phi))=Phi;

%% Promoters
% Diagnostic PfdeO activity using the SAME regulatory equations as the ODE.
% Note: the absolute FdeR concentration is gauge-dependent under the etaTF
% parameterization; PfdeO itself is gauge-invariant.
Nar_molec  = Tmolec.Nar(g.time_hill);
FdeR_molec = Tmolec.FdeR(g.time_hill);

Nar_uM  = Nar_molec  * p.molec_to_uM;
FdeR_nM = FdeR_molec * p.molec_to_nM;

fNar = Nar_uM.^p.n_nar ./ ...
    (p.kdNar.^p.n_nar + Nar_uM.^p.n_nar + eps);

FdeR_active_nM = FdeR_nM .* fNar;

Hact = FdeR_active_nM.^p.n_fdeO ./ ...
    (p.kdfO_gauge.^p.n_fdeO + FdeR_active_nM.^p.n_fdeO + eps);

TFcapacity = 1.0;
if isfield(p,'TFpenalty_enabled') && p.TFpenalty_enabled
    FdeR_rel = FdeR_nM ./ p.kdfO_gauge;
    TFcapacity = 1 ./ (1 + (FdeR_rel./p.KI_TF_rel).^p.mI_TF);
end

PfdeO = p.beta + (1-p.beta).*Hact.*TFcapacity;
S.molec.(char(g.promoters(1))) = PfdeO;
S.conc.(char(g.promoters(1)))  = PfdeO;

%% FUNCTIONS
function [t_out, dx_filtered,mu_filtered] = compute_derivative(t, x, window_size, poly_order)
% COMPUTE_DERIVATIVE Computes the derivative of a signal using a high-order method
% and applies a Savitzky-Golay filter to reduce noise.
%
% Inputs:
%   t           - Time vector (1D array)
%   x           - Signal vector (1D array, same size as t)
%   window_size - Window size for Savitzky-Golay filter (odd integer)
%   poly_order  - Polynomial order for the filter (typically 2 or 3)
%
% Outputs:
%   t_out       - Time vector for the derivative (trimmed to match filter)
%   dx_filtered - Smoothed numerical derivative of the signal

    % Check input dimensions
    if length(t) ~= length(x)
        error('Time and signal vectors must have the same length.');
    end

    % Apply Savitzky-Golay filter to smooth the signal
    x_smooth = sgolayfilt(x, poly_order, window_size);

    % Compute derivative using central difference (2nd-order accurate)
    dt = mean(diff(t));  % assumes uniform spacing
    dx = zeros(size(x_smooth));
    
    % Central difference for interior points
    for i = 2:length(x_smooth)-1
        dx(i) = (x_smooth(i+1) - x_smooth(i-1)) / (2*dt);
    end

    % Forward/backward difference at the edges
    dx(1) = (x_smooth(2) - x_smooth(1)) / dt;
    dx(end) = (x_smooth(end) - x_smooth(end-1)) / dt;

    % Output
    t_out = t;
    dx_filtered = dx;
    mu_filtered = dx./x_smooth;
end


%% Functions
function [estimated_mu] = Mu_estimate(Input_time_series,sampling_time)
%Estimates the specific growth rate
% We  obtain the derivative as
%   dy(k)/dt = (-y(k+2) + 8*y(k+1)-8*y(k-1) + y(k-2))/12/dt  
% and then apply a Butterworth filter:
%   [b,a] = butter(2,4/33);
%   data_ff = filtfilt(b,a,data);
% Input_time_series is the sampled data of absorbance or Particles
% Sampling is assumed to be in minutes
% estimated_mu gives the estimate of the specific growth rate in hours^{-1}
%
% We first FILTER and extend the vector on the left and right extremes:
x_filt = sgolayfilt(Input_time_series,2,11);  %11 Works well 2025
x0_value = x_filt(1);
xf_value= x_filt(end);
temp_data= [x0_value;x0_value;x_filt;xf_value;xf_value];
der_temp_data = (-temp_data(5:end,:)+8*temp_data(4:end-1,:)-8*temp_data(2:end-3,:)+temp_data(1:end-4,:))./(12*sampling_time);
mu = der_temp_data./x_filt;
if mu<=0
   estimated_mu=1e-5;
else
   estimated_mu=mu;
end
end

end