function evol_new = make_complete_evol_from_evol(evol)
% MODIFY DATA according experiment
%load(file,'evol')
startpoint=1;
ControlStrain=[]; %1 IF ANY
user_end_time =[];
dGFP =log(2)/(10*60); % GFP degradation rate
evol.dGFP=dGFP;
evol.dmCherry=dGFP;
Font_size=12;
%  Control strain

strain=char(evol.medios.strains.Id);
stepTime = evol.time_OD(2)-evol.time_OD(1); %every X minutos
timePRE = evol.npre*stepTime/60-startpoint*stepTime/60;
timeEXP = (evol.time_OD(startpoint:end)-evol.time_OD(startpoint))./60; %in hours
if isempty(user_end_time)
    tEnd=timeEXP(end);
    fpoint = length(timeEXP);
else
    tEnd =user_end_time;
    [fpoint,v]=find(timeEXP>=tEnd & timeEXP<=tEnd+stepTime/60);
    %timeEXP=timeEXP(startpoint:fpoint)-timeEXP(startpoint);
end

%GFP and mCHERRY
reporter=cellfun(@isempty,evol.rangos);
if (reporter(5) || reporter(6))==1
    F=1;
else
    F=2;
end
    
 %Control strain to correct background
if isempty(ControlStrain)
   ControlSt=0; Rcontrol=zeros(length(timeEXP),1);
   ODcontrol=evol.medios.OD_medio(startpoint:end);
   Fcontrol=evol.medios.F_medio(startpoint:end); 
   if F==2
      F2control=evol.medios.F2_medio(startpoint:end);
   end
else
   ControlSt=size(strain,1);
   CSt_AHL=char(evol.medios.strains(ControlSt).data.Inducc);
   ODcontrol = evol.medios.OD_medio(startpoint:end);
   matrix_ODcontrol=[]; matrix_Fcontrol=[];
   matrix_F2control=[];

   for j=1:size(CSt_AHL,1)   
       %ODcontrol = evol.medios.strains(ControlSt).data(j).OD_media(startpoint:end,:)-evol.medios.OD_medio(startpoint:end);
       Fcontrol = evol.medios.strains(ControlSt).data(j).F_media(startpoint:end,:);
       if F==2
          F2control = evol.medios.strains(ControlSt).data(j).F2_media(startpoint:end,:);
          matrix_F2control(:,j) = F2control;
       end
       matrix_ODcontrol(:,j) = ODcontrol;
       matrix_Fcontrol(:,j) = Fcontrol; 
   end
   ODcontrol=median(matrix_ODcontrol,2);
   Fcontrol=median(matrix_Fcontrol,2);
   if F==2
        F2control=median(matrix_F2control,2);
        [R2control, R2log, ~, MEF2control] = Calibrate_MESR_RFP(ODcontrol,F2control); %Rfp
   end
   [Rcontrol, Rlog, Particles, MEFcontrol] = Calibrate_MEFL_GFPmut3b(ODcontrol,Fcontrol); %GFP
end
%colormap
%Green_pink10=['1d5864','679782','7ea971','95bc5e','b0ce44','ffd8d3','f8b2c8','eb8dc1','d26bbf','8c5ed6'];
Blue_green12=['fbf32a','bcef42','7ce65f','1bdb7c', '00cc96','00bdab','00abb9', '0099bf','0086bb', '0073ae', '115f9a','0b4068'];
%yel_purple12=['ffb400','db9e17','b98725','99712f','795c38','463831','443f6c','585092','665bb3','7b6fce','9b90eb','ccc5ff'];
%reddish = ['ffffe0', 'ffe5cc', 'ffcbb8', 'ffafa4', 'fb9490', 'f17b7e', 'e4626d', 'd44a5d', 'c2334d', 'ac1d3e', '940931', '790024'];
red_purple12=['ffc79a', 'ff7708', 'f45f24', 'e54833', 'd2323c', 'bd1f43', 'a60d47', '8c0147', '720045', '580040', '3f0238', '27012e'];
%green = ['ecffa1', 'aff571', '8be456', '6fd142', '5abd32', '49a925', '3b951a', '308112', '286d0b', '215a06', '1c4704', '193500'];
mapgfp = hex2rgb(Blue_green12);
mapred = hex2rgb(red_purple12);
% GENERATING DATA

for m=1:size(strain,1)
    AHL=char(evol.medios.strains(m).data.Inducc);
    if size(AHL,1)>1
        inductions=str2num(AHL(:,:));
        inductions(1)=0.01;
    end

    for j=1:size(AHL,1)
            ODblank = evol.medios.strains(m).data(j).OD(startpoint:end,:)-ODcontrol;
            Fblank = evol.medios.strains(m).data(j).F(startpoint:end,:)-Fcontrol; %No Fmedium nor Fcontrol
            if F==2
               F2blank = evol.medios.strains(m).data(j).F2(startpoint:end,:)-F2control; %No Fmedium nor F2control
            end

            %Checking the number of replicas
            if isequal(size(ODblank),size(Fblank))  
            else
                error=size(ODblank,2)-size(Fblank,2);
                if error <0
                    ODblank=[ODblank, ODblank(:,1).*ones(length(ODblank),error)];
                else
                    Fblank=[Fblank, Fblank(:,1).*ones(length(Fblank),error)];
                end
            end
            evol.medios.strains(m).data(j).ODblank=ODblank;
            evol.medios.strains(m).data(j).Fblank=Fblank;
            [R, Rlog,Particles, MEF] = Calibrate_MEFL_GFPmut3b(ODblank,Fblank);
            evol.medios.strains(m).data(j).Particles =  Particles;
            evol.medios.strains(m).data(j).MEFL =  MEF;
            evol.medios.strains(m).data(j).MEFLcell =  R;
            evol.medios.strains(m).data(j).LogMEFcell =  Rlog;

            %Red fluorescent protein
            if F==2
                evol.medios.strains(m).data(j).F2blank=F2blank;
                [R2, R2log,~, MEF2] = Calibrate_MESR_RFP(ODblank,F2blank);
                evol.medios.strains(m).data(j).MESR2 =  MEF2;
                evol.medios.strains(m).data(j).MESR2cell =  R2;
                evol.medios.strains(m).data(j).LogMESR2cell =  R2log;
            end

            %growth rate
            actual_OD = mean(evol.medios.strains(m).data(j).ODblank,2);
            actual_Parti = mean(evol.medios.strains(m).data(j).Particles,2);
            spec_growth=Mu_estimate(actual_Parti,stepTime); %%OD or Particules
            evol.medios.strains(m).data(j).mu = spec_growth;

            %Production F1
            actual_R=median(evol.medios.strains(m).data(j).MEFLcell,2);
            dpdt = Mu_estimate(actual_R,stepTime);
            Phi=dpdt+R.*(evol.dGFP + spec_growth);
            Phipmu = Phi./spec_growth;
            MaxPmu= max(Phipmu);
            Phipmu_norm = Phipmu./MaxPmu;
            evol.medios.strains(m).data(j).Phi=Phi;
            evol.medios.strains(m).data(j).Phipmu = Phipmu;
            evol.medios.strains(m).data(j).MassF = Phipmu_norm;

            %Production F2
            if F==2
                actual_R=median(evol.medios.strains(m).data(j).MESR2cell,2);
                dpdt = Mu_estimate(actual_R,stepTime);
                Phi=dpdt+R2.*(evol.dmCherry+spec_growth);
                Phipmu = Phi./spec_growth;
                MaxPmu= max(Phipmu);
                Phipmu_norm = Phipmu./MaxPmu;
                evol.medios.strains(m).data(j).Phi2=Phi;
                evol.medios.strains(m).data(j).Phipmu2 = Phipmu;
                evol.medios.strains(m).data(j).MassF2 = Phipmu_norm;
            end
    end
end

evol_new = evol;

end

%%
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
% We first extend the vector on the left and right extremes:
x0_value = Input_time_series(1);
xf_value= Input_time_series(end);
temp_data= [x0_value;x0_value;Input_time_series;xf_value;xf_value];
der_temp_data = (-temp_data(5:end,:)+8*temp_data(4:end-1,:)-8*temp_data(2:end-3,:)+temp_data(1:end-4,:))./(12*sampling_time);
raw_estimated_mu = der_temp_data./Input_time_series;
[b,a] = butter(2,8/33);  %wn=4/33
%b=[0.0928, 0.1857, 0.0928];
%a=[1, -0.9728, 0.3441];
mu=filtfilt(b,a,raw_estimated_mu);
if mu<=0
   estimated_mu=1e-4;
else
   estimated_mu=mu;
end
end