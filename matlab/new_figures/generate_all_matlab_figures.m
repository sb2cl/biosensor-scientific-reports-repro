function generate_all_matlab_figures(inputDir,outputDir,Ndraw)
% Generate author-review SI figures in MATLAB from the original calibrated MAT.
% New wrapper. No fit. Requires MATLAB + scientific toolboxes.
if nargin<1 || isempty(inputDir),inputDir='private_data';end
if nargin<2 || isempty(outputDir),outputDir=fullfile('outputs','private','matlab');end
if nargin<3 || isempty(Ndraw),Ndraw=12;end
if ~isfolder(outputDir),mkdir(outputDir);end
fder=fullfile(inputDir,'Data_pFdeR_Step1.mat');
plux=fullfile(inputDir,'Data_struct_pLux.mat');
post=fullfile(inputDir,'Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat');
plot_all_experimental_curves(fder,plux,fullfile(outputDir,'experimental'));
plot_fder_posterior_corner(post,fullfile(outputDir,'corner'));
plot_fder_posterior_ensemble(post,fullfile(outputDir,'ensemble'),Ndraw);
fprintf('MATLAB figure series generated under %s\n',outputDir);
end
