function plot_fder_posterior_ensemble(posteriorMat,outDir,Ndraw)
% PLOT_FDER_POSTERIOR_ENSEMBLE - new figure and optional full-draw CSV.
% Requires archived MATLAB model functions + frozen posterior Xs/cfg.
% No VBMC fitting is performed; 11-dose ODE simulations may take time.
if nargin<1 || isempty(posteriorMat)
    posteriorMat='Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat';
end
if nargin<2 || isempty(outDir),outDir='figures_posterior';end
if nargin<3 || isempty(Ndraw),Ndraw=12;end
if ~isfolder(outDir),mkdir(outDir);end
S=load(posteriorMat,'Xs','cfg');Xs=S.Xs;cfg=S.cfg;
Ndraw=min(Ndraw,size(Xs,1));
rng(20260921,'twister');ix=randperm(size(Xs,1),Ndraw);
experiments=[1,1,2,2];designs={'R4R3','R3R3','R4R3','R4R4'};
T=table;
figure('Color','w','Position',[80 70 1500 1100]);
for b=1:4
    subplot(2,2,b);hold on;
    e=experiments(b);design=designs{b};
    curves=[];doses=[];
    for i=1:Ndraw
        [di,yi]=simulate_fder_final_window_curve(Xs(ix(i),:),cfg,e,design,true);
        if isempty(doses),doses=di;end
        curves(:,i)=yi; %#ok<AGROW>
        n=numel(di);
        row=table(repmat(e,n,1),repmat(string(design),n,1), ...
            repmat(ix(i),n,1),di,yi, ...
            'VariableNames',{'Experiment','Design','PosteriorDraw','Dose_uM','MEFL_per_Part'});
        T=[T;row]; %#ok<AGROW>
    end
    % Faded RGB is portable across MATLAB versions; fill uses transparency.
    for i=1:Ndraw,plot(doses,curves(:,i),'Color',[0.77 0.85 0.9],'LineWidth',0.8,'HandleVisibility','off');end
    if Ndraw>=20
        ci=prctile(curves,[2.5 97.5],2);
        fill([doses;flipud(doses)],[ci(:,1);flipud(ci(:,2))],[0.2 0.46 0.68], ...
            'FaceAlpha',0.16,'EdgeColor','none','DisplayName','Pointwise 95% of subset');
    elseif Ndraw>1
        low=min(curves,[],2);high=max(curves,[],2);
        fill([doses;flipud(doses)],[low;flipud(high)],[0.2 0.46 0.68], ...
            'FaceAlpha',0.13,'EdgeColor','none','DisplayName','Range of illustrated draws');
    end
    plot(doses,median(curves,2),'Color',[0.05 0.34 0.58], ...
         'LineWidth',2.5,'DisplayName','Median of shown draws');
    xlabel('Naringenin (\muM)');ylabel('GFP (MEFL/Part)');
    title(sprintf('Experiment %d, %s',e,design));grid on;box off;legend('Location','best');
end
writetable(T,fullfile(outDir,'FdeR_final_model_posterior_curves.csv'));
exportgraphics(gcf,fullfile(outDir,'FdeR_final_model_posterior_ensemble.png'),'Resolution',230);
print(gcf,fullfile(outDir,'FdeR_final_model_posterior_ensemble.svg'),'-dsvg');
fprintf('Saved complete ODE curves from %d selected posterior parameter draws.\n',Ndraw);
end
