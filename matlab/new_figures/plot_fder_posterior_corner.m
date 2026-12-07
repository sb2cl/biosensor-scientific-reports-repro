function plot_fder_posterior_corner(posteriorMat,outDir)
% PLOT_FDER_POSTERIOR_CORNER - new read-only plotting script for all 11D.
% Physical posterior draws Xs from frozen model; no VBMC rerun.
if nargin<1 || isempty(posteriorMat)
    posteriorMat='Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat';
end
if nargin<2 || isempty(outDir),outDir='figures_posterior';end
if ~isfolder(outDir),mkdir(outDir);end
S=load(posteriorMat,'Xs');X=S.Xs;
assert(size(X,2)==11,'Expected 11 physical parameters.');
names={'etaTF','kG_R3','KNar','beta x10^4','nNar','KI_TF', ...
       'gammaTF','rho0 x10^4','B1','B2','cK2'};
X(:,4)=1e4*X(:,4);X(:,8)=1e4*X(:,8);
rng(20260921,'twister');iPlot=randperm(size(X,1),min(1600,size(X,1)));
C=corrcoef(X);N=11;
figure('Color','w','Position',[40 40 2100 2100]);
for i=1:N
    for j=1:N
        subplot(N,N,(i-1)*N+j);hold on;
        if i<j
            text(0.5,0.5,sprintf('r=%+.2f',C(i,j)),'Units','normalized', ...
                'HorizontalAlignment','center','FontSize',7);
            axis off;
        elseif i==j
            histogram(X(:,j),34,'Normalization','pdf','EdgeColor','none');
            xline(median(X(:,j)),'k--','LineWidth',1);
        else
            scatter(X(iPlot,j),X(iPlot,i),3,[0.15 0.45 0.7],'filled', ...
                'MarkerFaceAlpha',0.08,'MarkerEdgeAlpha',0.08);
            plot(median(X(:,j)),median(X(:,i)),'k+','MarkerSize',5);
        end
        set(gca,'FontSize',6);
        if i~=N,set(gca,'XTickLabel',[]);else,xlabel(names{j},'FontSize',7);end
        if j~=1,set(gca,'YTickLabel',[]);elseif i>1,ylabel(names{i},'FontSize',7);end
    end
end
print(gcf,fullfile(outDir,'FdeR_posterior_corner_all_11.png'),'-dpng','-r185');
print(gcf,fullfile(outDir,'FdeR_posterior_corner_all_11.svg'),'-dsvg');
fprintf('Posterior corner saved, %d draws, 11 physical parameters.\n',size(X,1));
end
