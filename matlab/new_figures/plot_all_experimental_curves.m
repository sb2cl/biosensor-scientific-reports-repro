function plot_all_experimental_curves(fderMat,pluxMat,outDir)
% PLOT_ALL_EXPERIMENTAL_CURVES: new plotting utility, not an archived original.
% Input MAT files contain calibrated well-level MEFLcell (MEFL/Part).
% FdeR: MATLAB indices 72:108 inclusive. pLux: time_OD 360..480 min inclusive.
% NO re-calibration and NO strain-control subtraction at this plotting stage.
if nargin<1 || isempty(fderMat), fderMat='Data_pFdeR_Step1.mat'; end
if nargin<2 || isempty(pluxMat), pluxMat='Data_struct_pLux.mat'; end
if nargin<3 || isempty(outDir), outDir='figures_experimental'; end
if ~isfolder(outDir), mkdir(outDir); end
if isfile(fderMat)
    Q=load(fderMat,'datos_Exp_select');
    expList=Q.datos_Exp_select;
    figure('Color','w','Position',[60 60 1500 420]);
    for e=1:3
        subplot(1,3,e);hold on;
        names={};
        for s=1:2
            st=expList{e}.medios.strains(s);
            name=local_fder_name(st.Id);
            names{end+1}=name; %#ok<AGROW>
            local_plot_strain(st,72:108,lines(2),s,name);
        end
        title(sprintf('FdeR experiment %d',e));xlabel('Naringenin (\muM)');ylabel('GFP (MEFL/Part)');
        legend('Location','northwest');grid on;box off;
    end
    exportgraphics(gcf,fullfile(outDir,'FdeR_all_experiments.png'),'Resolution',230);
    print(gcf,fullfile(outDir,'FdeR_all_experiments.svg'),'-dsvg');
end
if isfile(pluxMat)
    Q=load(pluxMat,'Data');
    figure('Color','w','Position',[60 60 1900 460]);
    rbs={'B0030','B0032','B0034','J61100','J61101'};
    for e=1:5
        subplot(1,5,e);hold on;
        mask=Q.Data{e}.time_OD>=360 & Q.Data{e}.time_OD<=480;
        ix=find(mask);assert(~isempty(ix),'pLux 360-480 min window not found.');
        for s=1:2
            st=Q.Data{e}.medios.strains(s);
            if s==1,label='High copy';else,label='Low copy';end
            local_plot_strain(st,ix,lines(2),s,label);
        end
        title(sprintf('LuxR-pLux %s',rbs{e}));xlabel('AHL (nM)');ylabel('GFP (MEFL/Part)');
        legend('Location','best');grid on;box off;
    end
    exportgraphics(gcf,fullfile(outDir,'pLux_all_RBS_pairs.png'),'Resolution',230);
    print(gcf,fullfile(outDir,'pLux_all_RBS_pairs.svg'),'-dsvg');
end
fprintf('Experimental plots saved to %s\n',outDir);
end

function label=local_fder_name(id)
if contains(id,'R3R3'),label='R3R3';
elseif contains(id,'R4R3'),label='R4R3';
elseif contains(id,'R4R4'),label='R4R4';
elseif contains(id,'R3R4'),label='R3R4';
else,label=id;end
end

function local_plot_strain(st,ix,pal,s,label)
X=[];Y=[];lo=[];hi=[];
for k=1:numel(st.data)
    a=st.data(k);
    dose=str2double(a.Inducc);
    y=a.MEFLcell(ix,:);
    good=all(isfinite(y),1);
    if ~any(good),continue;end
    w=mean(y(:,good),1);
    X(end+1)=dose;Y(end+1)=median(w); %#ok<AGROW>
    q=prctile(w,[2.5 97.5]);lo(end+1)=q(1);hi(end+1)=q(2); %#ok<AGROW>
end
[X,order]=sort(X);Y=Y(order);lo=lo(order);hi=hi(order);
color=pal(s,:);
fill([X fliplr(X)],[lo fliplr(hi)],color,'EdgeColor','none','FaceAlpha',0.15,'HandleVisibility','off');
plot(X,Y,'-o','Color',color,'MarkerFaceColor',color,'MarkerSize',3,'LineWidth',1.5,'DisplayName',label);
end
