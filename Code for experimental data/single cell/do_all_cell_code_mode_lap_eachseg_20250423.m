%%
% 20240317: 以lap为单位研究ratemap质心的移动(以下block的变量即为lap的变量)
% 20250314：画Fig 1的例子。example_id 是挑选出的例子的id
% 20250423：在上一版本的基础上，加入com shift/field size的分析
close all
clear all
clc
cell_sign=0; % 线的例子图
color_sign = 0; % 有颜色的小山包例子图

for icon = 1:2
    if icon==1
        directories_CT_WT_day1
        mark='WT';color1=[27,128,188]/255;
        load('H:\group data_APP_WT\wt_cell_exm_ind_6lap_20250313.mat','ind_exm');
    else
        directories_CT_APP_day1
        mark='APP';color1=[159,0,0]/255;
        load('H:\group data_APP_WT\app_cell_exm_ind_6lap_20250313.mat','ind_exm');
    end
    
    file_input = 'Cells_segment_lap_ratemap_no_reverse_Vel5.mat';
    file_input2 = 'Cells_all_session_ratemap_no_reverse_Vel5.mat';
    com_nl_diff_all=cell(1,4); % 和每个session内第一个lap的质心相比的移动
    com_nl_diff2_all=cell(1,4); % 和all session质心相比的移动
    com_nl_all=cell(1,4);
    time_all=cell(1,4);
    size_all=cell(1,4); % place field size
    fig_dir = ['H:\group data_APP_WT\com_shift\',mark,'\'];
    fig_dir_sta='H:\group data_APP_WT\com_shift\statistic\';
    all_cell_n=[0,0,0,0];
    for ns = 1:isession
        path_ns = path{ns};
        cd(path_ns);
        if isempty(CSClist_CA1{ns})
            fprintf(['=====day %.3g do not have hippocampal cells=====' '\n'], ns)
            continue
        end
        load(file_input,'fieldProp_lap','fieldProp_eachsegment','Ratemap_lap_no_reverse','Ratemap_eachsegment_no_reverse','mapAxis');
        load(file_input2,'fieldProp_all_session');
        load('Data_trail_time.mat');
        com_block_ses={};
        for nseg=1:4
            nlim=5;% lap限制
            if size(fieldProp_lap{nseg},1)>nlim
                fieldProp_lap{nseg} = fieldProp_lap{nseg}(1:nlim,:);
            end
            com_nl=nan(nlim,size(fieldProp_lap{1},2));com_nl_diff=com_nl;
            time=nan(nlim,1);
            com_session=nan(1,size(fieldProp_lap{1},2)); % 每个session的质心
            size_session=nan(1,size(fieldProp_lap{1},2)); % 每个session的位置域大小
            nlap=min(nlim,size(fieldProp_lap{nseg},1));
            for ncell =  1:size(fieldProp_lap{1},2)
                if ~isempty(fieldProp_eachsegment{nseg}{ncell})
                    %com_session(ncell)=fieldProp_all_session{ncell}.x_COM;
                    com_session(ncell)=fieldProp_eachsegment{nseg}{ncell}.x_COM;
                    com_session(ncell)=wrapTo2Pi(com_session(ncell));
                    size_session(ncell)=fieldProp_eachsegment{nseg}{ncell}.size;
                else
                    com_session(ncell)=nan;
                    size_session(ncell)=nan;
                end
                for nl=1:nlap
                    if ~isempty(fieldProp_lap{nseg}{nl,ncell})
                        com_nl(nl,ncell)=fieldProp_lap{nseg}{nl,ncell}.x_COM;
                    else
                        com_nl(nl,ncell)=nan;
                    end
                end
                % 计算和第一次出现位置域的质心的差距（不是第一个lap，因为有的cell可能后面才出现位置域）
                temp = com_nl(:,ncell);
                if sum(isnan(temp)==0)>=2 %起码有两个lap有位置域质心
                    temp_diff = temp-temp(min(find(isnan(temp)==0)));
                    com_nl_diff(:,ncell) = wrapToPi(temp_diff);
                else
                    com_nl_diff([1:nlap],ncell) = nan(size(fieldProp_lap{nseg}(1:nlap,:),1),1);
                end
                %=================绘制ratemap图=====================%
                all_cell_n(nseg) = all_cell_n(nseg)+1; % 总的cell个数
                    if color_sign == 1
                        plot_com_shift
                        fig_name = ['Cell',num2str(all_cell_n(nseg)),'nseg',num2str(nseg),'_com_shift.png'];
                        saveas(gca,['H:\group data_APP_WT\cell_CT\cell_develop_color\',mark,'\example\',fig_name]);
                        fig_name = ['Cell',num2str(all_cell_n(nseg)),'nseg',num2str(nseg),'_com_shift.eps'];
                        saveas(gca,['H:\group data_APP_WT\cell_CT\cell_develop_color\',mark,'\example\',fig_name],'psc2');
                        
                        plot_ratemap_in_gray
                        if icon==1
                            xlim([2.5,5.5]);
                        else
                            xlim([2,5.2]);
                        end
                        title(['Cell ',num2str(ncell),' S',num2str(nseg)]);
                        fig_name = ['Cell',num2str(all_cell_n(nseg)),'nseg',num2str(nseg),'.png'];
                        saveas(gca,['H:\group data_APP_WT\cell_CT\cell_develop_color\',mark,'\example\',fig_name]);
                        fig_name = ['Cell',num2str(all_cell_n(nseg)),'nseg',num2str(nseg),'.eps'];
                        saveas(gca,['H:\group data_APP_WT\cell_CT\cell_develop_color\',mark,'\example\',fig_name],'psc2');
                        close all
                    end
            end
            com_nl_diff_all{nseg} = [com_nl_diff_all{nseg},com_nl_diff];
            com_nl_all{nseg} = [com_nl_all{nseg},com_nl];
            com_nl_diff2=wrapToPi(com_nl-com_session); % lap质心和 session质心的差值，称为com shfit
            com_nl_diff2_ses{nseg} =com_nl_diff2;
            com_nl_diff2_all{nseg} = [com_nl_diff2_all{nseg},com_nl_diff2];
            size_all{nseg} = [size_all{nseg},size_session];
        end
        save('com_shift_session_COM.mat','com_nl_diff2_ses'); % 保存lap质心到session质心的距离
    end
    %===========位置域com的变异性============%
    com_between_lap_diff_abs={};
    for nseg = 1:4
        temp = com_nl_diff2_all{nseg};
        temp_diff = abs(diff(temp,1));
        temp_diff = mod(temp_diff,pi);
        com_between_lap_diff_abs{nseg} = temp_diff;
    end
    if icon==1
        com_between_lap_diff_abs_wt = com_between_lap_diff_abs;
    else
        com_between_lap_diff_abs_app = com_between_lap_diff_abs;
    end
    
    
    %===========和session的质心相比，com shift的变化趋势============%
    temp=[];
    p_cell=nan(size(com_nl_diff2_all{1},2),1);
    slope=p_cell;
    r_cell=p_cell;
    Y=[1:nlim]';
    % 找到第一个session中出现com前移的cell
    for ncell = 1:size(com_nl_diff2_all{1},2)
        com_shift=com_nl_diff2_all{1}(:,ncell);
        ind0 = ~isnan(com_shift);
        com_shift=com_shift(ind0);
        y=Y(ind0);
        temp(ncell)=sum(~isnan(com_shift)); % 存在质心的lap个数
        
        if temp(ncell)<=2
            continue
        end
        x=com_shift;
        [b,~,~,~,stats]=regress(x,[ones(length(x),1),y]);
        [r,p]=corr(x,y);
        p_cell(ncell)=p;
        slope(ncell)=b(2);
        r_cell(ncell)=r;
    end
    ind_cell=find(slope<0);
    %     ind_cell=find(slope>=0);
    pro_ratio=length(ind_cell)/sum(~isnan(slope));  %session  1 前移的比例
    re_ratio=length(find(slope>=0))/sum(~isnan(slope)); %session  1 后移的比例
    
    com_nl_diff2_spss={};
    com_nl_diff2_spss_anova=cell(4,1);
    f1= figure('Position', [-300 10 200 1200]);
    f2= figure('Position', [-300 10 150 800]);
    spss_kw={};x0=[1:nlim];
    %com_diff_lim = 0.5*pi; % 质心移动的上限，过于大的去掉
    p=[]; F=[]; R2=[];
    com_diff_lim = [-1.2,1.6
        -1.6,1.6
        -1.6,0.6
        -1.6,1.6];
    
    for nseg=1:4
        % ind_cell_nan = find( abs(com_nl_diff2_all{nseg})>=com_diff_lim); % 不要的cell，质心移动大于上限的cell
        ind_cell_nan = find(com_nl_diff2_all{nseg}<= com_diff_lim(nseg,1) | com_nl_diff2_all{nseg}>= com_diff_lim(nseg,2));
        com_nl_diff2_all{nseg}(ind_cell_nan)=nan;
        % com_pro = com_nl_diff2_all{nseg}(:,ind_cell); % 仅仅用session1中出现质心前移的cell
        com_pro = com_nl_diff2_all{nseg};% 所有cell
        
        %========散点-拟合图=======%
        y = reshape(com_pro,size(com_pro,1)*size(com_pro,2),1);
        x = repmat([1:nlim],1,size(com_pro,2))';
        ind = find(~isnan(y)==1 & x<=nlim);
        y = y(ind);
        x = x(ind);
        [b,~,~,~,~]=regress(y,[ones(length(y),1),x]);% b(1)是截距，b（2）是斜率;stats(3)是显著性
        model = fitlm(x, y);  % 构建线性回归模型
        % 提取三个关键统计量
        R_squared = model.Rsquared.Ordinary;  % R平方值
        F_stat = model.anova.F(1);  % F统计量
        p_value = model.anova.pValue(1);  % 显著性p值
        
        p(nseg) = p_value; % 线性拟合的显著性
        F(nseg) = F_stat; % 线性拟合统计量
        R2(nseg) = R_squared; % R平方
        spss_kw{nseg} = [x,y]; % kw非参数检验
        figure(f1);
        subplot(4,1,nseg); hold on
        plot(x,y,'.','Color',color1);
        plot(x0,polyval([b(2),b(1)],x0),'LineWidth',1,'Color',color1);
        title({['p=',num2str(p(nseg))],['F(1,',num2str(length(y)-1-1),')=',num2str(F(nseg))],['R2=',num2str(R2(nseg))]});
        set(gca,'fontsize',15);
        ylabel('COM shift(rad)');
        xlabel('#Lap');xticks([1,nlim]);
        ylim([-1.5,2]);
        fig_name1=['质心移动-',mark,'-散点图'];
        
        %========折线图==========%
        mean_A = nanmean(com_pro,2)';
        a=reshape(com_pro,[size(com_pro,1)*size(com_pro,2),1]);
        a(isnan(a))=[];
        com_nl_diff2_spss{nseg} = [ones(length(a),1)*0,a];
        sd_A=[];
        for nl=1:length(mean_A)
            temp= com_pro(nl,:);
            temp(isnan(temp))=[];
            sd_A(1,nl) = nanstd(temp)/sqrt(length(temp));
            com_nl_diff2_spss_anova{nseg}=[com_nl_diff2_spss_anova{nseg};...
                [ones(length(com_pro),1)*nl,com_pro(nl,:)']];
        end
        com_nl_diff2_spss_anova{nseg}(isnan(com_nl_diff2_spss_anova{nseg}(:,2)),:)=[];
        
        mean_A(isnan(mean_A))=[];
        sd_A(isnan(sd_A))=[];
        figure(f2);
        subplot(4,1,nseg)
        hold on
        nlapins=length(mean_A);
        fig1 = fill([[1:nlapins], fliplr([1:nlapins])],[mean_A(1:end)-sd_A(1:end),fliplr(mean_A(1:end)+sd_A(1:end))],color1,'linestyle','none');
        
        set(fig1,'edgealpha',0,'facealpha',0.3)%设置透明度
        p1=plot([1:nlim],mean_A,'LineWidth',1.5,'Color',color1);
        plot([1:nlim],[1:nlim]*0,'k--');
        ylabel('COM shift(rad)');
        xlim([1,nlim]);xticks([1,nlim]);
        if nseg==1
            ylim([-0.2,0.4]); yticks([-0.2,0,0.2,0.4]);
        else
            ylim([-0.2,0.2]);yticks([-0.2,0,0.2]);
        end
        set(gca,'fontsize',10);
        xlabel('#Lap');
        fig_name2=['质心移动-',mark,'-折线图'];
    end
    saveas(f1,[fig_dir_sta,fig_name1,'.png']);
    saveas(f2,[fig_dir_sta,fig_name2,'.png']);
    saveas(f2,[fig_dir_sta,fig_name2,'.eps'],'psc2');
    %%
    %=========================com shift/place field size================================%
    ff1= figure('Position', [-300 10 200 1200]);
    ff2= figure('Position', [-300 10 150 800]);
    for nseg=1:4
        % ind_cell_nan = find( abs(com_nl_diff2_all{nseg})>=com_diff_lim); % 不要的cell，质心移动大于上限的cell
        ind_cell_nan = find(com_nl_diff2_all{nseg}<= com_diff_lim(nseg,1) | com_nl_diff2_all{nseg}>= com_diff_lim(nseg,2));
        com_nl_diff2_all{nseg}(ind_cell_nan)=nan;
        com_pro = com_nl_diff2_all{nseg};% 所有cell
        
        size_ses = size_all{nseg};
        com_nor = com_pro./size_ses;
        
        % 去掉位置域特别小的，会极大影响整体结果！
        ind_save = find(size_ses>0.6); % 0.6rad = 30cm
        com_nor = com_nor(:,ind_save);
        
        %========散点-拟合图=======%
        y = reshape(com_nor,size(com_nor,1)*size(com_nor,2),1);
        x = repmat([1:nlim],1,size(com_nor,2))';
        ind = find(~isnan(y)==1 & x<=nlim);
        y = y(ind);
        x = x(ind);
        [b,~,~,~,~]=regress(y,[ones(length(y),1),x]);% b(1)是截距，b（2）是斜率;stats(3)是显著性
        model = fitlm(x, y);  % 构建线性回归模型
        % 提取三个关键统计量
        R_squared = model.Rsquared.Ordinary;  % R平方值
        F_stat = model.anova.F(1);  % F统计量
        p_value = model.anova.pValue(1);  % 显著性p值
        
        p(nseg) = p_value; % 线性拟合的显著性
        F(nseg) = F_stat; % 线性拟合统计量
        R2(nseg) = R_squared; % R平方
        spss_kw{nseg} = [x,y]; % kw非参数检验
        figure(ff1);
        subplot(4,1,nseg); hold on
        plot(x,y,'.','Color',color1);
        plot(x0,polyval([b(2),b(1)],x0),'LineWidth',1,'Color',color1);
        title({['p=',num2str(p(nseg))],['F(1,',num2str(length(y)-1-1),')=',num2str(F(nseg))],['R2=',num2str(R2(nseg))]});
        set(gca,'fontsize',15);
        ylabel('COM shift(rad)');
        xlabel('#Lap');xticks([1,nlim]);
        ylim([-1.5,2]);
        fig_name1=['质心移动-',mark,'-散点图'];
        
        %========折线图==========%
        mean_A = nanmean(com_nor,2)';
        a=reshape(com_nor,[size(com_nor,1)*size(com_nor,2),1]);
        a(isnan(a))=[];
        com_nl_diff2_spss{nseg} = [ones(length(a),1)*0,a];
        sd_A=[];
        for nl=1:length(mean_A)
            temp= com_nor(nl,:);
            temp(isnan(temp))=[];
            sd_A(1,nl) = nanstd(temp)/sqrt(length(temp));
            com_nl_diff2_spss_anova{nseg}=[com_nl_diff2_spss_anova{nseg};...
                [ones(length(com_nor),1)*nl,com_nor(nl,:)']];
        end
        com_nl_diff2_spss_anova{nseg}(isnan(com_nl_diff2_spss_anova{nseg}(:,2)),:)=[];
        
        mean_A(isnan(mean_A))=[];
        sd_A(isnan(sd_A))=[];
        figure(ff2);
        subplot(4,1,nseg)
        hold on
        nlapins=length(mean_A);
        fig1 = fill([[1:nlapins], fliplr([1:nlapins])],[mean_A(1:end)-sd_A(1:end),fliplr(mean_A(1:end)+sd_A(1:end))],color1,'linestyle','none');
        
        set(fig1,'edgealpha',0,'facealpha',0.3)%设置透明度
        p1=plot([1:nlim],mean_A,'LineWidth',1.5,'Color',color1);
        plot([1:nlim],[1:nlim]*0,'k--');
        ylabel('Normalized COM shift');
        xlim([1,nlim]);xticks([1,nlim]);
        if nseg==1| nseg==2
            ylim([-0.1,0.2]); yticks([-0.1,0,0.1,0.2]);
        else
            ylim([-0.1,0.1]);yticks([-0.1,0,0.1]);
        end
        set(gca,'fontsize',10);
        xlabel('#Lap');
        fig_name2=['质心移动-',mark,'-折线图'];
    end
    
end
%% 比较质心的变异性
close all
SPSS_ALL_nseg={};
R=50;% 轨道半径。单位cm
for nseg = 1:4
    tempa = com_between_lap_diff_abs_wt{nseg}*R;
    tempb = com_between_lap_diff_abs_app{nseg}*R;
    mean_A=[];mean_B=[];SD_A=[];SD_B=[];SPSS_ALL=[];
    for nl=1:size(tempa,1)
        A = tempa(nl,:)'; A(isnan(A))=[];
        B = tempb(nl,:)'; B(isnan(B))=[];
        mean_A(nl) = nanmean(A);
        mean_B(nl) = nanmean(B);
        SD_A(nl,1) = nanstd(A)/sqrt(length(A));
        SD_B(nl,1) = nanstd(B)/sqrt(length(B));
        temp1 = [ones(length(A),1),ones(length(A),1)*nl,A];
        temp2 = [ones(length(B),1)*2,ones(length(B),1)*nl,B];
        SPSS_ALL=[SPSS_ALL;temp1;temp2];
    end
    SPSS_ALL_nseg{nseg} = SPSS_ALL;
    figure('Units','normalized','Position',[-0.5 0.2 0.15 0.25]);hold on
    color_s1=[27,128,188]/255;
    color_s2=[159,0,0]/255;
    h1 = errorbar([1:length(mean_A)],mean_A,SD_A,SD_A,'s-','LineWidth',0.8,'Color',color_s1);
    h1 = errorbar([1:length(mean_B)],mean_B,SD_B,SD_B,'s-','LineWidth',0.8,'Color',color_s2);
    xlim([0.5,4+0.5]);
    label={'WT','APP'};lhd = legend(label,'Location','Best');
    set(lhd,'Box', 'off');
    set(gca,'fontsize',15);
    ylim([0,75]);
    yticks([0:25:75]);
    ylabel('Com diff between lap(cm)');
    xlabel('Lap pair');
    set(gca,'xtick',[1:4]);
    set(gca,'xticklabel',{'1-2','2-3','3-4','4-5'});
end







