%% 前瞻性spike和回顾性spike的占比
%(前瞻性定义为大于disa和小于disb的spike，回顾性相反)
close all
clc
clear all
TTList0= 'TTList_dCA1_pyr.txt';
file_spike = 'Data_spikes.mat';
file_video = 'Data_video_CT.mat';
file_trail_time = 'Data_trail_time.mat';
fig_dir='H:\group data_APP_WT\com_shift\statistic\'; %存图位置
file_com = 'Cells_segment_lap_ratemap_no_reverse_Vel5.mat';%这个名字是速度限制为0的ratemap
for icon = 1:2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
        color1 = [27,128,188]/255;
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
        color1 = [159,0,0]/255;
    end
    ratio_retro_all=cell(1,4);
    ratio_pro_all=cell(1,4);
    for ns = 1:isession
        path_ns = path{ns};
        cd(path_ns);
        if isempty(CSClist_CA1{ns})
            fprintf(['=====day %.3g do not have hippocampal cells=====' '\n'], ns)
            continue
        end
        load(file_spike,'spikes_all');
        load(file_video);
        load(file_com,'fieldProp_eachsegment','fieldProp_lap');
        load('com_shift_session_COM.mat','com_nl_diff2_ses');
        load(file_trail_time);
        n_retro_pro =  {};
        ratio_retro_pro =  {};
        ratio_retro =  {};
        ratio_pro ={};
        pro_retro =  {};
        spikes = spikes_all{1};
        for nc = 1:size(spikes,1)
            for nseg = 1:4
                for nl = 1:5
                    n_retro_pro{nc,nseg}(nl,1) =  nan;
                    n_retro_pro{nc,nseg}(nl,2) = nan;
                    ratio_retro_pro{nc,nseg}(nl,1) =  nan;
                    ratio_retro_pro{nc,nseg}(nl,2) =  nan;
                    ratio_retro{nseg}(nl,nc) = nan;
                    ratio_pro{nseg}(nl,nc) = nan;
                end
            end
        end
        for nseg=1:4
            spikes = spikes_all{nseg};
            data_video = data_video_all{nseg};
            Ts_start_stop = Ts_start_stop_all{nseg};
            fieldProp = fieldProp_eachsegment{nseg};
            video_t = data_video(:,1);
            video_x = data_video(:,4);
            
            for nc = 1:size(spikes,1)
                t = spikes{nc,2};
                x = spikes{nc,3}(:,3);
                if isempty(fieldProp{nc}) % 没有spike，没有特征，则跳过
                    continue
                end
                % 把质心shift到pi
                com = fieldProp{nc}(1).x_COM;% fieldProp{nc}(1).;x_peak
                shift_diff = pi-com;
                x_shift = x+shift_diff;
                % 接下来找到范围在【disa，disb】以及【-disb，-disa】的spike
                disa0 = 0.02*2;
                disa = disa0; 
                disb = 0.5*pi;
                for nl = 1:min(5,length(Ts_start_stop))
                    if isempty(fieldProp_lap{nseg}{nl,nc})||abs(com_nl_diff2_ses{nseg}(nl,nc))>disb
                        continue
                    end
                    
                    ind0 = find(t>=Ts_start_stop(nl,1) & t<=Ts_start_stop(nl,2));
                    x_lap = x_shift(ind0); t_lap = t(ind0);
                    if length(x_lap)<2 %spike太少就跳过
                        continue
                    end
                    
                    x_dis = x_lap-pi;
                    n_retro_pro{nc,nseg}(nl,1) = length(find((x_dis)>disa & (x_dis)<disb)); % 晚于com放电的，代表回顾性
                    n_retro_pro{nc,nseg}(nl,2) = length(find((x_dis)<-disa & (x_dis)>-disb)); % 早于com放电的，代表前瞻性

                    n_sum = length(find((x_dis)>-disb & (x_dis)<disb));
                    
                    ratio_retro_pro{nc,nseg}(nl,1) = n_retro_pro{nc,nseg}(nl,1)/n_sum;
                    ratio_retro_pro{nc,nseg}(nl,2) = n_retro_pro{nc,nseg}(nl,2)/n_sum;
                    
                    ratio_retro{nseg}(nl,nc) = n_retro_pro{nc,nseg}(nl,1)/n_sum;
                    ratio_pro{nseg}(nl,nc) = n_retro_pro{nc,nseg}(nl,2)/n_sum;
                end
            end
            ratio_retro_all{nseg} = [ratio_retro_all{nseg},ratio_retro{nseg}];
            ratio_pro_all{nseg} = [ratio_pro_all{nseg},ratio_pro{nseg}];
        end
    end
    %%
     %===========每个cell的retrospective spike的减少速率============%
     nC = size(ratio_retro_all{1}, 2);
     [p_cell, slope, r_cell,temp] = deal(repmat({nan(nC, 1)}, 1, 4)); % 同时初始化多个变量
     nlim=5;
     Y=[1:nlim]';
     for nseg=1:4
         seg_data = ratio_retro_all{nseg}; 
         for ncell = 1:nC
             retro = seg_data(:,ncell); ;
             ind0 = ~isnan(retro);
             retro=retro(ind0);
             y=Y(ind0);
             temp{nseg}(ncell,1)=sum(~isnan(retro)); % 存在质心的lap个数
             
             if temp{nseg}(ncell)<=2
                 continue
             end
             x=retro;
             [b,~,~,~,stats]=regress(x,[ones(length(x),1),y]);
             [r,p]=corr(x,y);
             p_cell{nseg}(ncell)=p;
             slope{nseg}(ncell)=b(2);
             r_cell{nseg}(ncell)=r;
         end
     end
     slope_retro = slope;
     p_retro = p_cell;
     %===========每个cell的prospective spike的增加速率============%
     [p_cell, slope, r_cell,temp] = deal(repmat({nan(nC, 1)}, 1, 4)); % 同时初始化多个变量
     nlim=5;
     Y=[1:nlim]';
     for nseg=1:4
         seg_data = ratio_pro_all{nseg}; 
         for ncell = 1:nC
             retro = seg_data(:,ncell); ;
             ind0 = ~isnan(retro);
             retro=retro(ind0);
             y=Y(ind0);
             temp{nseg}(ncell,1)=sum(~isnan(retro)); % 存在质心的lap个数
             
             if temp{nseg}(ncell)<=2
                 continue
             end
             x=retro;
             [b,~,~,~,stats]=regress(x,[ones(length(x),1),y]);
             [r,p]=corr(x,y);
             p_cell{nseg}(ncell)=p;
             slope{nseg}(ncell)=b(2);
             r_cell{nseg}(ncell)=r;
         end
     end
     slope_pro = slope;
     p_pro = p_cell;
     
     if icon==1
         slope_pro_wt = slope_pro;
         p_pro_wt = p_pro;
         slope_retro_wt = slope_retro;
         p_retro_wt = p_retro;
     else
         slope_pro_app = slope_pro;
         p_pro_app = p_pro;
         slope_retro_app = slope_retro;
         p_retro_app = p_retro;
     end
    %
    xlim0={[30,70],[30,70];[30,70],[30,70],};
    code_type={'retrospective','prospectiv'};
    for aa=1:2
        f1= figure('Position', [-300 10 200 1200]);
        f2= figure('Position', [-300 10 200 1200]);
        spss_kw={};x0=[1:5];
        p=[]; F=[]; R2=[];
        for nseg=1:4
            if aa==1
                temp = ratio_retro_all{nseg};
                title_label=['回顾性spike的百分比'];
            else
                temp = ratio_pro_all{nseg};
                title_label=['前瞻性spike的百分比'];
            end
            %========散点-拟合图=======%
            y = reshape(temp,size(temp,1)*size(temp,2),1);
            x = repmat([1:5],1,size(temp,2))';
            ind = find(~isnan(y)==1);
            y = y(ind);
            x = x(ind);
            [b,~,~,~,~]=regress(y,[ones(length(y),1),x]);% b(1)是截距，b（2）是斜率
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
            ylabel('Percentage');
            xlabel('#Lap');
            ylim([0,1]);
            fig_name1=[mark,'-',code_type{aa},'-散点图'];
            
            
            %========折线图==========%
            nlapins=5;
            mean_A=[]; mean_B=[];
            sd_A=[]; sd_B=[];
            for nl = 1:nlapins
                a = temp(nl,:)*100;
                a(isnan(a))=[];b(isnan(b))=[];
                mean_A(1,nl) = mean(a);
                sd_A(1,nl) = nanstd(a)/sqrt(length(a));
            end
            figure(f2);
            subplot(4,1,nseg);        hold on
            fig1 = fill([[1:nlapins], fliplr([1:nlapins])],[mean_A(1:end)-sd_A(1:end),fliplr(mean_A(1:end)+sd_A(1:end))],color1,'linestyle','none');
            set(fig1,'edgealpha',0,'facealpha',0.3)%设置透明度
            p1=plot([1:nlapins],mean_A,'LineWidth',1.5,'Color',color1);
           
%             yticks([1,3,5,7]); % 纵坐标上下颠倒
%             yticklabels([8,6,4,2]);
            ylim(xlim0{icon,aa});xlim([1,5]);xticks([1,3,5]);
            yticks([xlim0{icon,aa}(1),50,xlim0{icon,aa}(2)]);
            %title({title_label,['Session',num2str(nseg)]});
            ylabel('Percentage');
            xlabel('#Lap');
            set(gca,'fontsize',15);
            plot([50,50],[0,8],'k--');
            fig_name2=[mark,'-',code_type{aa},'-折线图'];
        end
%         saveas(f1,[fig_dir,fig_name1,'.png']);
%         saveas(f2,[fig_dir,fig_name2,'.png']);
%         saveas(f2,[fig_dir,fig_name2,'.eps'],'psc2');
    end
end

for nseg = 1:4
    a  =  slope_pro_wt{nseg};
    b  =  slope_pro_app{nseg};
    inda = find(p_retro_wt{nseg}<1 & a>-0.5);
    indb = find(p_retro_app{nseg}<1 & b>-0.5);
    a = a(inda); b = b(indb);
    % a(isnan(a))=[]; b(isnan(b))=[];
    
    mean_A(1,nseg) = nanmean(a);
    mean_B(1,nseg) = nanmean(b);
    SD_A(1,nseg) = std(a)/sqrt(length(a));
    SD_B(1,nseg) = std(b)/sqrt(length(b));    
end
figure('Units','normalized','Position',[-0.5 0.2 0.22 0.28]);
hold on
color_s1='b';
color_s2='r';
h1 = errorbar([1:length(mean_A)],mean_A,SD_A,SD_A,'s-','LineWidth',1.5,'Color',color_s1);
h1 = errorbar([1:length(mean_B)],mean_B,SD_B,SD_B,'s-','LineWidth',1.5,'Color',color_s2);
xlim([0.5,4+0.5])
set(gca,'fontsize',15);
ylabel('Slope Pro');xlabel('#Session');


for nseg = 1:4
    a  =  slope_retro_wt{nseg};
    b  =  slope_retro_app{nseg};
    a(isnan(a))=[]; b(isnan(b))=[];
    
    mean_A(1,nseg) = nanmean(a);
    mean_B(1,nseg) = nanmean(b);
    SD_A(1,nseg) = std(a)/sqrt(length(a));
    SD_B(1,nseg) = std(b)/sqrt(length(b));    
end
figure('Units','normalized','Position',[-0.5 0.2 0.22 0.28]);
hold on
color_s1='b';
color_s2='r';
h1 = errorbar([1:length(mean_A)],mean_A,SD_A,SD_A,'s-','LineWidth',1.5,'Color',color_s1);
h1 = errorbar([1:length(mean_B)],mean_B,SD_B,SD_B,'s-','LineWidth',1.5,'Color',color_s2);
xlim([0.5,4+0.5])
set(gca,'fontsize',15);
ylabel('Slope Pro');xlabel('#Session');



