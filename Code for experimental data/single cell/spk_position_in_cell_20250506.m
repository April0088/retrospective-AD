%% 画热图，分布图等
% spike_t的数据构成：[real_pos,cell_com,cell_peak_pos,cell_id,t,thetaphase(ind_eeg)',nses0,nlap0,nseq0]
% 上述数据来自code: spkphase_in_seq_v2.m
close all
clc
clear
for icon = 1:2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
        A_start=1;
        color0='b';
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
        A_start=1;
        color0='r';
    end

    file_in = 'spk_phase_in_all_seq_decoding_error_v3.mat';
    file_out = 'phase_pos_distr_cell_nlap_shift10.mat'; % lap com
    file_theta_max =  'data_thetaphase_decoding_error.mat';
    
    fig_out_dir = ['H:\group data_APP_WT\phase_pos_distri_cell\',mark,'\'];    
    for ns =1:isession
        path_ns = path{ns};
        cd(path_ns);
        if exist(file_in)==0
            continue
        end
        spike_t_all=[];rat_all=[];seq_id_all=[]; phase_cut=[];
        load(file_in,'spike_t_nseg','spike_t');
        load(file_theta_max,'ind_mean_th','phase_candidate');
        phase_cut0 = phase_candidate(ind_mean_th);
        
        
        spike_t_all = [spike_t_all;spike_t];
        rat_all = [rat_all;ones(size(spike_t,1),1)*ns];
        phase_cut = [phase_cut;ones(size(spike_t,1),1)*phase_cut0]; % 用于切seq的相位
        
        pos_bin = pi/32;
        % 相对位置
        pos_diff = wrapToPi(spike_t_all(:,1)-spike_t_all(:,3));% 负数是在动物身前，正数是在动物身后
        spike_t_all(:,10)=icon;
        % 相对相位
        phase_diff_from_start = rad2deg(wrapTo2Pi(deg2rad(spike_t_all(:,6))-deg2rad(phase_cut))); % 每个spike的相位和这个seq起始相位的差值
        
        phase_part = [0:360/72:360]; % theta phasef
        position_part = [-pi:2*pi/180:pi];
        position_part_cm = position_part/(2*pi)*314 ;
        position_distribution={};
        ind_ahead = find(position_part_cm>5 & position_part_cm<25);% 头前方
        ind_phase_late = find(phase_part>240 & phase_part<360); % 相位后期
        
        ind_behind = find(position_part_cm<-5 & position_part_cm>-25);% 头后方
        ind_phase_early = find(phase_part>=0 & phase_part<120); % 相位前期
        
        % 时间段按session划分
        nlap=8;
        xedges=phase_part;
        yedges=position_part;
        spk_pxn_sum_ses={};d_s_ses={};
        for nseg=1:4
            ind_nc=0;d_s_all=[];
            for nc = 1:max(spike_t_all(:,4))
                ind = find(spike_t_all(:,7)==nseg & spike_t_all(:,8)<=nlap & spike_t_all(:,4)==nc);
                spk_pxn_sum_ses{1,nseg}(nc,1) = nan;
                spk_pxn_sum_ses{1,nseg}(nc,2) = nan;
                if isempty(ind)
                    continue
                end
                x = phase_diff_from_start(ind);
                y = pos_diff(ind);
                d = hist2d_v2([x],[y],'probability',xedges,yedges);
                
                d_s= smooth2a(d,2,4);
                ind_nc = ind_nc+1;
                d_s_all(:,:,ind_nc) = d_s;
                
                a = d_s(ind_ahead,ind_phase_late); % 相位后期，位置在前方的概率
                aa = d_s(ind_behind,ind_phase_early);
                spk_pxn_sum_ses{1,nseg}(nc,1) = sum(sum(a)); %概率和
                spk_pxn_sum_ses{1,nseg}(nc,2) = sum(sum(aa)); %概率和
            end
            d_s_ses{nseg} = d_s_all;
        end
        
        % 时间段按lap划分
        spk_pxn_sum_lap={}; d_s_lap = {};
        for nseg=1:4
            for nl=1:nlap
                ind_nc=0;d_s_all=[];
                for nc = 1:max(spike_t_all(:,4))
                    ind = find(spike_t_all(:,7)==nseg & spike_t_all(:,8)==nl & spike_t_all(:,4)==nc);
                    spk_pxn_sum_lap{nl,nseg}(nc,1) = nan;
                    spk_pxn_sum_lap{nl,nseg}(nc,2) = nan;
                    if length(ind)<=10
                        continue
                    end
                    x = phase_diff_from_start(ind);
                    y = pos_diff(ind);
                    %                     d = hist2d_v2([x;x+360],[y;y],'probability',[xedges,xedges+360],yedges);
                    d = hist2d_v2([x],[y],'probability',xedges,yedges);
                    
                    d_s= smooth2a(d,2,4);
                    ind_nc = ind_nc+1;
                    d_s_all(:,:,ind_nc) = d_s;
                    
                    a = d_s(ind_ahead,ind_phase_late); % 相位后期，位置在前方的概率
                    aa = d_s(ind_behind,ind_phase_early);
                    spk_pxn_sum_lap{nl,nseg}(ind_nc,1) = sum(sum(a));  %相位后期，位置在前方的概率和
                    spk_pxn_sum_lap{nl,nseg}(ind_nc,2) = sum(sum(aa)); %相位前期，位置在后方的概率和
                end
                d_s_lap{nl,nseg} = d_s_all;
            end
        end
        save(file_out,'spk_pxn_sum_ses','spk_pxn_sum_lap','d_s_lap','d_s_ses','xedges','position_part','position_part_cm',...
            'ind_ahead','ind_behind','phase_part');
    end
end

%% stack all cells' data
close all
clc
clear
file_in = 'phase_pos_distr_cell_nlap_shift10.mat';
file_out = 'H:\group data_APP_WT\spk_phase_in_seq_nlap_shift10.mat';
for icon=1:2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
    end
    
    spk_pxn_sum_ses_all=cell(1,4); d_s_ses_all = cell(1,4);
    spk_pxn_sum_nl_all=cell(8,4);  d_s_lap_all = cell(8,4);
    
    fig_out_dir = ['H:\group data_APP_WT\phase_pos_distri_cell\',mark,'\'];
    
    nlim=5;
    for ns =1:isession
        path_ns = path{ns};
        cd(path_ns);
        if exist(file_in)==0
            continue
        end
        load(file_in)
        for nseg = 1:4
            spk_pxn_sum_ses_all{nseg} = [spk_pxn_sum_ses_all{nseg};spk_pxn_sum_ses{nseg}];
            d_s_ses_all{nseg} = cat(3,d_s_ses_all{nseg},d_s_ses{nseg});
            
            for nl =1:nlim
                spk_pxn_sum_nl_all{nl,nseg} = [spk_pxn_sum_nl_all{nl,nseg};spk_pxn_sum_lap{nl,nseg}];
                if isempty(d_s_lap{nl,nseg})
                    continue
                end
                d_s_lap_all{nl,nseg} = cat(3,d_s_lap_all{nl,nseg},d_s_lap{nl,nseg});
            end
        end
    end
    
    %================画叠加的热图======================%
    Y_lim=[10,40];
    pos_start_ahead=5;   pos_end_ahead=35;
    pos_start_behind=13; pos_end_behind=40;
    
    ind_ahead = find(position_part_cm<-pos_start_ahead & position_part_cm>-pos_end_ahead );% 头前方
    ind_behind = find(position_part_cm<pos_end_behind  & position_part_cm>pos_start_behind );% 头后方
    
    ind_early_phase = find(xedges<120);
    ind_late_phase = find(xedges>=240 & xedges<360);
    
    xx = xedges; % 横坐标
    nl0 = figure('position',[-1200,200,1000,500]);
    nl00 = figure('position',[-1200,200,450,250]);
    nl000 = figure('position',[-1200,200,450,250]);
    nll=0;
    d_mean_all={};
    for nseg = 1:4
        for nl=1:nlim
            nll = nll+1;
            d_mean = nanmean(d_s_lap_all{nl,nseg},3);
            d_mean_all{nseg,nl} = d_mean;
            if isnan(d_mean)
                continue
            end
            
            % 画完整的
            figure(nl0)
            subplot(4,nlim,nll)
            %imagesc(xx(1:72),position_part_cm(1:180),d_mean,[0,0.0013]);
            imagesc(position_part_cm(1:180),xx(1:72),d_mean',[0,0.0013]);
            axis xy;colormap hot
            xlim([-40,40]);xticks([-40,0,40]);
            set(gca,'ytick',[0,175,355]);
            set(gca,'yticklabel',[0,180,360]); % 让横坐标显示为-180到180
            set(gca,'fontsize',11);
            %ylabel('Raletive position of place cell(cm)');
            %xlabel('Relative theta phase');
            
            % 只画用于统计的上下部分
            figure(nl00)
            subplot(4,nlim,nll)
            if icon==1
                color_lim=[0,0.0013];
            else
                color_lim=[0.0002,0.0014];
            end
            %imagesc(xx(ind_late_phase),position_part_cm(ind_ahead),d_mean(ind_ahead,ind_late_phase),color_lim);
            imagesc(position_part_cm(ind_ahead),xx(ind_late_phase),d_mean(ind_ahead,ind_late_phase)',color_lim);
            axis xy;colormap hot
            
            xlim([-pos_end_ahead,-pos_start_ahead]);%yticks(Y_lim);
            xticks([]);
            set(gca,'ytick',[240,355]);
            set(gca,'yticklabel',[240,360]); % 让横坐标显示为-180到180
            set(gca,'fontsize',11);
            
            figure(nl000)
            subplot(4,nlim,nll)
            if icon==1
                color_lim=[0,0.00038];
            else
                color_lim=[0,0.00035];
            end
            %imagesc(xx(ind_early_phase),position_part_cm(ind_behind),d_mean(ind_behind,ind_early_phase),color_lim);
            imagesc(position_part_cm(ind_behind),xx(ind_early_phase),d_mean(ind_behind,ind_early_phase)',color_lim);
            axis xy;colormap hot
            xlim([pos_start_behind,pos_end_behind-1]);%yticks(Y_lim);
            xticks([]);
            set(gca,'ytick',[0,115]);
            set(gca,'yticklabel',[0,120]); % 让横坐标显示为-180到180
            set(gca,'fontsize',11);
        end
        fig_name=[mark,'_Session',num2str(nseg)];
        %         saveas(nl0,[fig_out_dir,fig_name,'.png']);
        %         fig_name=[mark,'_Session',num2str(nseg),'_分上下',ver];
        %         saveas(nl00,[fig_out_dir,fig_name,'.png']);
    end
    figure(nl0);colorbar('position',[0.92,0.11,0.01,0.8]);
    figure(nl00);colorbar('position',[0.92,0.11,0.01,0.8]);
    figure(nl000);colorbar('position',[0.92,0.11,0.01,0.8]);
    
    %======================================%
    pos_lim = 5;
    phase_lim = 180;
    spk_pxn_sum_nl_v2={}; % 这个里面放mean
    spk_pxn_sum_nl_v3={}; % 这个里面放sum
    for i = 1:length(pos_lim)
        for ii = 1:length(phase_lim)
            ind_ahead = find(position_part_cm<-pos_start_ahead & position_part_cm>-pos_lim(i));% 头前方
            ind_phase_late = find(phase_part>phase_lim(ii) & phase_part<360); % 相位后期
            ind_behind = find(position_part_cm>pos_start_behind & position_part_cm<pos_lim(i));% 头后方
            ind_phase_early = find(phase_part>=0 & phase_part<360-phase_lim(ii)); % 相位前期
            for nseg=1:4
                for nl=1:nlim
                    for nc = 1:size(d_s_lap_all{nl,nseg},3)
                        d_s = d_s_lap_all{nl,nseg}(:,:,nc);
                        a = d_s(ind_ahead,ind_phase_late); % 相位后期，位置在前方的概率
                        aa = d_s(ind_behind,ind_phase_early);
                        spk_pxn_sum_nl_v3{i,ii}{nl,nseg}(nc,1) = sum(sum(a));  %相位后期，位置在前方的概率和
                        spk_pxn_sum_nl_v3{i,ii}{nl,nseg}(nc,2) = sum(sum(aa)); %相位前期，位置在后方的概率和
                    end
                end
            end
        end
    end
    
    if icon==1
        spk_pxn_sum_ses_WT = spk_pxn_sum_ses_all;
        spk_pxn_sum_nl_WT = spk_pxn_sum_nl_all;
        spk_pxn_sum_nl_v2_WT = spk_pxn_sum_nl_v2;
        spk_pxn_sum_nl_v3_WT = spk_pxn_sum_nl_v3;
        %         d_mean_wt = d_mean_all;
    else
        spk_pxn_sum_ses_APP = spk_pxn_sum_ses_all;
        spk_pxn_sum_nl_APP = spk_pxn_sum_nl_all;
        spk_pxn_sum_nl_v2_APP = spk_pxn_sum_nl_v2;
        spk_pxn_sum_nl_v3_APP = spk_pxn_sum_nl_v3;
        %         d_mean_app = d_mean_all;
    end
end
mkdir('H:\group data_APP_WT\cell_spike_prob\decoding-error_shift10\')
save('H:\group data_APP_WT\cell_spike_prob\decoding-error_shift10\cell_spk_prob_data.mat');
%% 画统计图
load('H:\group data_APP_WT\cell_spike_prob\decoding-error_shift10\cell_spk_prob_data.mat');
close all
title12={'WT','APP'};
color1=[27,128,188]/255;
color2=[159,0,0]/255;
fig_dir = 'H:\group data_APP_WT\cell_spike_prob\decoding-error_shift10\';
load('H:\group data_APP_WT\cell_spike_prob\decoding-error_shift10\cell_spk_prob_data.mat');
k=1; mark='before';
%  k=2; mark='after';

for i = 1
    for ii =1 
        f0=figure('Units','normalized','Position',[-0.8 0.2 0.65 0.2]);
        f1=figure('Units','normalized','Position',[-0.9 0.2 0.8 0.28]);
        SPSS_nseg = {};
        p_wt=[]; p_app=[];% 线性回归的显著性
        R2_wt=[]; R2_app=[];
        F_wt=[]; F_app=[];
        for nseg=1:4
            mean_A=[];mean_B=[];sem_A=[];sem_B=[];SPSS_ALL=[];
            for nl=1:nlim
                A = spk_pxn_sum_nl_v3_WT{i,ii}{nl,nseg}(:,k); % 1 是before，2 是after
                B = spk_pxn_sum_nl_v3_APP{i,ii}{nl,nseg}(:,k);
                mean_A(1,nl) = nanmean(A);
                mean_B(1,nl) = nanmean(B);
                sem_A(1,nl) = nanstd(A)/sqrt(length(A));
                sem_B(1,nl) = nanstd(B)/sqrt(length(B));
                SPSS=[[ones(length(A),1),ones(length(A),1)*nl,A];[[ones(length(B),1)*2,ones(length(B),1)*nl,B]]];
                SPSS_ALL = [SPSS_ALL;SPSS];
            end
            SPSS_nseg{nseg} = SPSS_ALL;
            figure(f0);            subplot(1,4,nseg);
            hold on
            nlapins=length(mean_A);
            fig1 = fill([[1:nlapins], fliplr([1:nlapins])],[mean_A(1:end)-sem_A(1:end),fliplr(mean_A(1:end)+sem_A(1:end))],color1,'linestyle','none');
            set(fig1,'edgealpha',0,'facealpha',0.3)%设置透明度
            h1=plot(mean_A,'LineWidth',1.5,'Color',color1);
            fig1 = fill([[1:nlapins], fliplr([1:nlapins])],[mean_B(1:end)-sem_B(1:end),fliplr(mean_B(1:end)+sem_B(1:end))],color2,'linestyle','none');
            set(fig1,'edgealpha',0,'facealpha',0.3)%设置透明度
            h2=plot(mean_B,'LineWidth',1.5,'Color',color2);
            set(gca,'xtick',[1:length(mean_A)]);
            xlim([0.5,length(mean_A)+0.5]);xticks([1,3,5]);
            %lhd = legend([h1 h2],title12,'Location','best');
            %set(lhd,'Box', 'off')
            xlabel('#Lap');ylabel('Probability');
            set(gca,'fontsize',15);
            %title([{['位置范围',num2str(pos_start),'-',num2str(pos_lim(i)),'cm']},{['相位范围',num2str(phase_lim(ii)),'-360']}]);
            if k==1
                ylim([0,0.17]); % before
                yticks([0,0.05,0.10,0.15]);
            else
                ylim([0,0.1]); % after
            end
            
            %===================线性拟合====================%
            ind_wt = find(SPSS_ALL(:,1)==1);
            x_wt = SPSS_ALL(ind_wt,2);
            y_wt = SPSS_ALL(ind_wt,3);
            [b,~,~,~,stats]=regress(y_wt,[ones(length(y_wt),1),x_wt]);% b(1)是截距，b（2）是斜率;stats(3)是显著性
            model = fitlm(x_wt, y_wt);  % 构建线性回归模型
            % 提取三个关键统计量
            R_squared = model.Rsquared.Ordinary;  % R平方值
            F_stat = model.anova.F(1);  % F统计量
            p_value = model.anova.pValue(1);  % 显著性p值
            p_wt(nseg) = p_value; % 线性拟合的显著性
            R2_wt(nseg) = R_squared; % R平方，代表线性拟合的可解释性
            F_wt(nseg) = F_stat; %相关系数
            
            
            ind_app = find(SPSS_ALL(:,1)==2);
            x_app = SPSS_ALL(ind_app,2);
            y_app = SPSS_ALL(ind_app,3);
            [b,~,~,~,stats]=regress(y_app,[ones(length(y_app),1),x_app]);% b(1)是截距，b（2）是斜率;stats(3)是显著性
            model = fitlm(x_app, y_app);  % 构建线性回归模型
            % 提取三个关键统计量
            R_squared = model.Rsquared.Ordinary;  % R平方值
            F_stat = model.anova.F(1);  % F统计量
            p_value = model.anova.pValue(1);  % 显著性p值
            p_app(nseg) = p_value; % 线性拟合的显著性
            R2_app(nseg) = R_squared; % R平方，代表线性拟合的可解释性
            F_app(nseg) = F_stat; %相关系数
            
            % 这个图只写统计量
            figure(f1);subplot(1,4,nseg);
            title({['p_w=',num2str(p_wt(nseg))],['F_w(1,',num2str(length(y_wt)-1-1),')=',num2str(F_wt(nseg))],['R2_w=',num2str(R2_wt(nseg))],...
                ['p_a=',num2str(p_app(nseg))],['F_a(1,',num2str(length(y_app)-1-1),')=',num2str(F_app(nseg))],['R2_a=',num2str(R2_app(nseg))]});
            set(gca,'fontsize',15);
            
            if nseg==1  % session 1  把两个组合并起来做统计线性拟合
                x = [x_wt;x_app];
                y = [y_wt;y_app];
                [b,~,~,~,stats]=regress(y,[ones(length(y),1),x]);% b(1)是截距，b（2）是斜率;stats(3)是显著性
                model = fitlm(x, y);  % 构建线性回归模型
                % 提取三个关键统计量
                R_squared = model.Rsquared.Ordinary;  % R平方值
                F_stat = model.anova.F(1);  % F统计量
                p_value = model.anova.pValue(1);  % 显著性p值
                p_all(nseg) = p_value; % 线性拟合的显著性
                R2_all(nseg) = R_squared; % R平方，代表线性拟合的可解释性
                F_all(nseg) = F_stat; %相关系数
                [['p=',num2str(p_all(nseg))],[' F(1,',num2str(length(y)-1-1),')=',num2str(F_all(nseg))],[' R2=',num2str(R2_all(nseg))]]
            end
        end
        saveas(gca,[fig_dir,mark,num2str(i),'-',num2str(ii),'.png']);
    end
end
%% 绘制每个单独的cell在每个lap内的spike分布
close all
clc
clear
file_in = 'phase_pos_distr_cell_nlap_shift7.mat';
for icon=1:2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
    end
    fig_out_dir = ['H:\group data_APP_WT\phase_pos_distri_cell\',mark,'\single cell_shift7\'];
    mkdir(fig_out_dir);
    for ns =1:isession
        path_ns = path{ns};
        cd(path_ns);
        if exist(file_in)==0
            continue
        end
        load(file_in);
        xx = xedges-180;
        for nseg = 1:4
            for nl = 1:8
                for nc = 1:size(d_s_lap{nl,nseg},3)
                    d_mean = d_s_lap{nl,nseg}(:,:,nc);
                    nl0 = figure('position',[-300,250,300,350]);
                    figure(nl0)
                    imagesc(xx,position_part_cm,d_mean,[0,0.002]);axis xy;colormap jet
                    ylim([-40,40]);
                    ylabel('Raletive distance(cm)');
                    xlabel('Relative theta phase');
                    set(gca,'fontsize',11);
                    xticks([-180,0,180]);
                    fig_name=['rat',num2str(ns),'_REALnc',num2str(nc),'_Session',num2str(nseg),'_nl',num2str(nl),'_1cycle'];
                    saveas(nl0,[fig_out_dir,fig_name,'.png'])
                end
                close all
            end
        end
    end
end

