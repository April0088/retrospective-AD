%% cut theta phase
% histogram use all spike
% call the thetawindows_all_CT_v4_EEG_wn get all spikes' phase

clear

close all
sign_plot = 0;
phase_candidate = [0:10:350]; %切割theta周期的潜在相位（由于0相位等于360相位，因此这里只取了0相位）
color_lim=[0,0.3];
for icon = 2
    if icon == 1
        directories_CT_WT
        mark = 'WT';
    else
        directories_CT_APP %AD
        mark = 'APP';
    end

    Scores_input = 'BayesData_CT_allspike_amend_lap1.mat';
    file_output = ['data_thetaphase_all_candidate_6-12hz_amend.mat'];
     fig_out = ['H:\group data_APP_WT\',mark,'-lap1_amend\'];
    
    mkdir(fig_out);
    ttlist = ['TTList_dCA1_pyr.txt'];
    
    for ns =  1:isession
        path_ns = path{ns};
        cd(path_ns);
        disp(path_ns)
        csclist = CSClist_CA1{ns};
        
        if ~exist(Scores_input)
            continue
        else
            load([path{ns}  'Data_trail_time.mat'],'Ts_start_stop_all')
            load(Scores_input)
            for nseg = 1:4
                TS_running=Ts_start_stop_all{nseg};
                thetacycle = cell(length(phase_candidate),1);
                for nl = 1:length(TS_running) % %哪一圈？
                    lap_ts = scores{nseg}{nl,6};%解码对应的时间
                    lap_ang = scores{nseg}{nl,5};%位置（角度）
                    lap_pxn = scores{nseg}{nl,3};%解码位置（Pxn）
                    lap_pos = scores{nseg}{nl,5}(scores{nseg}{nl,4});%实际位置
                    lap_EEG = scores{nseg}{nl,11};%EEG数据
                    lap_EEG_ts = scores{nseg}{nl,10};%EEG时间
                    lap_theta = scores{nseg}{nl,18};%scores中的theta
                    lap_thetaphs = scores{nseg}{nl,21};%scores中的theta相位
                    lap_speed = scores{nseg}{nl,8}(1,:);
                    limit = TS_running(nl,:);% 运动时的时间
                    %% 用不同的相位切割theta
                    % 对应的时间点
                    for ii = 1:length(phase_candidate)
                        
                        data = -abs(lap_thetaphs-phase_candidate(ii));
%                         [~,I]=findpeaks(data,'MinPeakHeight',-5);
                         MinPeakHeight=-5;
                        I=findpeaks(data,MinPeakHeight);I=I.loc;
                        % 对应的位置
                        IND = [];
                        for i= 1:length(I)
                            [~,IND(i)] = min(abs(lap_ts - lap_EEG_ts(I(i))));
                        end
                        
                        thetacycle{ii,:}.ind{nl} = IND;% 全部的index
                        thetacycle{ii,:}.ts{nl} = lap_ts(IND); % 全部的时间点
                        thetacycle{ii,:}.EEG_ts{nl} = lap_EEG_ts(I); % 全部的EEG时间点
                        for i = 1:length(I)-1
                            thetacycle{ii,:}.cycle_ind{nl}(i,:) = [IND(i),IND(i+1)]; %每个theta周期开始和结束的index
                            thetacycle{ii,:}.cycle_ts{nl}(i,:) = [lap_ts(IND(i)),lap_ts(IND(i+1))];%每个theta周期开始和结束的时间点
                        end
                    end
                   
                    %====================================解码图===============================%
                    if sign_plot == 1 & nl==1
                        figure
                        set(gcf,'Position',[2 42 1438 500]);
                        imagesc(lap_ts,lap_ang,lap_pxn)
                        axis xy
                        hold on
                        plot(lap_ts,lap_pos,'--w','LineWidth',1.5) % 画运动轨迹
                        hold off
                        colormap jet
                        c=colorbar;
                        set(get(c,'label'),'string','Probability') % 给colorbar加上名字
                        %                         colorbar('Position',[0.91 0.7093,0.015,0.21])
                        caxis(color_lim)
                        xlim(limit)
                        set(gca,'xtick',limit);
                        set(gca,'xticklabel',round(limit-limit(1),2));% 横坐标
                        xlabel('Time(s)');
                        ylabel('Position(rad)');
                        set(gca,'fontsize',14);
                        fig_name=['Rat',num2str(Ind_Rat(ns)),' day',num2str(ns),' session',num2str(nseg),' Lap',num2str(nl)];
                        title(fig_name);
                        saveas(gcf,[fig_out,fig_name,'.png'])
                    end
                    %==================================================================================================%
                end
                thetacycle_candidate{nseg} = thetacycle;
                close all
            end
            save(file_output,'thetacycle_candidate','phase_candidate');
        end
    end
end

%% function
function [TSlimit, speed, speed_ang]= TSfind_laplimit(data_angle,Ang_RewardLoc_ontrack,lap_speed,lap_pos,lap_ts, nsegment,nlap)
% input:
% data_angle ---- from file named Data_angle_ontrack.mat
% Ang_RewardLoc_ontrack ---- from file named like date_CT_tracking.mat
% output:
% TSlimit ---- the start and the end timgstamp of one lap
% speed ---- raw speed from data_angle
% speed_ang ---- raw angle speed from data_angle
speed = data_angle{nsegment}{nlap}(:,3);% cm/s
speed_ang = data_angle{nsegment}{nlap}(:,4);% rad/s
ind_ts_start = max(find(lap_speed'>=10 & lap_pos<=Ang_RewardLoc_ontrack(1)));
ind_ts_end = max(find(lap_speed'>=10 & lap_pos<=Ang_RewardLoc_ontrack(18)));
TSlimit = [lap_ts(ind_ts_start), lap_ts(ind_ts_end)];
end