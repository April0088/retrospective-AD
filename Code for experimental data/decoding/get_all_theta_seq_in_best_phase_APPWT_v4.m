% 计算最好的切割相位下的theta seq质量
% 修改为用"每天"解码误差最大的相位去切。
% 得到的数据v1，是用解码误差最大相位切的；v2是用仅筛选正的解码误差后最大的相位切的；v3是在v1的基础上手动挪后30°切的

clear
close all
clc

file_dir = ['H:\group data_APP_WT\decode\'];
for icon = 1:2
    if icon == 1
        directories_CT_WT
        mark = 'WT';
        A_start=1;
    else
        directories_CT_APP %AD
        mark = 'APP';
        A_start=1;
    end
    ncells = 1;nspkikes = 2;nanbin_lim = 2;
    peak0 = 1;
    
    file_input1 = 'BayesData_CT_allspike_amend_lap1.mat';% not remove <1Hz cells
    file_input2 = 'data_thetaphase_decoding_error.mat';
    file_output =  ['all_theta_cycle_info_decoding_error_cut_nc',num2str(ncells),'_spk',num2str(nspkikes),...
    '_nanLIM',num2str(nanbin_lim),'.mat']; % 20241229,进一步降低了筛选标准
    fig_out = ['H:\group data_APP_WT\decode\',mark,'\mean seq-all lap','\'];
    
    
    file_input3 = 'Data_spikes.mat'; % spike信息
    file_input4 = 'Cells_segment_lap_ratemap_no_reverse_Vel5.mat';  % ratemap信息
    file_video = 'Data_video_CT.mat';
    file_trail_time='Data_trail_time.mat';
     for ns = 1:isession
        path_ns = path{ns};
        cd(path_ns);
        disp(path_ns)
        if ~exist(file_input1)
            continue
        end        
        load(file_input1)
        load(file_input2)
        S = load(file_input3);
        load(file_input4);
        load(file_video);
        load(file_trail_time);
        fprintf(1,'input file:\n%s\n%s\n%s\n%s\n%s\n',file_input1,file_input2,file_input3,file_video)
          
        theta_good_info_all = {}; % 质量较好的seq（筛选了spike，cell数量，非空bin的数量，运动方向等）
        theta_info_all_cycle = {}; % 无筛选的全部theta周期
        
        for nseg = 1:4
            scores_seg=scores{nseg};
            TS_running=Ts_start_stop_all{nseg};
            Ratemap = Ratemap_eachsegment_no_reverse{nseg}; % session 解码器; 需要判断cell峰值放电率是否大于1
            t=data_video_all{nseg}(:,1);
            vel=data_video_all{nseg}(:,5);% velocity
            vel_ang=data_video_all{nseg}(:,6);% angle velocity
            thetacycle = {};
            theta_info = {};
            thetagood = {};
            ind_ok={};
            for nl = 1:length(TS_running)
                lap_ts = scores_seg{nl,6};
                lap_pxn = scores_seg{nl,3};
                lap_bin = scores_seg{nl,4};
                lap_thetaPha = scores_seg{nl,21}; % theta相位.
                lap_eeg_ts = scores_seg{nl,10};
                ind_nl = find(t>=TS_running(nl,1) & t<=TS_running(nl,2));
                lap_linvel = vel(ind_nl);
                lap_angvel = vel_ang(ind_nl);
                lap_ts_vel = t(ind_nl);
                lg = movdirection(lap_bin);
                mapAxis = scores_seg{nl,5};     
                
                IND = ind_phase{nseg,nl}{ind_mean_th};
                thetacycle.ind{nl} = IND;% 解码误差最大的相位bin时取到的index
                thetacycle.ts{nl} = lap_ts(IND); % 全部的时间点
                % thetacycle.EEG_ts{nl} = lap_EEG_ts(I); % 全部的EEG时间点
                for i = 1:length(IND)-1
                    thetacycle.cycle_ind{nl}(i,:) = [IND(i),IND(i+1)]; %每个theta周期开始和结束的index
                    thetacycle.cycle_ts{nl}(i,:) = [lap_ts(IND(i)),lap_ts(IND(i+1))];%每个theta周期开始和结束的时间点
                end
                
                % find theta cycle on running
                ind_ok{1,nl} = find(thetacycle.cycle_ts{nl}(:,1)>TS_running(nl,1) &...
                    thetacycle.cycle_ts{nl}(:,2)<TS_running(nl,2));
                % find speed on running
                ind_tsv = find(lap_ts_vel>=TS_running(nl,1) & ...
                    lap_ts_vel<=TS_running(nl,2));
                m_runspeed(nl) = mean(lap_linvel(ind_tsv));
                sem_runspeed(nl) = std(lap_linvel(ind_tsv))/sqrt(length(ind_tsv));
                % 实际用到的运动过程中theta
                theta_info{nl}(:,1) = num2cell(ind_ok{1,nl});
                % theta cycle持续时间
                theta_info{nl}(:,2) = num2cell(thetacycle.cycle_ts{nl}(ind_ok{1,nl},2)...
                    -thetacycle.cycle_ts{nl}(ind_ok{1,nl},1));
                % theta cycle 开始和结束对应的时间
                theta_info{nl}(:,3) = num2cell(thetacycle.cycle_ts{nl}(ind_ok{1,nl},:),2);
                % theta cycle 开始和结束对应的时间的bin
                theta_info{nl}(:,4) = num2cell(thetacycle.cycle_ind{nl}(ind_ok{1,nl},:),2); % 对不同解码参数使用 ....*10-1,2)
                % 计算每个theta周期的spike个数和cell个数
                spikes = S.spikes_all{nseg};
                spk = [];
                ac = [];
                sp = [];
                peak_all = max(Ratemap);
                ind = find(peak_all >= peak0);
                if isempty(ind)
                    continue
                end
                spikes = spikes(ind,:);
                for cyclenum = 1:length(ind_ok{1,nl})
                    t_thc = theta_info{nl}{cyclenum,3}; % theta cycle time
                    for n=1:size(spikes,1)
                        ind_sp=find(spikes{n,2}>=t_thc(1) & spikes{n,2}<=t_thc(2)); % 寻找每个cell落在这个theta cycle的spike的个数
                        sp(n,cyclenum)=length(ind_sp);
                    end
                    spk(1,cyclenum)=sum(sp(:,cyclenum));
                    ind_ac=find(sp(:,cyclenum)~=0);
                    ac(1,cyclenum)=length(ind_ac);
                end
                theta_info{nl}(:,5) = num2cell(ac);% theta cycle的cell数
                theta_info{nl}(:,6) = num2cell(spk);% theta cycle的spike数
                
                % 找到每个theta cycle动物的实际位置bin和每个cycle的pxn，以及sequence重心
                xbins = scores_seg{nl,5};
                nonancol = [];
                if isempty(ind_ok{1,nl})
                    continue
                else
                    for ncycle = 1:length(ind_ok{1,nl})
                        ind_thc = theta_info{nl}{ncycle,4};
                        ts_thc = theta_info{nl}{ncycle,3};
                        
                        % 每个theta cycle动物的实际位置bin
                        theta_info{nl}{ncycle,7} = lap_bin(ind_thc(1):ind_thc(2));
                        
                        % 每个cycle的pxn
                        Pxn_ncycle = lap_pxn(:,ind_thc(1):ind_thc(2));
                        theta_info{nl}{ncycle,8} = Pxn_ncycle;
                        
                        % 每个cycle的theta相位
                        % 修改了pxn对应的相位（之前用的是两个时间点区间内的平均值，导致整体相位偏移了20-30°,就是下面注释的那一小段）
                        ind_pxn = ind_thc(1):ind_thc(2);
                        thetaPha=[];
                        for i = 1:length(ind_pxn)                            
                            [~,ind_eeg] = min(abs(lap_eeg_ts-lap_ts(ind_pxn(i))));
                            thetaPha(i) = lap_thetaPha(ind_eeg); 
                        end

                        theta_info{nl}{ncycle,9} = thetaPha;
                        
                        % 每个cycle的运动方向
                        if isempty(find(lg(ind_thc(1):ind_thc(2))==-1))
                            theta_info{nl}{ncycle,10} = 1;
                        else
                            theta_info{nl}{ncycle,10} = -1;
                        end
                        
                        [ts_v,cycle_lvel,cycle_avel] = get_thetacycle_vel(lap_ts_vel,lap_linvel,lap_angvel,ts_thc);
                        theta_info{nl}{ncycle,11} = cycle_lvel; %seq内的速度
                        theta_info{nl}{ncycle,12} = cycle_avel; %seq内的角速度
                        theta_info{nl}{ncycle,13} = nseg; % %这个seq属于第几个session
                        theta_info{nl}{ncycle,14} = centroid_line(Pxn_ncycle,mapAxis);%概率质心的位置，形成了一个轨迹
                        theta_info{nl}{ncycle,15} = nl; %这个seq属于第几个lap
                        theta_info{nl}{ncycle,16} = ns; %这个seq属于第几天
                        % 计算每个cycle长度和nan列数的差
                        bin2use = find(~isnan(sum(Pxn_ncycle)));
                        nonancol(ncycle) = length(bin2use);
                    end
                    
                    ac = [theta_info{nl}{:,5}];
                    spk =  [theta_info{nl}{:,6}];      
                    thetaind=[];

                    thetaind = find([theta_info{nl}{:,2}]>=0.08 & [theta_info{nl}{:,2}]<=0.19...时间长度在80ms到200ms之间
                        & ac>=ncells&spk>=nspkikes ...
                        & nonancol>=nanbin_lim);% 解码图中非空的时间4个bin以上
                    
                    if isempty(thetagood)
                        thetagood = theta_info{nl}(thetaind,:);
                    else
                        thetagood = [thetagood;theta_info{nl}(thetaind,:)];
                    end
                end
                theta_info_all_cycle =  [theta_info_all_cycle;theta_info{nl}]; % 所有的theta cycle，没有进行任何筛选的
            end
            theta_good_info_all =  [theta_good_info_all;thetagood];%质量好的seq的特征
        end
        % | 1  |     2     |      3    |        4       |   5  |   6   |       7        |     8     |     9   |   10  |  11  |  12  | 13 |   14
        % |编号|周期持续时长|开始结束时间|开始和结束时间bin|cell数|spike数|动物的实际位置bin|解码概率pxn|theta相位|运动方向|线速度|角速度|nseg|质心位置|nlap|nday

        save(file_output,...
            'theta_good_info_all','theta_info_all_cycle')
    end
end
