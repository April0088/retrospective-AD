% 每个session的ratemap解码自己。
% 解码器（ratemap）用速度限制5cm/s的；spike用全部的
clc
clear
minspikes = 1;
mincells = 1;
dt = .04;
step = .01;
peak0 = 1; % firing rate threshold to remove place cells

for icon = 1:2
    if icon == 1
        directories_CT_WT
        mark = 'WT';
    else
        directories_CT_APP %AD
        mark = 'APP';
    end
    
    TTList0 = ['TTList_dCA1_pyr.txt'];
    file_spike_input1 = 'Data_spikes.mat';  %使用所有spike
%     file_ratemap_vel0 = 'Cells_segment_lap_ratemap_no_reverse_Vel0.mat'; 
    file_spike_input2 = 'Cells_segment_lap_ratemap_no_reverse_Vel5.mat';  %spike限制速度为5的ratemap作为解码器
    
    file_video_input = 'Data_video_CT.mat';
%     file_output = strcat('BayesData_CT_allspike.mat');% 
    file_output = strcat('BayesData_CT_allspike_session.mat');% 
    
    for ns=1:isession  
        path_ns = path{ns};
        cd(path_ns);
        if isempty(CSClist_CA1{ns})
            fprintf(['=====day %.3g do not have hippocampal cells=====' '\n'], ns)
            continue
        end
        if exist( 'TTList_dHPC_pyr.txt')
            TTList='TTList_dHPC_pyr.txt';
        end
        Ncell = getnumberofcells_cz_v1(TTList0);
        trackdata_ns = trackdata{ns};
        if Ncell < 1
            continue
        end
        
        disp(pwd)
        load(file_video_input);
        S1 = load(file_spike_input1);  % used to get all spikes
        S2 = load(file_spike_input2);  % used to make the decoder
        load('Data_trail_time.mat')
        scores={};
        for nseg = 1:4
            data_video = data_video_all{nseg};
            Ts_start_stop = Ts_start_stop_all{nseg};
            spikes = S1.spikes_all{nseg};% 第二列是时间
            Ratemap_session_vel = S2.Ratemap_eachsegment_no_reverse{nseg};
            
            % Remove the place cells whose peak firing rate<1Hz in all laps
            spikes_1Hz_time={};
            peak_all = max(Ratemap_session_vel); % use S2 for detecting
            ind = find(peak_all >= peak0);
            spikes_1Hz_time= spikes(ind,2); % spike的时间
            Ratemap_session_vel = Ratemap_session_vel(:,ind);
            
            %  session内部自己解码自己
            tic;
            [scores_session] = decodewindows_CT_APPWT(Ts_start_stop,spikes_1Hz_time,Ratemap_session_vel,mincells,minspikes,data_video,[dt,step]);
            scores{nseg} = scores_session;
            toc;
        end
        save(file_output,'scores');
        cd ../
        clearvars scores Ratemap_session_vel spikes Ts_start_stop
    end
end

