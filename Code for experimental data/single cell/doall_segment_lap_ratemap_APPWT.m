% 去掉反着跑的时候的spike，仅保留顺时针的
% 20230613：为APP-WT的圆轨范式设计的rate map,包括每个session的，以及每个lap的
clc
clear

TTList0= 'TTList_dCA1_pyr.txt';
file_spike = 'Data_spikes.mat';
file_video = 'Data_video_CT.mat';
file_trail_time = 'Data_trail_time.mat';
for icon=1
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP
    end
    % limit the posang_ontrack with running speed > vel_threshold
    vel_threshold =5; % cm/s  %重要！！ 若不想加速度限制，要改为0
    file_output = strcat('Cells_segment_lap_ratemap_no_reverse_Vel',num2str(vel_threshold),'.mat');
    for ns = 1:isession
        path_ns = path{ns};
        cd(path_ns);
        if isempty(CSClist_CA1{ns})
            fprintf(['=====day %.3g do not have hippocampal cells=====' '\n'], ns)
            continue
        end
        load(file_spike);
        load(file_video);
        load(file_trail_time);
        if exist( 'TTList_dHPC_pyr.txt')
            TTList0='TTList_dHPC_pyr.txt';
        else
            TTList0= 'TTList_dCA1_pyr.txt';
        end
        Ratemap_eachsegment_no_reverse={};
        Ratemap_lap_no_reverse={};
        for i=1:4
            spikes0 = spikes_all{i};
            data_video = data_video_all{i};
            Ts_start_stop = Ts_start_stop_all{i};
            spikes=[];
            Ncell = getnumberofcells_cz_v1(TTList0);
            
            [Ratemap_eachsegment_no_reverse0,Ratemap_lap_no_reverse0,spikes,mapAxis] = ratemap_segment_lap_APPWT(spikes0,vel_threshold,data_video,Ts_start_stop);
            Ratemap_eachsegment_no_reverse{i}=Ratemap_eachsegment_no_reverse0;
            Ratemap_lap_no_reverse{i} = Ratemap_lap_no_reverse0';
        end
        
        save(file_output,'TTList0','Ncell','Ratemap_eachsegment_no_reverse','Ratemap_lap_no_reverse','mapAxis');
        %% calculate the place fields
        p.minNumBins = 3;
        % Bins with rate at p.fieldTreshold * peak rate and higher will be
        % considered as part of a place field
        % Actually, these parameters are not used- see peakAll variable at approximately line 429, which is
        % set to 1 Hz
        p.fieldTreshold = 0.1;
        % Lowest field rate in Hz.
        p.lowestFieldRate = 1;
        peak_all = 0.5;
        
        % place field for each session
        nFields_eachsegment = {};
        fieldProp_eachsegment = {};
        % place field for single lap
        nFields_lap = {};
        fieldProp_lap = {};
        
        for nseg=1:length(Ratemap_eachsegment_no_reverse)
            ratemap = Ratemap_eachsegment_no_reverse{nseg};
            if ~isempty(ratemap)
                for nc = 1:Ncell
                    ratemap_nc = ratemap(:,nc);
                    [nFields,fieldProp] = placefield_circ_CZ(ratemap_nc,p,mapAxis,peak_all);
                    nFields_eachsegment{nseg}(1,nc) = nFields;
                    fieldProp_eachsegment{nseg}{1,nc} = fieldProp;
                end
            end
            
            for nl=1:length(Ratemap_lap_no_reverse{nseg})
                ratemap = Ratemap_lap_no_reverse{nseg}{nl};
                if ~isempty(ratemap)
                    for nc = 1:Ncell
                        ratemap_nc = ratemap(:,nc);
                        [nFields,fieldProp] = placefield_circ_CZ(ratemap_nc,p,mapAxis,peak_all);
                        nFields_lap{nseg}(nl,nc) = nFields;
                        fieldProp_lap{nseg}{nl,nc} = fieldProp;
                    end
                end
            end
        end
        
        save(file_output,'p','peak_all','nFields_eachsegment','fieldProp_eachsegment',...
            'nFields_lap','fieldProp_lap','-append');
        fprintf(['===== day %.3g done=====' '\n'], ns)
    end
end