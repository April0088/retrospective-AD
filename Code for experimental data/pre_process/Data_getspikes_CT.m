% to load spike data
% edited by Guo M and Zheng C, 2021/5/17
clc
clear

file_video = 'Data_video_CT.mat';
for icon=1
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP
    end
     for ns =6:isession
       %% Load spikes data
        % Load spike firing data
        path_ns = path{ns};
        cd(path_ns);
        load(file_video);
        spikes_all={};
        TTList= 'TTList_dCA1_pyr.txt';
        if exist( 'TTList_dHPC_pyr.txt')
            TTList='TTList_dHPC_pyr.txt';
        end
        fid=fopen(TTList);
        if (fid == -1)
            warning([ 'Could not open tfile ' TTList]);
            continue
        else
            % read the file names from the t-file list
            TT0 = ReadFileList(TTList);
            numCells0 = length(TT0);
            if numCells0==1 && max(TT0{1}==-1)
                % no cells in ttlist
                numcells=0;
            else
                numcells=numCells0;
            end
        end
        for i=1:4
            cd([path_ns,'/session ',num2str(i)]);
            path0 = pwd;% current path
            NaFile = cell(1,numcells); % Store non existing file names here
            NaFile = NaFile(1,1:0); % what for
            S = loadSpikes(TT0,path0,NaFile);
            spikes=cell(numcells,1);
            spikes(:,1) = TT0;
            for nc=1:numcells
                if ~isa(S{nc},'ts') % Empty cell in this session
                    ts = 1e64; % use a single ridicilous time stamp if the cell is silent
                else
                    % Convert t-file data to timestamps in second?
                    ts = Data(S{nc}) / 10000;
                end
                spikes{nc,2} = ts;
            end
            
            %% find rat's current positions for spikes
            data_video = data_video_all{i};
            for nc=1:numcells
                ts = spikes{nc,2};
                Ind = GetSpikePosind(ts,data_video(:,1));
                spikes{nc,3} = data_video(Ind,2:6);  % pos_x, pos_y, pos_ang, vel(+), angle_vel(+/-)
            end
            spikes_all{i} = spikes;
        end
        %% Save data
        cd(path_ns);
        save(['Data_spikes.mat'],'spikes_all');
        fprintf(['=====  day %.3g done=====' '\n'], ns)
    end
end
%% 休息期间的spike
clc
clear

for icon=1
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP_day1
    end
     for ns =1:isession
        path_ns = path{ns};
        cd(path_ns);
        spikes_all={};
        TTList= 'TTList_dCA1_pyr.txt';
        if exist( 'TTList_dHPC_pyr.txt')
            TTList='TTList_dHPC_pyr.txt';
        end
        fid=fopen(TTList);
        if (fid == -1)
            warning([ 'Could not open tfile ' TTList]);
            continue
        else
            % read the file names from the t-file list
            TT0 = ReadFileList(TTList);
            numCells0 = length(TT0);
            if numCells0==1 && max(TT0{1}==-1)
                % no cells in ttlist
                numcells=0;
            else
                numcells=numCells0;
            end
        end
        for i=1:5
            cd([path_ns,'/sleep ',num2str(i)]);
            path0 = pwd;% current path
            NaFile = cell(1,numcells); % Store non existing file names here
            NaFile = NaFile(1,1:0); % what for
            S = loadSpikes(TT0,path0,NaFile);
            spikes=cell(numcells,1);
            spikes(:,1) = TT0;
            for nc=1:numcells
                if ~isa(S{nc},'ts') % Empty cell in this session
                    ts = 1e64; % use a single ridicilous time stamp if the cell is silent
                else
                    % Convert t-file data to timestamps in second?
                    ts = Data(S{nc}) / 10000;
                end
                spikes{nc,2} = ts;
            end
            spikes_all{i} = spikes;
        end
        % Save data
        cd(path_ns);
        save(['Data_spikes_awake_rest.mat'],'spikes_all');
        fprintf(['=====  day %.3g done=====' '\n'], ns)
    end
end
