% to load event timestamps
% edited by Guo M and Zheng C, 2021/5/28
clc
clear

file_video = 'Data_video_CT.mat';
TTList= 'TTList_dCA1_pyr.txt';
for icon=1
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP
    end
    
    for ns = 6:isession
        path_ns = path{ns};
        cd([path_ns]);
        
        file = 'Events.nev';
        file_save = 'Events_lengthen.nev'; % 在原始的时间戳基础上，往前延长五秒钟。
        
        fieldSelection(1) = 1; % Timestamps
        fieldSelection(2) = 0; % Event IDs
        fieldSelection(3) = 0; % TTLs
        fieldSelection(4) = 0; % Extras
        fieldSelection(5) = 1;  % Event Strings
        
        % Do we return header 1 = Yes, 0 = No.
        extractHeader = 1;
        % 5 different extraction modes, see help file for Nlx2MatEV
        extractMode = 1; % Extract all data
        modeArray = 1;
        [TimeStamps, EventStrings, Header] = Nlx2MatEV(file, fieldSelection, extractHeader,extractMode, modeArray );
        TimeStamps = TimeStamps ./ 1000000;
        open EventStrings
       
        % settings: NEED to check!!!
        Ind_begin = [4,5,8,9,12,13,16,17];
        
        TimeStamps_L = TimeStamps(Ind_begin); 
        TimeStamps_L([1,3,5,7]) = TimeStamps_L([1,3,5,7])-time0;% begin session 延长3秒
        TimeStamps(Ind_begin) = TimeStamps_L; % 赋值回原始time stamps
        TimeStamps_L = TimeStamps_L.*1000000; 
        EventStrings_L = EventStrings(Ind_begin);
        Mat2NlxEV(file_save, 0, 1, [],fieldSelection, TimeStamps_L,EventStrings_L, Header); % 输出延长后的时间戳

       %% match timestamps with each event
       % settings: NEED to check!!!
        Ind_begin = [4,5;8,9;12,13;16,17];
        Ind_sleep = [2 3;6,7;10,11;14,15;18,19];
        
        duration_begin = 11*60;  % 大约十分钟，一般比十分钟长十几秒，所以这里按照11分钟算
        duration_sleep = 10*60;  % 10mins
        
        % get time stamps for each session
        Ts_begin = TimeStamps(Ind_begin);
        Ts_sleep = TimeStamps(Ind_sleep);
        
        % fix the time stamps based on the duration
        dt = diff(Ts_begin');
        ind = find(dt>duration_begin);
        Ts_begin(ind,2) = Ts_begin(ind,1)+duration_begin;
        
        dt = diff(Ts_sleep');
        ind = find(dt>duration_sleep);
        Ts_sleep(ind,2) = Ts_sleep(ind,1)+duration_sleep;
        
        save('Data_eventTS.mat','Ts_begin','Ts_sleep','duration_begin','duration_sleep');
    end
end

