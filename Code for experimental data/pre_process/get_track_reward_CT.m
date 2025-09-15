clear all
for icon = 2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
    end
    for ns = 4:isession
        close all
        path_ns = path{ns};
        cd(path_ns);
        disp(path_ns)
        %===========根据当天实际轨迹寻找CT的奖励点===============%
        file_in = 'Data_video_CT.mat';
        load(file_in);
        x = data_video_all{1,4}(:,2);
        y = data_video_all{1,4}(:,3);
        ang = data_video_all{1,4}(:,4);
        plot(x,y)
        [xc,yc] = ginput(2);
        reward_ang=[];
        ind1 = find(abs(xc(1)-x)<1 & abs(yc(1)-y)<1);
        reward_ang(1) = mod(circMean(ang(ind1)),2*pi);
        ind2 = find(abs(xc(2)-x)<1 & abs(yc(2)-y)<1);
        reward_ang(2) = mod(circMean(ang(ind2)),2*pi);
        save('Reward_Ang.mat','reward_ang');
    end
end
%% 汇总
clear all
for icon = 1:2
    if icon == 1
        directories_CT_WT_day1
        mark = 'WT';
    else
        directories_CT_APP_day1 %AD
        mark = 'APP';
    end
    file_out0 = ['Reward_Ang_all_',mark,'.mat'];
    file_out = ['H:\group data_APP_WT\behavior\',file_out0];
    reward_ang_all=[];
    nbin = 15; % 把轨道划分为多少个bin
    bin_size = 2*pi/nbin; % 一个bin是多大角度
    for ns = 1:isession
        close all
        path_ns = path{ns};
        cd(path_ns);
        disp(path_ns)
        %===========根据当天实际轨迹寻找CT的奖励点===============%
        file_in = 'Reward_Ang.mat';
        load(file_in);
        reward_ang_all = [reward_ang_all;reward_ang];
        
        rewardloc=[];
%         ==========当天的位置bin划分=================================%

        temp1=[];temp2=[];
        for bin = 1:nbin
            temp1(bin,1)=reward_ang(1,2)+bin*bin_size-bin_size/2;
            temp2(bin,1)=reward_ang(1,2)-bin*bin_size+bin_size/2;
        end
        temp = [sort(temp2);temp1];
        temp = temp(find(temp<=2*pi & temp>=0));
        Ang_bin=[];
        Ang_bin(:,1) = temp;
        for bin = 1:nbin-1
            Ang_bin(bin,2) = Ang_bin(bin+1,1);
        end
        Ang_bin(nbin,2) = Ang_bin(1,1);
        
        rewardloc(1,2) = find(reward_ang(1,2)>Ang_bin(:,1) & reward_ang(1,2)<Ang_bin(:,2));
        temp = find(reward_ang(1,1)>Ang_bin(:,1) & reward_ang(1,1)<Ang_bin(:,2));
        if isempty(temp)
            rewardloc(1,1) = nbin;
        else
            rewardloc(1,1) = temp;
        end
        save('Reward_Ang.mat','Ang_bin','nbin','-append');
        Ang_bin_all{ns} = Ang_bin;
    end
    save(file_out,'reward_ang_all','Ang_bin_all','nbin');
end
