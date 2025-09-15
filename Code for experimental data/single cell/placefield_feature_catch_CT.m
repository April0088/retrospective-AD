% 把所有cell特征放一块，做统计

clear
nsegment = 4;
file_outall = ('H:\group data_APP_WT\cell_CT\cell_feature_CT_day1.mat');
file_input = 'Cells_segment_lap_ratemap_no_reverse_Vel5.mat'
fileOut_day='cell_feature.mat';
for icon=2
    if icon==1
        directories_CT_WT_day1
    else
        directories_CT_APP_day1
    end
    
    Ncell_all=[];
    pfFeature_seg_allday={};
    temp = cell(1,25);
    pfFeature_lap_allday{1,1}=temp;pfFeature_lap_allday{2,1}=temp;pfFeature_lap_allday{3,1}=temp;pfFeature_lap_allday{4,1}=temp;
    for ns = 1:isession
        cd(path{ns})
        fprintf(['=====day %.3g start=====' '\n'], ns)
        load(file_input);
        pfFeature_seg = {};
        pfFeature_lap = {};
        Ncell_all(ns,1) = Ncell;
        for nc = 1:Ncell
            %% each segment feature
            for nseg = 1:nsegment
                %================================  segment  =============================================%
                if ~isempty(fieldProp_eachsegment{1,nseg}{nc})
                    pfFeature_seg{nseg , 1} (nc,1) = struct( 'placefieldsize' , fieldProp_eachsegment{nseg}{nc}(1).size ,...
                        'placefieldnum', size(fieldProp_eachsegment{nseg}{nc},1),...
                        'peakfiringrate', fieldProp_eachsegment{nseg}{nc}(1).peakRate,...
                        'avgfiringrate',fieldProp_eachsegment{nseg}{nc}(1).avgRate,...
                        'position',fieldProp_eachsegment{nseg}{nc}(1).x_peak,... %最大放电率出现的弧度（rad）
                        'startBin',fieldProp_eachsegment{nseg}{nc}(1).startBin,...
                        'stopBin',fieldProp_eachsegment{nseg}{nc}(1).stopBin,...
                        'com',fieldProp_eachsegment{nseg}{nc}(1).x_COM,...
                        'Day',ns);
                else
                    pfFeature_seg{nseg , 1} (nc,1) = struct( 'placefieldsize' , 0 ,'placefieldnum', 0 , 'peakfiringrate', 0 ,'avgfiringrate',0,...
                        'position',0,'startBin',0,'stopBin',0,'com',0,'Day',ns);
                end
                %===============================  single lap  ============================================%
                for nl = 1:size(fieldProp_lap{nseg},1)
                    if ~isempty(fieldProp_lap{nseg}{nl,nc})
                        pfFeature_lap{nseg , 1}{nl}(nc,1) = struct( 'placefieldsize' , fieldProp_lap{nseg}{nl,nc}(1).size ,...
                            'placefieldnum', size(fieldProp_lap{nseg}{nl,nc},1),...
                            'peakfiringrate', fieldProp_lap{nseg}{nl,nc}(1).peakRate,...
                            'avgfiringrate',fieldProp_lap{nseg}{nl,nc}(1).avgRate,...
                            'position',fieldProp_lap{nseg}{nl,nc}(1).x_peak,... %最大放电率出现的弧度（rad）
                            'startBin',fieldProp_lap{nseg}{nl,nc}(1).startBin,...
                            'stopBin',fieldProp_lap{nseg}{nl,nc}(1).stopBin,...
                            'com',fieldProp_lap{nseg}{nl,nc}(1).x_COM,...
                            'Day',ns);
                    else
                        pfFeature_lap{nseg , 1}{nl}(nc,1) = struct( 'placefieldsize' , 0 ,'placefieldnum', 0 , 'peakfiringrate', 0 ,'avgfiringrate',0,...
                            'position',0,'startBin',0,'stopBin',0,'com',0,'Day',ns);
                    end
                end
            end
        end
        
        fprintf('\ndone!!\n');
        save(fileOut_day,'pfFeature_seg','pfFeature_lap','mapAxis');
        
        % 收集所有实验天内的信息(segment)
        for nseg =1:nsegment
            if ns==1
                pfFeature_seg_allday{nseg,1} = pfFeature_seg{nseg};
            else
                pfFeature_seg_allday{nseg,1} = [pfFeature_seg_allday{nseg,1};pfFeature_seg{nseg}];
            end
        end
        % 收集所有实验天内的信息(single lap)
        for nseg =1:nsegment
%             if ns==1
%                 pfFeature_lap_allday{nseg,1} = pfFeature_lap{nseg};
%             else
                a = length(pfFeature_lap_allday{nseg,1}{1})+1;
                b = length(pfFeature_lap_allday{nseg,1}{1})+length(pfFeature_lap{nseg}{1});
                for nl=1:length(pfFeature_lap{nseg})
                    pfFeature_lap_allday{nseg,1}{nl}(a:b,:) = pfFeature_lap{nseg}{nl};
                end
%             end
        end
    end
    
    if icon==1
        Ncell_all_con = Ncell_all;
        pfFeature_eachsegment_con=pfFeature_seg_allday;
        pfFeature_lap_allday_con = pfFeature_lap_allday;
    else
        Ncell_all_AD = Ncell_all;
        pfFeature_eachsegment_AD=pfFeature_seg_allday;
        pfFeature_lap_allday_AD = pfFeature_lap_allday;
    end
end
save(file_outall,'Ncell_all_con','Ncell_all_AD','pfFeature_eachsegment_con','pfFeature_eachsegment_AD',...
    'pfFeature_lap_allday_con','pfFeature_lap_allday_AD','mapAxis');
%%  Stats and Plots
close all
clc
clear
color_s1=[27,128,188]/255;
color_s2=[159,0,0]/255;
load('H:\group data_APP_WT\cell_CT\cell_feature_CT_day1.mat')
fig_output = 'H:\group data_APP_WT\cell_CT\firing rate&place  field size_eachsegment';
mkdir(fig_output);
H=[];
P=[];
nsegment=4;
x_label={'Session 1','Session 2','Session 3','Session 4'};

%======================================统计位置域的个数==========================%
place_num_spss=[];
for nseg = 1:nsegment
    Con=[pfFeature_eachsegment_con{nseg}.placefieldnum];
    ind = find([pfFeature_eachsegment_con{nseg}.peakfiringrate]>0.1);
    Con=Con(ind);
    AD=[pfFeature_eachsegment_AD{nseg}.placefieldnum];
    ind = find([pfFeature_eachsegment_AD{nseg}.peakfiringrate]>0.1);
    AD=AD(ind);
    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con'];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD'];
    place_num_spss=[place_num_spss;a;b]; %双因素方差分析
end
label={'WT','APP'};
y_label = 'Place field numbe';
x_label = '#Session';
title00='Place field number';
plot_2_line;
ylim([0,2]);
fig_name = ['Place field number'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')

%===================统计位置域的size==========================%
place_size_spss=[];
for nseg = 1:nsegment
    Con=[pfFeature_eachsegment_con{nseg}.placefieldsize];
    ind = find([pfFeature_eachsegment_con{nseg}.peakfiringrate]>0.1);
    Con=Con(ind);
    AD=[pfFeature_eachsegment_AD{nseg}.placefieldsize];
    ind = find([pfFeature_eachsegment_AD{nseg}.peakfiringrate]>0.1);
    AD=AD(ind);
    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con'];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD'];
    place_size_spss=[place_size_spss;a;b]; %双因素方差分析
end
label={'WT','APP'};
y_label = 'Place field size(rad)';
title00='Place field size';
plot_2_line;
ylim([1,4]);
fig_name = ['Place field size'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')

%===================统计位置域的peak firing rate==========================%
place_PFR_spss=[];% peak firing rate
for nseg = 1:nsegment
    Con=[pfFeature_eachsegment_con{nseg}.peakfiringrate];
    ind = find([pfFeature_eachsegment_con{nseg}.peakfiringrate]>0.1);
    Con=Con(ind);
    AD=[pfFeature_eachsegment_AD{nseg}.peakfiringrate];
    ind = find([pfFeature_eachsegment_AD{nseg}.peakfiringrate]>0.1);
    AD=AD(ind);
    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con'];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD'];
    place_PFR_spss=[place_PFR_spss;a;b]; %双因素方差分析
end
label={'WT','APP'};
y_label = 'Peak Firing Rate(Hz)';
title00='Peak Firing Rate';
plot_2_line;
ylim([5,15]);
fig_name = ['Peak firing rate'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')

%===================统计位置域的Mean firing rate==========================%
place_MFR_spss=[];% Mean firing rate
for nseg = 1:nsegment
    Con=[pfFeature_eachsegment_con{nseg}.avgfiringrate];
    ind = find([pfFeature_eachsegment_con{nseg}.peakfiringrate]>0.1);
    Con=Con(ind);
    AD=[pfFeature_eachsegment_AD{nseg}.avgfiringrate];
    ind = find([pfFeature_eachsegment_AD{nseg}.peakfiringrate]>0.1);
    AD=AD(ind);
    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con'];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD'];
    place_MFR_spss=[place_MFR_spss;a;b]; %双因素方差分析
end
label={'WT','APP'};
y_label = 'Mean firing rate(Hz)';
title00='Mean firing rate in place field';
plot_2_line;
ylim([2,6]);
fig_name = ['Mean firing rate'];
cd(fig_output);

saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')
%% 空间信息率
clc
close all
clear

color_s1=[27,128,188]/255;
color_s2=[159,0,0]/255;
H=[];
P=[];
dir_spatial = 'H:\group data_APP_WT\cell_CT\spatial_info_CT_day1.mat';
dir_feature = 'H:\group data_APP_WT\cell_CT\cell_feature_CT_day1.mat';
load(dir_spatial);
load(dir_feature);
fig_output = 'H:\group data_APP_WT\cell_CT\spatial information';
mkdir(fig_output)
x_label='#Session';

%=======================空间信息率（per spike）==================%
info_sec_spss=[];
for nseg = 1:length(INFO_sec_alldays_Con)
        PF_Con = [pfFeature_eachsegment_con{nseg}.peakfiringrate];
    PF_APP = [pfFeature_eachsegment_AD{nseg}.peakfiringrate];
    
    Con = [];
    AD = [];
    Con=[INFO_spk_alldays_Con{nseg}];
    Con(find(PF_Con<1))=[];
    Con(find(Con<0))=[];
    AD=[INFO_spk_alldays_APP{nseg}];
    AD(find(PF_APP<1))=[];
    AD(find(AD<0))=[];

    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD];
    info_sec_spss=[info_sec_spss;a;b]; %双因素方差分析
end
label={'WT','APP'};
y_label='bit/spike';
title00='Spatial information';
plot_2_line;
ylim([0,2]);yticks([0,2]);
fig_name = ['spatial_info_sec'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')
%=======================空间信息率（per second）==================%
info_sec_spss=[];
for nseg = 1:length(INFO_sec_alldays_Con)
        PF_Con = [pfFeature_eachsegment_con{nseg}.peakfiringrate];
    PF_APP = [pfFeature_eachsegment_AD{nseg}.peakfiringrate];
    
    Con = [];
    AD = [];
    Con=[INFO_sec_alldays_Con{nseg}];
    Con(find(PF_Con<1))=[];
    Con(find(Con<0))=[];
    AD=[INFO_sec_alldays_APP{nseg}];
    AD(find(PF_APP<1))=[];
    AD(find(AD<0))=[];

    mean_A(nseg)=nanmean(Con);
    mean_B(nseg)=nanmean(AD);
    SD_A(nseg) =nanstd(Con)/sqrt(length(Con));
    SD_B(nseg)=nanstd(AD)/sqrt(length(AD));
    [H(1,nseg),P(1,nseg)] = ttest2(Con,AD);
    a = [ones(length(Con),1),ones(length(Con),1)*nseg,Con];
    b = [ones(length(AD),1)*2,ones(length(AD),1)*nseg,AD];
    info_sec_spss=[info_sec_spss;a;b]; %双因素方差分析
end
color_s1= 'b';
color_s2= 'r';
label={'WT','APP'};
y_label='Spatial information (bit/second)';
title00='Spatial information (bit/second)';
plot_2_line;
ylim([0,3]);
fig_name = ['spatial_info_sec'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')
%% peak FR位置和lap的关系，看看是否往前移动了
close all
clc
clear
load('H:\group data_APP_WT\cell_CT\cell_feature_CT.mat')
fig_output = 'H:\group data_APP_WT\cell_CT\firing rate&place  field size_eachsegment';
mkdir(fig_output);
H=[];
P=[];
nsegment=4;
x_label={'Session 1','Session 2','Session 3','Session 4'};


place_num_spss=[];
for nseg = 1%:nsegment
    Con=[];AD=[];Con_0=[];AD_0=[];
    for nlap=1:8
        temp=nan(length(pfFeature_lap_allday_con{nseg}{1}),1);
        for i=1:length(pfFeature_lap_allday_con{nseg}{nlap})
            temp0=pfFeature_lap_allday_con{nseg}{nlap}(i).position;
            if isempty(temp0) | temp0==0
                continue
            end
            temp(i) = pfFeature_lap_allday_con{nseg}{nlap}(i).position;
        end
        Con(nlap,:)=temp;
%         Con_0=[Con_0;[temp,ones(length(temp),1)*nlap]];
        temp=nan(length(pfFeature_lap_allday_AD{nseg}{1}),1);
        for i=1:length(pfFeature_lap_allday_AD{nseg}{nlap})
            temp0=pfFeature_lap_allday_AD{nseg}{nlap}(i).position;
            if isempty(temp0) | temp0==0
               continue 
            end
            temp(i) = pfFeature_lap_allday_AD{nseg}{nlap}(i).position;
        end
        AD(nlap,:)=temp;
    end 
    
end
color_s1= 'b';
color_s2= 'r';
label={'WT','APP'};
Con_diff = Con-[pfFeature_eachsegment_con{nseg}.position];
AD_diff = AD-[pfFeature_eachsegment_AD{nseg}.position];

% Con_diff = Con-Con(1,:);
% AD_diff = AD-AD(1,:);

mean_A=[];mean_B=[];SD_A=[];SD_B=[];
for nlap=1:8
   A = Con_diff(nlap,:);
   A(isnan(A))=[];
   B = AD_diff(nlap,:);
   B(isnan(B))=[];
   
   mean_A(nlap,1) = nanmean(A);
   mean_B(nlap,1) = nanmean(B);
   SD_A(nlap,1) =nanstd(A)/sqrt(length(A));
   SD_B(nlap,1)=nanstd(B)/sqrt(length(B));
end

color_s1= 'b';
color_s2= 'r';
label={'WT','APP'};
y_label='▲Com'; % 大于0说明，当前lap的质心在seg质心的后面。小于零说明质心提前了
title00=' ';
plot_2_line;
set(gca,'xtick',[1:2:length(mean_A)]);
set(gca,'xticklabel',[1:2:length(mean_A)]);
ylim([-0.5,1.5]);
xlim([0,9]);
xlabel('# Lap');
fig_name = ['spatial_info_sec'];
cd(fig_output);
saveas (gcf,[fig_name,'.jpg'])
saveas (gcf,[fig_name,'.eps'],'psc2')

