% Dir = 'I:\TG Rat data\';% 数据没有存在同一个盘里
isession = 0;
Ind_Rat = [];
trackdata = {};
CSClist_HPC = {};
CSClist_CA1 = {};
CSClist_HPC_R = {};%海马的reference
CSClist_HPC_T_R = {};%海马的trunning reference
date = {};
path = {};
session_id = {};

%% Rat 022
% TT3,TT5扎在CA2
Dir = 'F:\TG Rat data\';%圆轨数据储存位置
isession_Rat022 = 0;
isession_Rat022 = isession_Rat022+1; 
path_Rat022{isession_Rat022,1} = strcat(Dir,'Rat022\2022-06-06_CT+sleep\');
date_Rat022{isession_Rat022,1} = '2022-05-11';
session_id_Rat022{isession_Rat022,1} = 'Rat022-Day1';
trackdata_Rat022{isession_Rat022,1} = '20220526_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat022_HPC{isession_Rat022,1}=[1,2,3,4,7,8,11,14,15,16];
csclist_Rat022_CA1{isession_Rat022,1}=[1,2,3,4,7,8,11,14,15,16];
csclist_Rat022_CA2{isession_Rat022,1}=[];
csclist_Rat022_CA3{isession_Rat022,1}=[];
csclist_Rat022_TR{isession_Rat022,1}=['HS2R1.ncs'];% 最先拧下的turnning reference
% 40个cell
isession = isession+isession_Rat022;
Ind_Rat022 = ones(isession_Rat022,1)*022;
Ind_Rat = [Ind_Rat;Ind_Rat022];
date = [date;date_Rat022];
trackdata = [trackdata;trackdata_Rat022];
CSClist_HPC = [CSClist_HPC;csclist_Rat022_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat022_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat022_TR];
path = [path;path_Rat022];
session_id = [session_id;session_id_Rat022];

%% Rat 023 
Dir = 'I:\TG Rat data\';%圆轨数据储存位置
isession_Rat023 = 0;
isession_Rat023 = isession_Rat023+1; 
path_Rat023{isession_Rat023,1} = strcat(Dir,'Rat023\2022-05-01_CT_sleep\');
date_Rat023{isession_Rat023,1} = '2022-05-01';
session_id_Rat023{isession_Rat023,1} = 'Rat023-Day1';
trackdata_Rat023{isession_Rat023,1} = '20220526_CT_tracking.mat';  % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat023_HPC{isession_Rat023,1}=[3,8,9,11,15,17,18];
csclist_Rat023_CA1{isession_Rat023,1}=[8,9,11,15,17,18];
csclist_Rat023_CA2{isession_Rat023,1}=[3];
csclist_Rat023_CA3{isession_Rat023,1}=[];
csclist_Rat023_TR{isession_Rat023,1}=['HS3R1.ncs'];% 最先拧下的turnning reference
% 16个cell(其中CA2的两个)

Dir = 'H:\TG Rat data\';%圆轨数据储存位置
isession_Rat023 = isession_Rat023+1; 
path_Rat023{isession_Rat023,1} = strcat(Dir,'Rat023\2022-05-03_CT\');
date_Rat023{isession_Rat023,1} = '2022-05-03';
session_id_Rat023{isession_Rat023,1} = 'Rat023-Day2';
trackdata_Rat023{isession_Rat023,1} = '20220526_CT_tracking.mat';  % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat023_HPC{isession_Rat023,1}=[3,8,9,11,15,17,18];
csclist_Rat023_CA1{isession_Rat023,1}=[8,9,11,15,17,18];
csclist_Rat023_CA2{isession_Rat023,1}=[3];
csclist_Rat023_CA3{isession_Rat023,1}=[];
csclist_Rat023_TR{isession_Rat023,1}=['HS3R1.ncs'];% 最先拧下的turnning reference
%19个cell（其中CA2的4个）

isession = isession+isession_Rat023;
Ind_Rat023 = ones(isession_Rat023,1)*023;
Ind_Rat = [Ind_Rat;Ind_Rat023];
date = [date;date_Rat023];
trackdata = [trackdata;trackdata_Rat023];
CSClist_HPC = [CSClist_HPC;csclist_Rat023_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat023_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat023_TR];
path = [path;path_Rat023];
session_id = [session_id;session_id_Rat023];

%% Rat 033
Dir = 'H:\TG Rat data\';%圆轨数据储存位置
isession_Rat033 = 0;
isession_Rat033 = isession_Rat033+1; 
path_Rat033{isession_Rat033,1} = strcat(Dir,'Rat033\2022-10-04_CT+sleep\');
date_Rat033{isession_Rat033,1} = '2022-05-11';
session_id_Rat033{isession_Rat033,1} = 'Rat033-Day1';
trackdata_Rat033{isession_Rat033,1} = '20330526_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat033_HPC{isession_Rat033,1}=[6,12,13];
csclist_Rat033_CA1{isession_Rat033,1}=[6,12,13];
csclist_Rat033_CA2{isession_Rat033,1}=[];
csclist_Rat033_CA3{isession_Rat033,1}=[];
csclist_Rat033_TR{isession_Rat033,1}=['HS2R1.ncs'];% 最先拧下的turnning reference
% cell 个数：7个
isession = isession+isession_Rat033;
Ind_Rat033 = ones(isession_Rat033,1)*033;
Ind_Rat = [Ind_Rat;Ind_Rat033];
date = [date;date_Rat033];
trackdata = [trackdata;trackdata_Rat033];
CSClist_HPC = [CSClist_HPC;csclist_Rat033_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat033_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat033_TR];
path = [path;path_Rat033];
session_id = [session_id;session_id_Rat033];

%% Rat 034 （腿上有大包，没跑CT）
%% Rat 060
isession_Rat060 = 0;
isession_Rat060 = isession_Rat060+1; 
path_Rat060{isession_Rat060,1} = strcat(Dir,'Rat060\2023-04-26_CT+sleep\');
date_Rat060{isession_Rat060,1} = '2023-05-11';
session_id_Rat060{isession_Rat060,1} = 'Rat060-Day1';
trackdata_Rat060{isession_Rat060,1} = '20230425_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat060_HPC{isession_Rat060,1}=[2,4,5,8,9,10,13,15,18];
csclist_Rat060_CA1{isession_Rat060,1}=[2,4,5,8,9,10,13,15,18];
csclist_Rat060_CA2{isession_Rat060,1}=[];
csclist_Rat060_CA3{isession_Rat060,1}=[];
csclist_Rat060_TR{isession_Rat060,1}=['HS2R1.ncs'];% 最先拧下的turnning reference
% 52个cell
isession = isession+isession_Rat060;
Ind_Rat060 = ones(isession_Rat060,1)*060;
Ind_Rat = [Ind_Rat;Ind_Rat060];
date = [date;date_Rat060];
trackdata = [trackdata;trackdata_Rat060];
CSClist_HPC = [CSClist_HPC;csclist_Rat060_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat060_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat060_TR];
path = [path;path_Rat060];
session_id = [session_id;session_id_Rat060];
