Dir = 'H:\TG Rat data\';%数据储存位置

isession = 0;
Ind_Rat = [];
trackdata={};
CSClist_HPC = {};
CSClist_CA1 = {};
CSClist_HPC_R = {};%海马的reference
CSClist_HPC_T_R = {};%海马的trunning reference
date = {};
path = {};
session_id = {};

%% Rat 031(下肢瘫痪没跑)
%% Rat 032
isession_Rat032 = 0;

isession_Rat032 = isession_Rat032+1; 
path_Rat032{isession_Rat032,1} = strcat(Dir,'Rat032\2022-09-19_CT+sleep\');
date_Rat032{isession_Rat032,1} = '2022-09-18';
session_id_Rat032{isession_Rat032,1} = 'Rat032-Day1';
trackdata_Rat032{isession_Rat032,1} = '20220927_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat032_HPC{isession_Rat032,1}=[4,5,6,12,14,15,17,18];
csclist_Rat032_CA1{isession_Rat032,1}=[4,5,6,12,14,15,17,18];
csclist_Rat032_CA2{isession_Rat032,1}=[];
csclist_Rat032_CA3{isession_Rat032,1}=[];
csclist_Rat032_TR{isession_Rat032,1}=['HS3R1.ncs'];% 最先拧下的turnning reference
% 42个cell
isession_Rat032 = isession_Rat032+1; 
path_Rat032{isession_Rat032,1} = strcat(Dir,'Rat032\2022-09-28_CT+sleep\');
date_Rat032{isession_Rat032,1} = '2022-09-28';
session_id_Rat032{isession_Rat032,1} = 'Rat032-Day2';
trackdata_Rat032{isession_Rat032,1} = '20220927_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat032_HPC{isession_Rat032,1}=[4,5,6,12,14,15,17,18];
csclist_Rat032_CA1{isession_Rat032,1}=[4,5,6,12,14,15,17,18];
csclist_Rat032_CA2{isession_Rat032,1}=[];
csclist_Rat032_CA3{isession_Rat032,1}=[];
csclist_Rat032_TR{isession_Rat032,1}=['HS3R1.ncs'];% 最先拧下的turnning reference
%33个cell
isession = isession+isession_Rat032;
Ind_Rat032 = ones(isession_Rat032,1)*032;
Ind_Rat = [Ind_Rat;Ind_Rat032];
date = [date;date_Rat032];
trackdata = [trackdata;trackdata_Rat032];
CSClist_HPC = [CSClist_HPC;csclist_Rat032_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat032_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat032_TR];
path = [path;path_Rat032];
session_id = [session_id;session_id_Rat032];

%% Rat 059
isession_Rat059 = 0;

isession_Rat059 = isession_Rat059+1; 
path_Rat059{isession_Rat059,1} = strcat(Dir,'Rat059\2023-04-25_CT+sleep\');
date_Rat059{isession_Rat059,1} = '2023-04-25';
session_id_Rat059{isession_Rat059,1} = 'Rat059-Day1';
trackdata_Rat059{isession_Rat059,1} = '20230525_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat059_HPC{isession_Rat059,1}=[3,4,5,8];
csclist_Rat059_CA1{isession_Rat059,1}=[3,4,5,8];
csclist_Rat059_CA2{isession_Rat059,1}=[];
csclist_Rat059_CA3{isession_Rat059,1}=[];
csclist_Rat059_TR{isession_Rat059,1}=['HS3R1.ncs'];% 最先拧下的turnning reference
% cell个数：15

isession = isession+isession_Rat059;
Ind_Rat059 = ones(isession_Rat059,1)*059;
Ind_Rat = [Ind_Rat;Ind_Rat059];
date = [date;date_Rat059];
trackdata = [trackdata;trackdata_Rat059];
CSClist_HPC = [CSClist_HPC;csclist_Rat059_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat059_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat059_TR];
path = [path;path_Rat059];
session_id = [session_id;session_id_Rat059];

%% Rat 061
isession_Rat061 = 0;

isession_Rat061 = isession_Rat061+1; 
path_Rat061{isession_Rat061,1} = strcat(Dir,'Rat061\2023-06-06_CT\');
date_Rat061{isession_Rat061,1} = '2023-06-06';
session_id_Rat061{isession_Rat061,1} = 'Rat061-Day1';
trackdata_Rat061{isession_Rat061,1} = '20230525_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat061_HPC{isession_Rat061,1}=[1,9,10,11,12,13,16,18];
csclist_Rat061_CA1{isession_Rat061,1}=[1,9,10,11,12,13,16,18];
csclist_Rat061_CA2{isession_Rat061,1}=[];
csclist_Rat061_CA3{isession_Rat061,1}=[];
csclist_Rat061_TR{isession_Rat061,1}=['HS2R1.ncs'];% 最先拧下的turnning reference
% cell个数：35


isession_Rat061 = isession_Rat061+1; 
path_Rat061{isession_Rat061,1} = strcat(Dir,'Rat061\2023-06-09_CT\');
date_Rat061{isession_Rat061,1} = '2023-06-09';
session_id_Rat061{isession_Rat061,1} = 'Rat061-Day2';
trackdata_Rat061{isession_Rat061,1} = '20230525_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat061_HPC{isession_Rat061,1}=[1,6,9,10,11,12,13,16,18];
csclist_Rat061_CA1{isession_Rat061,1}=[1,6,9,10,11,12,13,16,18];
csclist_Rat061_CA2{isession_Rat061,1}=[];
csclist_Rat061_CA3{isession_Rat061,1}=[];
csclist_Rat061_TR{isession_Rat061,1}=['HS2R1.ncs'];% 最先拧下的turnning reference
% cell个数：37

isession = isession+isession_Rat061;
Ind_Rat061 = ones(isession_Rat061,1)*061;
Ind_Rat = [Ind_Rat;Ind_Rat061];
date = [date;date_Rat061];
trackdata = [trackdata;trackdata_Rat061];
CSClist_HPC = [CSClist_HPC;csclist_Rat061_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat061_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat061_TR];
path = [path;path_Rat061];
session_id = [session_id;session_id_Rat061];

%% Rat 065
Dir = 'H:\TG Rat data\';
isession_Rat065 = 0;

isession_Rat065 = isession_Rat065+1; 
path_Rat065{isession_Rat065,1} = strcat(Dir,'Rat065\2023-09-26_CT\');
date_Rat065{isession_Rat065,1} = '2023-09-26';
trackdata_Rat065{isession_Rat065,1} = '20230525_CT_tracking.mat'; % 当天并未track，只能找最近的一天作为今天的track数据
csclist_Rat065_HPC{isession_Rat065,1}=[5,8,13,14,15];
csclist_Rat065_CA1{isession_Rat065,1}=[5,8,13,14,15];
csclist_Rat065_CA2{isession_Rat065,1}=[];
csclist_Rat065_CA3{isession_Rat065,1}=[];
csclist_Rat065_TR{isession_Rat065,1}=['HS2R1.ncs'];% 最先拧下的turnning reference


isession = isession+isession_Rat065;
Ind_Rat065 = ones(isession_Rat065,1)*065;
Ind_Rat = [Ind_Rat;Ind_Rat065];
date = [date;date_Rat065];
trackdata = [trackdata;trackdata_Rat065];
CSClist_HPC = [CSClist_HPC;csclist_Rat065_HPC];
CSClist_CA1 = [CSClist_CA1;csclist_Rat065_CA1];
CSClist_HPC_T_R = [CSClist_HPC_T_R;csclist_Rat065_TR];
path = [path;path_Rat065];