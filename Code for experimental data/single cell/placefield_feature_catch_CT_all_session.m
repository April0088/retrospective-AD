% 把所有cell特征放一块，做统计

clear
nsegment = 4;
file_outall = ('H:\group data_APP_WT\cell_CT\cell_feature_CT_all_session_day1.mat');
file_input = 'Cells_all_session_ratemap_no_reverse_Vel5.mat';
fileOut_day='cell_feature_all_session.mat';
for icon=1:2
    if icon==1
        directories_CT_WT_day1
    else
        directories_CT_APP_day1
    end
    
    Ncell_all=[];
    pfFeature_allday={};
    temp = cell(1,25);
    pfFeature_lap_allday{1,1}=temp;pfFeature_lap_allday{2,1}=temp;pfFeature_lap_allday{3,1}=temp;pfFeature_lap_allday{4,1}=temp;
    for ns = 1:isession
        cd(path{ns})
        fprintf(['=====day %.3g start=====' '\n'], ns)
        load(file_input);
%         pfFeature_all =struct;
        Ncell_all(ns,1) = Ncell;
        for nc = 1:Ncell
            if ~isempty(fieldProp_all_session{nc})
                pfFeature_all(nc,1) = struct( 'placefieldsize' , fieldProp_all_session{nc}(1).size ,...
                    'placefieldnum', size(fieldProp_all_session{nc},1),...
                    'peakfiringrate', fieldProp_all_session{nc}(1).peakRate,...
                    'avgfiringrate',fieldProp_all_session{nc}(1).avgRate,...
                    'position',fieldProp_all_session{nc}(1).x_peak,... %最大放电率出现的弧度（rad）
                    'startBin',fieldProp_all_session{nc}(1).startBin,...
                    'stopBin',fieldProp_all_session{nc}(1).stopBin,...
                    'com',fieldProp_all_session{nc}(1).x_COM,...
                    'Day',ns);
            else
                pfFeature_all(nc,1) = struct( 'placefieldsize' , 0 ,'placefieldnum', 0 , 'peakfiringrate', 0 ,'avgfiringrate',0,...
                    'position',0,'startBin',0,'stopBin',0,'com',0,'Day',ns);
            end
        end
        fprintf('\ndone!!\n');
        save(fileOut_day,'pfFeature_all','mapAxis');
        
        % 收集所有实验天内的信息        
        if ns==1
            pfFeature_allday= pfFeature_all;
        else
            pfFeature_allday= [pfFeature_allday;pfFeature_all];
        end
        clear pfFeature_all
    end
    
    if icon==1
        Ncell_all_con = Ncell_all;
        pfFeature_all_session_con = pfFeature_allday;
    else
        Ncell_all_AD = Ncell_all;
        pfFeature_all_session_AD = pfFeature_allday;
    end
end
save(file_outall,'Ncell_all_con','Ncell_all_AD','pfFeature_all_session_con','pfFeature_all_session_AD');
