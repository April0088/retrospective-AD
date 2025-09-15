% 储存eeg的信息，使用cell最多的导联的eeg
clc
clear
for icon=2
    if icon == 1
        directories_CT_WT
        mark = 'WT';
    else
        directories_CT_APP %AD
        mark = 'APP';
    end
    
%     file_input = 'BayesData_CT_allspike.mat';
    file_input = 'BayesData_CT_allspike_amend_lap1.mat'
    file_output = file_input;
    file_input_cell = 'Data_spikes.mat';  %使用所有spike
    load('H:\group data_APP_WT\decode\theta_power_max_csc.mat');
    if icon==1
        eeg_ind=eeg_indwt;
    else
        eeg_ind=eeg_indapp;
    end
    
    Diam_inner=100;
    for ns =4:isession
        path_ns = path{ns};
        cd(path_ns);
        
         if exist( 'TTList_dHPC_pyr.txt')
            TTList0='TTList_dHPC_pyr.txt';
            csclist_ns = CSClist_HPC{ns};
         else
             TTList0 = ['TTList_dCA1_pyr.txt'];
             csclist_ns = CSClist_CA1{ns}; %所有有cell的CA1
        end
        
        if ~exist(file_input)
            fprintf(['=====day %.3g do not have ',region,'(Rat %.3g)=====' '\n'], ns,Ind_Rat(ns))
            continue
        else
            disp(pwd)
            if ~strcmp(file_input,file_output) % compare file_input and file_output
                copyfile(file_input,file_output);
            end
            
            load(file_output)
            load(file_input_cell);
            disp('Getting eeg info');
            for nseg = 1:4
                spikes = spikes_all{nseg};
                scores_nseg = scores{nseg};
                dir = [path_ns,'session ',num2str(nseg)];
                tic;
%                  [scores_nseg] = bayes_eeg_info_CT(dir,scores_nseg,csclist_ns,TTList0,spikes);
                [scores_nseg] = bayes_eeg_info_CT(dir,scores_nseg,eeg_ind(ns),TTList0,spikes); % theta 功率最大的导
                scores{nseg} = scores_nseg;
                toc;
            end
            save(file_output,'scores','-v7.3');
            fprintf(['===== ',mark,': day %.3g done=====' '\n'], ns)
            cd ../
        end
    end
end