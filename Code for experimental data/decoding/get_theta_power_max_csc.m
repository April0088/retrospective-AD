for icon = 1:2
    if icon == 1
        directories_CT_WT
        mark = 'WT';
    else
        directories_CT_APP %AD
        mark = 'APP';
    end
        
    for ns = 1:isession
        close all
        path_ns = path{ns};
        cd(path_ns);
        disp(path_ns)
        csclist_ns = CSClist_CA1{ns};
        load('Data_trail_time.mat')
        nl=3;
        
        th1 = 6;
        th2 = 12;
        nseg=1;
        t_nl = Ts_start_stop_all{nseg}(nl,:);
        bpth=[];
        figure;
        hold on
         powth_mean=[];
        for i=1:length( csclist_ns )
            csclist_eeg = csclist_ns (i);
            [e, eTSi, eTS, Fs_raw] = loadCSC_new_cz_allrecording(strcat('CSC',num2str(csclist_eeg),'.ncs'));
            
            ind = find(eTSi >= t_nl(1) & eTSi <= t_nl(2));
            e_part = e(ind(1:min(100000,length(ind)))); % 取一小段eeg数据
            powth = TFR_frequency_band_cz(e_part,2000,5,th1,th2);
            powth_mean(i) = mean(powth);
%             bpth0 = fftbandpass(e_part,2000, th1-2,th1,th2,th2+2);%theta
%             plot(bpth0(1:5000));
%             bpth(:,i) = bpth0;
%             legend
        end
%         plot(bpth(1:5000,4),'linewidth',2);
        [~,ind] = max(powth_mean);
        eeg_ind(ns) = csclist_ns(ind);
    end
    if icon==1
        eeg_indwt = eeg_ind; %csc的编号
    else
        eeg_indapp = eeg_ind;
    end
end
save('H:\group data_APP_WT\decode\theta_power_max_csc.mat','eeg_indwt','eeg_indapp');