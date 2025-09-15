clc
clear
close all
file_ratemap = 'Cells_all_session_ratemap_no_reverse_Vel5.mat';
file_COM = 'cell_feature_all_session';
fig_out = 'H:\group data_APP_WT\cell_CT\';
for icon=1:2
    if icon==1
        directories_CT_WT%_day1
        mark='WT';
    else
        directories_CT_APP%_day1
        mark='APP';
    end
    ratemap_matrix_all =[];x_com_all=[];
    for ns = 1:isession
        path_ns = path{ns};
        cd(path_ns)
        load(file_ratemap)
        load(file_COM,'pfFeature_all')
        ratemap_matrix = Ratemap_all_session_no_reverse';
        x_com = [pfFeature_all.position]';
        ratemap_matrix_all = [ratemap_matrix_all;ratemap_matrix];
        x_com_all=[x_com_all;x_com];
    end
    figure;set(gcf,'Position',[-1500 100 220 220]);
    [sort_x,sort_ind]= sort(x_com_all);
    sort_x(sort_x==0)=nan;
    ratmap_matrix1 =  ratemap_matrix_all(sort_ind(~isnan(sort_x)),:);
    ratmap_matrix_z =  zscore(ratmap_matrix1,0,2);
    clim=[-1,4];
    imagesc(ratmap_matrix_z,clim)
    colormap jet
    axis xy
    %xlabel('Position(rad)');
    %ylabel('Cell ID');
    set(gca,'xtick',[1,90]);
    set(gca,'xticklabel',{'0','2\pi'});
    ylim([1,size(ratmap_matrix_z,1)]);
    yticks([1,size(ratmap_matrix_z,1)]); % 纵坐标上下颠倒
    yticklabels([1,length(x_com_all)]);
    
    c=colorbar;
%     set(get(c,'label'),'string','Normalized firing rate') % 给colorbar加上名字
%     set(c,'ytick',[min(min(ratmap_matrix_z)),max(max(ratmap_matrix_z))]);
%     set(c,'yticklabel',{'Min','Max'})
    set(gca,'fontsize',15)
%     saveas(gca,[fig_out,'All session cell order',mark],'png');
end