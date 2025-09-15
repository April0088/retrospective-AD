figure('Units','normalized','Position',[-0.3 0.2 0.14 0.16]);hold on;

for iii = 1:length(ind_save) %1:min(6,length(Ratemap_lap_no_reverse{nseg}))
    nl = ind_save(iii)
    box on
    nl0=5-nl+1;
    
    fr_max = max(Ratemap_eachsegment_no_reverse{nseg}(:,ncell));
    ratemap = Ratemap_lap_no_reverse{nseg}{nl}(:,ncell);
    y = [0;ratemap;0];
    if max(y)<1
        y = ones(length(y),1);
    end
    x = [0:2*pi/(length(y)-1):2*pi];
    y_norm = mapminmax(y', 0, 1)'+nl0*1-1;
    hp = patch(x,y_norm,[170,170,170]/225);
    
    com =  com_shift + com_session(:,ncell);
    plot(com,fliplr([1:1:5]-0.9),'^','color',color1,'markersize',5);
end
yticks([1:5]-0.5);

set(gca,'yticklabel',[5,4,3,2,1]);
ylabel('#Lap');
set(gca,'fontsize',15);
ylim([0,5.1]);
xticks([])
plot(com_session(ncell),0.1,'^','color','k','markersize',5);
