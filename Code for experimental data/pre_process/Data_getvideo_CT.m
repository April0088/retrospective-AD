% to load video data in the session of circular track
% edited by Guo M and Zheng C, 2021/5/16
clc
clear
close all

file_out = 'Data_video_CT.mat';
x_sign=1;y_sign=-1;
scale_x=0.24;scale_y=0.22;
vfs=25;
rot='Clockwise';
Ang_StartZone_center=4.6;
diam_outer=107.2488;
diam_inner=87.2488;
for icon=2
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP
    end
    
    for ns = 4:isession
        %% load video data
        path_ns = path{ns};
        cd(path_ns);
        load('track_center');
        track_center_orig = track_center./[x_sign,y_sign];
        data_video_all={}; 
        
        for i = 1:4 % 每天四个session
            cd([path_ns,'/session ',num2str(i)]);
            [t,x,y] = loadPos_rescaled_cz_v3('VT1.nvt',scale_x,scale_y,vfs,track_center_orig);
            posx = x_sign*x-track_center(1);
            posy = y_sign*y-track_center(2);
            
            %% plot posx-posy on 2-dimention
            ffa = figure('Units','normalized','Position',[0 0.1 0.8 0.8]);
            figure(ffa)
            subplot(2,1,1)
            hold on
            plot([-100,100],[0,0],'r--')
            plot([0,0],[-100,100],'r--')
            plot(posx,posy,'b.')
            hold off
            xlim([-80,80])
            ylim([-80,80])
            axis square
            x0 = -80:40:80;
            set(gca,'FontSize',20);
            set(gca, 'XTick',x0);
            set(gca, 'YTick',x0);
            xlabel('Position x (cm)')
            ylabel('Position y (cm)')
            title('2-dimention map')
            set(gcf,'PaperPositionMode','auto')
            
            %% get angle data from the position data
            ind0=find(posx==0);
            posx(ind0)=0.01;
            posang=nan(size(posx));
            ind=find(posx>0);
            posang(ind)=mod(atan(-posy(ind)./posx(ind)),2*pi);
            ind=find(posx<0);
            posang(ind)=mod(atan(-posy(ind)./posx(ind))+pi,2*pi);
            rotation=rot;
            if strcmp(rotation,'Counterclockwise')
                posang=2*pi-posang;
            end
            % use the on-track angle, treat the start-zone is located at angle=0
            posang_ontrack=mod(posang-Ang_StartZone_center,2*pi);
            posang_ontrack_unwrap = unwrap(posang_ontrack)';
            
            %% Plot angle against time
            figure(ffa)
            subplot(2,1,2)
            plot(t, posang_ontrack,'b.')
            xlim(t([1,end]))
            ylim([0,2*pi])
            y0 = 0:pi/2:2*pi;
            set(gca,'FontSize',20);
            set(gca, 'YTick',x0);
            set(gca, 'YTickLabel',{'0','pi/2','pi','3pi/2','2pi'});
            xlabel('Time (s)')
            ylabel('Angle (rad)')
            title('1-dimention map')
            set(gcf,'PaperPositionMode','auto')
            
            %% calculate the running speed
            % 1. 2D velocity
            timelimit=120;   % ======= set the highest speed, unit is cm/s ========
            vel=speed2D(posx,posy,t); %velocity in cm/s
            vel(vel>=timelimit) = 0.5*(vel(circshift((vel>=timelimit),-3)) + vel(circshift((vel>=timelimit),3)));
            
            % 2. 1D angular velocity
            diam_center = (diam_outer+diam_inner);
            vellimit = (2/diam_center)*100; % rad, approximately equals to 100cm/s
            velrun = (2/diam_center)*5; % rad, approximately equals to 5cm/s, assuming the rat is running above this threshold
            vel_ang = (posang_ontrack_unwrap(3:end)-posang_ontrack_unwrap(1:end-2))./(t(3:end)-t(1:end-2))';
            vel_ang(vel_ang>=vellimit) = 0.5*(vel_ang(circshift((vel_ang>=vellimit),-3)) + vel_ang(circshift((vel_ang>=vellimit),3)));
            vel_ang = [vel_ang(1);vel_ang;vel_ang(end)];
            
            %% Save data
            data_video = nan(length(t),6);
            data_video(:,1)=t';% Timesample
            data_video(:,2)=posx';% x*scale
            data_video(:,3)=posy';% y*scale
            data_video(:,4)=posang_ontrack';
            data_video(:,5)=vel;% velocity
            data_video(:,6)=vel_ang;% angle velocity
            data_video(:,7)=posang';
            data_video_all{i}= data_video;
        end
        
        cd(path_ns);
        scale=[scale_x,scale_y];% scale of x and y
        save(file_out,'data_video_all','vfs','scale');
        close all
        fprintf(['=====day %.3g done=====' '\n'], ns)
    end
end
%% 运动期间all session 的行为学（不拆分成四个session）
close all
% to load video data in the session of circular track
% edited by Guo M and Zheng C, 2021/5/16
clc
clear
close all

file_out = 'Data_video_CT_all_ses.mat';
x_sign=1;y_sign=-1;
scale_x=0.24;scale_y=0.22;
vfs=25;
rot='Clockwise';
Ang_StartZone_center=4.6;
diam_outer=107.2488;
diam_inner=87.2488;
for icon=1
    if icon==1
        directories_CT_WT
    else
        directories_CT_APP
    end
    
    for ns = 6:isession
        %% load video data
        path_ns = path{ns};
        cd(path_ns);
        load('track_center');
        track_center_orig = track_center./[x_sign,y_sign];
        data_video_all={}; 
        
            [t,x,y] = loadPos_rescaled_cz_v3('VT1.nvt',scale_x,scale_y,vfs,track_center_orig);
            posx = x_sign*x-track_center(1);
            posy = y_sign*y-track_center(2);
            
            %% plot posx-posy on 2-dimention
            ffa = figure('Units','normalized','Position',[0 0.1 0.8 0.8]);
            figure(ffa)
            subplot(2,1,1)
            hold on
            plot([-100,100],[0,0],'r--')
            plot([0,0],[-100,100],'r--')
            plot(posx,posy,'b.')
            hold off
            xlim([-80,80])
            ylim([-80,80])
            axis square
            x0 = -80:40:80;
            set(gca,'FontSize',20);
            set(gca, 'XTick',x0);
            set(gca, 'YTick',x0);
            xlabel('Position x (cm)')
            ylabel('Position y (cm)')
            title('2-dimention map')
            set(gcf,'PaperPositionMode','auto')
            
            %% get angle data from the position data
            ind0=find(posx==0);
            posx(ind0)=0.01;
            posang=nan(size(posx));
            ind=find(posx>0);
            posang(ind)=mod(atan(-posy(ind)./posx(ind)),2*pi);
            ind=find(posx<0);
            posang(ind)=mod(atan(-posy(ind)./posx(ind))+pi,2*pi);
            rotation=rot;
            if strcmp(rotation,'Counterclockwise')
                posang=2*pi-posang;
            end
            % use the on-track angle, treat the start-zone is located at angle=0
            posang_ontrack=mod(posang-Ang_StartZone_center,2*pi);
            posang_ontrack_unwrap = unwrap(posang_ontrack)';
            
            %% Plot angle against time
            figure(ffa)
            subplot(2,1,2)
            plot(t, posang_ontrack,'b.')
            xlim(t([1,end]))
            ylim([0,2*pi])
            y0 = 0:pi/2:2*pi;
            set(gca,'FontSize',20);
            set(gca, 'YTick',x0);
            set(gca, 'YTickLabel',{'0','pi/2','pi','3pi/2','2pi'});
            xlabel('Time (s)')
            ylabel('Angle (rad)')
            title('1-dimention map')
            set(gcf,'PaperPositionMode','auto')
            
            %% calculate the running speed
            % 1. 2D velocity
            timelimit=120;   % ======= set the highest speed, unit is cm/s ========
            vel=speed2D(posx,posy,t); %velocity in cm/s
            vel(vel>=timelimit) = 0.5*(vel(circshift((vel>=timelimit),-3)) + vel(circshift((vel>=timelimit),3)));
            
            % 2. 1D angular velocity
            diam_center = (diam_outer+diam_inner);
            vellimit = (2/diam_center)*100; % rad, approximately equals to 100cm/s
            velrun = (2/diam_center)*5; % rad, approximately equals to 5cm/s, assuming the rat is running above this threshold
            vel_ang = (posang_ontrack_unwrap(3:end)-posang_ontrack_unwrap(1:end-2))./(t(3:end)-t(1:end-2))';
            vel_ang(vel_ang>=vellimit) = 0.5*(vel_ang(circshift((vel_ang>=vellimit),-3)) + vel_ang(circshift((vel_ang>=vellimit),3)));
            vel_ang = [vel_ang(1);vel_ang;vel_ang(end)];
            
            %% Save data
            data_video = nan(length(t),6);
            data_video(:,1)=t';% Timesample
            data_video(:,2)=posx';% x*scale
            data_video(:,3)=posy';% y*scale
            data_video(:,4)=posang_ontrack';
            data_video(:,5)=vel;% velocity
            data_video(:,6)=vel_ang;% angle velocity
            data_video(:,7)=posang';
          
        
        cd(path_ns);
        scale=[scale_x,scale_y];% scale of x and y
        save(file_out,'data_video','vfs','scale');
        close all
        fprintf(['=====day %.3g done=====' '\n'], ns)
    end
end
close all