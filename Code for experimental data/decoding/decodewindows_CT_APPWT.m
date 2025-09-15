function [scores] = decodewindows_CT_APPWT(Ts_start_stop,spikes,Ratemap,mincells,minspikes,data_video,decodwin)
nsegment = 1;

numbins = 90; % Number of bins
bin_ang = 2*pi/numbins;
mapAxis = bin_ang/2:bin_ang:(2*pi-bin_ang/2);
% dt = .04;
% step = .01;
dt = decodwin(1);
step = decodwin(2);
h = 0.1; % Smoothing factor when calculating the ratemap

%% 2-D running speed, acceleration, jerk, and angular velocity
% 导入位置，速度等信息
t             =data_video(:,1)';% Timesample
posang_ontrack=data_video(:,4)';
vel           =data_video(:,5);% velocity
vel_ang       =data_video(:,6);% angle velocity
posang        =data_video(:,7);

% calculate the acceleration
accelerate = (vel(3:end)-vel(1:end-2))./(t(3:end)-t(1:end-2))';
accelerate = [accelerate(1);accelerate;accelerate(end)];
accelerate_ang = (vel_ang(3:end)-vel_ang(1:end-2))./(t(3:end)-t(1:end-2))';
accelerate_ang = [accelerate_ang(1);accelerate_ang;accelerate_ang(end)];

% calculate the jerk
jerk = (accelerate(3:end)-accelerate(1:end-2))./(t(3:end)-t(1:end-2))';
jerk = [jerk(1);jerk;jerk(end)];
jerk_ang = (accelerate_ang(3:end)-accelerate_ang(1:end-2))./(t(3:end)-t(1:end-2))';
jerk_ang = [jerk_ang(1);jerk_ang;jerk_ang(end)];

% limit the posang_ontrack with running speed > vel_threshold
vel_threshold = 5; % cm/s  %IMPORTANT: change to 0 if do not want to limit
ind = find(vel > vel_threshold);
t_vel = t(ind);
posang_ontrack_vel = posang_ontrack(ind);

%% get p(x) (first iteration of inference)
% Pxx = probX(posang_ontrack_vel,bin_ang);
% method 1: to simply use the distibution of posx (as in jensen,lisman)
%   Px = Pxx;
% method 2: to contol for directoin ,and use uniform prior
Px = ones(numbins,1)./numbins;

%% get p(x|n)
scores = {};
for nseg = 1:nsegment
    numcells=size(spikes,1);
    nlap = size(Ts_start_stop,1);
    scores{1,nseg} = {};
    for nl = 1:nlap
        tstart = Ts_start_stop(nl,1);
        tstop = Ts_start_stop(nl,2);
        
        % decoding
        tstartstep = tstart;
        tstopstep = tstart + dt;
        nstep = 0;
        Pxn = nan(numbins,1);
        xbin = nan(0);
        xpos = nan(0);
        tbin = nan(0);
        vel_nl = nan(0);
        acc_nl = nan(0);
        jerk_nl = nan(0);
        vel_ang_nl = nan(0);
        acc_ang_nl = nan(0);
        jerk_ang_nl = nan(0);
        while(tstopstep <= tstop)
            nstep = nstep+1;
            % spikes for the small time window (dt time step)
            n = zeros(1,numcells);
            for i = 1:numcells
                n(1,i) = length(find(spikes{i,1}>tstartstep & spikes{i,1}<=tstopstep));
            end
            
            %get probabilty the animals was in each bin
            if sum(n) >= minspikes && length(find(n>0)) >= mincells
                for i=1:numbins
                    for j = 1:numcells
                        Pnx(j) = ((dt*Ratemap(i,j))^n(1,j))/factorial(n(1,j));
                        Pnx(j) = Pnx(j) * exp(-dt*Ratemap(i,j));
                    end
                    Pxn(i,nstep) =  Px(i) * prod(Pnx); %  prod 函数用于计算数组元素的乘积
                    clear Pnx;
                end
            else
                Pxn(:,nstep) =  nan(numbins,1);
            end
            
            %get "measured position" in terms of bin for the time window.
            t0 = (tstartstep+tstopstep)/2;
            [ang0,~,~] = GetSpikePos(t0,posang_ontrack,posang,t);
            [~,ind] = min(abs(mapAxis - ang0));
            xbin(1,nstep) = ind; %the measured bin
            xpos(1,nstep) = ang0;
            tbin(1,nstep) = tstartstep;
            ind_dt = find(t >= tstartstep & t <= tstopstep);
            if isempty(ind_dt)
                [~,ind_dt] = min(abs(t-t0));
            end
            vel_nl(1,nstep) = mean(vel(ind_dt));
            acc_nl(1,nstep) = mean(accelerate(ind_dt));
            jerk_nl(1,nstep) = mean(jerk(ind_dt));
            vel_ang_nl(1,nstep) = mean(vel_ang(ind_dt));
            acc_ang_nl(1,nstep) = mean(accelerate_ang(ind_dt));
            jerk_ang_nl(1,nstep) = mean(jerk_ang(ind_dt));
            
            tstartstep = tstartstep + step;
            tstopstep = tstopstep + step;
        end
        
        % get normalized version of Pxn
        mx = nansum(Pxn);
        for nstep = 1:size(Pxn,2)
            Pxn(:,nstep) = Pxn(:,nstep)/mx(nstep);
        end
        
        % save in scores
        scores{nl,1} = [nl]; % trial id, sample trial id
        scores{nl,2} = [tstart,tstop];
        scores{nl,3} = Pxn;
        scores{nl,4} = xbin;  % actual position bin
        scores{nl,5} = mapAxis';    % position of each bin
        scores{nl,6} = tbin;       % time point of each bin
        scores{nl,8} = [vel_nl;acc_nl;jerk_nl;vel_ang_nl;acc_ang_nl;jerk_ang_nl]; % [mean vel, mean_accelerate, mean_jerk]
        scores{nl,9} = xpos;  % actual position on the track
    end
end



