clear all
close all
%===========根据当天实际轨迹寻找CT的中心===============%
load('H:\TG Rat data\Rat032\20220927_CT_tracking.mat');

scale=[scale_x,scale_y];
sign_xy = [x_sign,y_sign];
track_center=[x_center,y_center];
rotation=rot;
scale_max=0;
path=pwd;
file = strcat(path,'\session 4\vt1.nvt');
vfs=25;  % ======= the sample frequency of video ========
% == t is the timestamp of vedio, x and y is locations ==
track_center_orig = track_center./[x_sign,y_sign];
[t,x,y] = loadPos_rescaled_cz_v3(file,scale_x,scale_y,vfs,track_center_orig);
plot(x,y)
[xc,yc] = ginput(4);
track_center = [mean(xc),-mean(yc)];
save('track_center.mat','track_center');