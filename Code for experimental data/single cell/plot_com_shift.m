%% 质心移动的例子图
figure('Units','normalized','Position',[-0.15 0.2 0.1 0.29]);hold on;
com_shift=wrapToPi(com_nl(:,ncell)-com_session(:,ncell));
com_diff_lim = 0.5*pi;
ind_nan = find(abs(com_shift)>=com_diff_lim);
ind_save = find(abs(com_shift)<=com_diff_lim); % 留下来的lap
com_shift(ind_nan) = [];

x = [1:size(com_nl,1)]';
x(ind_nan) = [];
y = com_shift;
set(gca,'fontsize',15);
plot(x,y,'.','markersize',20,'color','k');
% ylim([0.5,6.5]); yticks([]);

model = fitlm(x, y);  % 构建线性回归模型
% 提取三个关键统计量
R_squared0 = model.Rsquared.Ordinary;  % R平方值
F_stat0 = model.anova.F(1);  % F统计量
p_value0 = model.anova.pValue(1);  % 显著性p值
r = corr(x,y); %相关性
x0=[0:1:6];

p = polyfit(x, y, 1);
y_fit = polyval(p, x0);% 使用polyval计算拟合直线上的y值
plot(x0, y_fit, 'LineWidth', 1,'Color',color1);% 绘制拟合直线
% xlim([-0.5,0.5]);

title({['p=',num2str(p_value0)],['F(1,',num2str(length(y)-1-1),')=',num2str(F_stat0)],...
    ['r=',num2str(r)],['Slope=',num2str(p(1))]});

xlabel('Lap');
ylabel('COM shift');
ylim([-0.5,0.5])

