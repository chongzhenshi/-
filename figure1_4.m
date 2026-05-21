%% 星载SAR姿态指向抖动与成像质量关系仿真
% 基于论文：陈杰等《卫星姿态指向抖动与SAR成像质量关系研究》
% 仿真参数完全采用论文中给定的参数
clc;clear;close all;
%% 基本参数设置
GM = 3.986004418e14; 
Re = 6371e3;                   % 地球半径
lambda = 0.238;                % 波长
H = 600e3;                     % 卫星高度
Rs = H +Re;                    % 卫星相对于地心的高度
thetaL =  deg2rad(45);         % 天线视角
phi0 = deg2rad(0);             % 初始相位（这个还不知道怎么设置，设置成180°跟论文结果差不多）
%% 几何关系计算 
eta = asin(Rs / Re * sin(thetaL));     % 地平面入射角
beta_e = eta - thetaL;                 % 计算地心角
Rc = Re * sin(beta_e) / sin(thetaL);   % 场景中心斜距
Vs =sqrt(GM/Rs);            % 卫星与目标之间的相对速度计算
Vg = Vs*(Re/Rs);            % 地面速度 
Vr = sqrt(Vs*Vg);           % 等效速度
%% 距离向参数计算
Tp = 0;                        % 距离向脉冲持续时间
alpha = 1;                     % 方位向天线加权系数
Dr = 3;                        % 距离向天线长度
Theta_range= alpha*lambda/Dr;      % 距离向上3dB主瓣宽度
Rmin = H/cos(thetaL - Theta_range/2);         % 场景最近点斜距
Rmax = H/cos(thetaL + Theta_range/2);         % 场景最远点斜距
Swath = Rmax - Rmin;              % 成像幅宽
%% 方位向参数计算
Da = 10;                       % 方位向天线长度
Theta_azi = alpha*lambda/Da;   % 方位向上3dB主瓣宽度
AL = Rc*Theta_azi;           % 合成孔径长度（这里考虑方位向正侧视）
Ta = AL/Vr;                % 方位向合成孔径时间（要用地速来计算）
PRF = 1800;                    % 脉冲重复频率
B_dop = 2 * Vs * sin(Theta_azi/2) / lambda;      % 多普勒带宽（要用星速来计算）
Nan = ceil(30*Ta*PRF);         % 方位向采样点数
Ka = 2*Vr^2/lambda/Rc;         % 多普勒调频率
tm = (-Ta/2:1/PRF/100:Ta/2);   % 方位向时间变量，为了结果更明显 加大了很多
%% 偏航和俯仰指向抖动与成像质量的关系，先编写方位向代码
% 瞬时斜视角
theta_az_ideal = atan(Vr*tm/Rmax);
Wa_ideal = (sinc(Da*sin(theta_az_ideal)/lambda)).^2; % 理想双程天线增益 W(t)
Wr_ideal = (sinc(Dr/lambda*(Theta_range/2))).^2;
phase =pi*Ka.*tm.^2;
s_t_ideal=Wa_ideal*Wr_ideal.*exp(1j*phase);          %--产生LFM信号
h_f=conj(fft(exp(1j*phase)));                        %--匹配滤波信号
s_out_ideal=ifftshift(ifft(fft(s_t_ideal).*h_f));    %--匹配滤波输出信号
s_out_amp_ideal=abs(s_out_ideal);                    %--压缩后信号幅度
ideal_amp_max=max(s_out_amp_ideal(:));               % 理想信号最大幅度
s_out_amp_ideal=s_out_amp_ideal/ ideal_amp_max;      %--归一化幅度
s_out_amp_ideal_dB=20*log10(s_out_amp_ideal);        %--归一化幅度（dB）
figure;
plot(Vr*tm, s_out_amp_ideal_dB, 'LineWidth', 1.5);
    xlim([-60,60]),ylim([-80,0])
%% 实验参数设置
jitter_amp_list = [0, 0.01,0.05,0.1];  % 抖动幅度 (°)
jitter_freq = 2;                       % 抖动频率 (Hz)   
Kma_theory = pi*Da/4/lambda;
%% 论文中的图1 偏航/俯仰角指向抖动对IRF的影响
figure;
hold on;
colors = {'y', 'r', 'g','b'};
legend_str = {};
for idx = 1:length(jitter_amp_list)
    jitter_amp = deg2rad(jitter_amp_list(idx));
    % 抖动函数（公式3）
    delta_theta_a_t = jitter_amp * sin(2*pi*jitter_freq*tm + phi0);   
    % 扰动的方位向天线方向图
    Wa_jitter = (sinc(Da*sin(theta_az_ideal - delta_theta_a_t)/lambda)).^2; 
    % 两个方向图的乘积
    W_t_jitter = Wa_jitter*Wr_ideal;                      
    s_jitter = W_t_jitter.*exp(1j*pi*Ka*tm.^2);              % 受扰动的回波信号 
    s_jitter_out=ifftshift(ifft(fft(s_jitter).*(h_f)));      % 匹配滤波输出信号
    s_jitter_out_amp=abs(s_jitter_out);                                   % 压缩后信号幅度
    s_jitter_out_amp=s_jitter_out_amp/ max(s_jitter_out_amp(:));          % 归一化幅度
    s_jitter_out_amp_dB = 20*log10(s_jitter_out_amp);                     % 归一化幅度（dB）
    plot(Vr*tm, s_jitter_out_amp_dB, colors{idx}, 'LineWidth', 1.5);
    xlim([-60,60]);ylim([-80,0]);
    legend_str{end+1} = ['\psi_{am}=' num2str(jitter_amp_list(idx)) '°'];
     % 打印理论值用于验证
    theo_dB = 20 * log10(Kma_theory * jitter_amp);
    fprintf('抖动 %.2f度 -> 理论假目标峰值: %5.1f dB\n', jitter_amp_list(idx), theo_dB);
end
xlabel('位置（m）');
ylabel('幅度 (dB)');
title('偏航/俯仰角指向抖动对IRF的影响');
line_vals = [-44.8, -30.8, -24.8];
yl = ylim;
xl = xlim;
for i = 1:length(line_vals)
    yline(line_vals(i), ':', 'LineWidth', 1.5, 'Color', 'k');
    text(xl(2) - 0.1*range(xl), line_vals(i) + 0.02*range(yl), ...
         num2str(line_vals(i)), ...
         'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10);
end
grid on;
legend(legend_str, 'Location', 'northeast');
%% 图2 偏航/俯仰角指向抖动引起的成对回波
figure;
hold on;
colors = {'y', 'r', 'g','b'};
legend_str = {};
for idx = 1:length(jitter_amp_list)
    jitter_amp = deg2rad(jitter_amp_list(idx));
    % 抖动函数（公式3）
    delta_theta_a_t = jitter_amp * sin(2*pi*jitter_freq*tm + phi0);   
    % 扰动的方位向天线方向图
    Wa_jitter = (sinc(Da*sin(theta_az_ideal - delta_theta_a_t)/lambda)).^2; 
    % 两个方向图的乘积
    W_t_jitter = Wa_jitter*Wr_ideal;    
    % 受扰动的回波信号 
    s_jitter = W_t_jitter.*exp(1j*pi*Ka*tm.^2);   
    % 匹配滤波输出信号
    s_jitter_out=ifftshift(ifft(fft(s_jitter).*(h_f))); 
    % 求差值幅度 s(t) -so(t)
    s_jitter_diff_amp=abs(s_out_ideal-s_jitter_out);  
    % 归一化幅度
    s_jitter_diff_amp=s_jitter_diff_amp/ ideal_amp_max;     
    % 归一化幅度（dB）
    s_jitter_diff_amp_dB = 20*log10(s_jitter_diff_amp);                       
    plot(Vr*tm, s_jitter_diff_amp_dB, colors{idx},'LineWidth', 1.5);
    xlim([-60,60]);
    ylim([-80,0]);
    legend_str{end+1} = ['\psi_{am}=' num2str(jitter_amp_list(idx)) '°'];
end
xlabel('位置（m）');
ylabel('幅度 (dB)');
title('偏航/俯仰角指向抖动引起的成对回波');
line_vals = [-44.8, -30.8, -24.8];
yl = ylim;
xl = xlim;
for i = 1:length(line_vals)
    yline(line_vals(i), ':', 'LineWidth', 1.5, 'Color', 'k');
    text(xl(2) - 0.1*range(xl), line_vals(i) + 0.02*range(yl), ...
         num2str(line_vals(i)), ...
         'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10);
end
grid on;
legend(legend_str, 'Location', 'northeast');

%% 论文中的图3 滚动角指向抖动对IRF的影响
figure;
hold on;
colors = {'y', 'r', 'g','b'};
legend_str = {};
for idx = 1:length(jitter_amp_list)
    jitter_amp = deg2rad(jitter_amp_list(idx));
    
    % 抖动函数（公式3）
    delta_theta_a_t = jitter_amp * sin(2*pi*jitter_freq*tm + phi0);   
    % 这里将点目标放在边缘处，所以离轴角设置为距离向波束宽度的一半
    Wr_jitter_t = (sinc(Dr/lambda*(Theta_range/2 - delta_theta_a_t))).^2;  
    % 两个方向图的乘积
    W_t_jitter = Wa_ideal.*Wr_jitter_t;                      
    s_jitter = W_t_jitter.*exp(1j*pi*Ka*tm.^2);              % 受扰动的回波信号 
    s_jitter_out=ifftshift(ifft(fft(s_jitter).*(h_f)));      % 匹配滤波输出信号
    s_jitter_out_amp=abs(s_jitter_out);                                   % 压缩后信号幅度
    s_jitter_out_amp=s_jitter_out_amp/ max(s_jitter_out_amp(:));          % 归一化幅度
    s_jitter_out_amp_dB = 20*log10(s_jitter_out_amp);                     % 归一化幅度（dB）
    plot(Vr*tm, s_jitter_out_amp_dB, colors{idx}, 'LineWidth', 1.5);
    xlim([-60,60]);ylim([-80,0])
    legend_str{end+1} = ['\psi_{am}=' num2str(jitter_amp_list(idx)) '°'];
    % 理论值
    mu = pi*Dr/lambda.*Theta_range/2;
    Kmr = (mu*cos(mu)-sin(mu))/(mu*sin(mu))*pi*Dr*jitter_amp/lambda;
    Kmr_theo_dB = 20 * log10(abs(Kmr));
    fprintf('抖动 %.2f度 -> 理论假目标峰值: %5.1f dB\n', jitter_amp_list(idx), Kmr_theo_dB);
end
xlabel('位置（m）');
ylabel('幅度 (dB)');
title('滚动角指向抖动对IRF的影响');
line_vals = [-47.1, -33.2, -27.1];
yl = ylim;
xl = xlim;
for i = 1:length(line_vals)
    yline(line_vals(i), ':', 'LineWidth', 1.5, 'Color', 'k');
    text(xl(2) - 0.1*range(xl), line_vals(i) + 0.02*range(yl), ...
         num2str(line_vals(i)), ...
         'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10);
end
grid on;
legend(legend_str, 'Location', 'northeast');
%% 图4  滚动角指向抖动引起的成对回波
figure;
hold on;
colors = {'y', 'r', 'g','b'};
legend_str = {};
for idx = 1:length(jitter_amp_list)
    jitter_amp = deg2rad(jitter_amp_list(idx));
    % 瞬时斜视角
    theta_az_ideal = atan(Vr*tm /Rmax);
    % 抖动函数（公式3）
    delta_theta_a_t = jitter_amp * sin(2*pi*jitter_freq*tm + phi0);   
    % 这里将点目标放在边缘处，所以离轴角设置为距离向波束宽度的一半
    Wr_jitter_t = (sinc(Dr/lambda*(Theta_range/2 - delta_theta_a_t))).^2; 
    % 两个方向图的乘积
    W_t_jitter = Wa_ideal.*Wr_jitter_t;                      
    s_jitter = W_t_jitter.*exp(1j*pi*Ka*tm.^2);                % 受扰动的回波信号 
    s_jitter_out=ifftshift(ifft(fft(s_jitter).*(h_f)));        % 匹配滤波输出信号
    s_jitter_diff_amp=abs(s_out_ideal-s_jitter_out);           % 压缩后信号幅度
    s_jitter_diff_amp=s_jitter_diff_amp/ideal_amp_max;         % 归一化幅度
    s_jitter_diff_amp_dB = 20*log10(s_jitter_diff_amp);        % 归一化幅度（dB）
    plot(Vr*tm, s_jitter_diff_amp_dB,colors{idx}, 'LineWidth', 1.5);
    xlim([-60,60]);
    % ylim([-80,0]);
    legend_str{end+1} = ['\psi_{am}=' num2str(jitter_amp_list(idx)) '°'];
end
xlabel('位置（m）');
ylabel('幅度 (dB)');
title('滚动角指向抖动引起的成对回波');
line_vals = [-47.1, -33.2, -27.1];
yl = ylim;
xl = xlim;
for i = 1:length(line_vals)
    yline(line_vals(i), ':', 'LineWidth', 1.5, 'Color', 'k');
    text(xl(2) - 0.1*range(xl), line_vals(i) + 0.02*range(yl), ...
         num2str(line_vals(i)), ...
         'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10);
end
grid on;
legend(legend_str, 'Location', 'northeast');

