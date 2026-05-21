%% 星载SAR姿态指向抖动与成像质量关系仿真
% 基于论文：陈杰等《卫星姿态指向抖动与SAR成像质量关系研究》
% 仿真参数完全采用论文中给定的参数
% 该函数实现图5的仿真
clc;clear;close all;
%% 基本参数设置
GM = 3.986004418e14; 
Re = 6371e3;                   % 地球半径
lambda = 0.238;                % 波长
H = 600e3;                     % 卫星高度
Rs = H +Re;                    % 卫星相对于地心的高度
thetaL =  deg2rad(45);         % 天线视角
phi0 = deg2rad(180);           % 初始相位（这个还不知道怎么设置）
theta_r =  deg2rad(45);        
%% 几何关系计算 
eta = asin(Rs / Re * sin(thetaL));     % 地平面入射角
beta_e = eta - thetaL;                 % 计算地心角
Rc = Re * sin(beta_e) / sin(thetaL);   % 场景中心斜距
Vs =sqrt(GM/Rs);             % 卫星与目标之间的相对速度计算
Vg = Vs*(Re/Rs);             % 地面速度 
Vr = sqrt(Vs*Vg);            % 等效速度
%% 距离向参数计算
alpha = 1;                   % 方位向天线加权系数
Dr = 3;                      % 距离向天线长度
Theta_range= lambda/Dr;      % 距离向上3dB主瓣宽度
%% 方位向参数计算
Da = 10;                     % 方位向天线长度
Theta_azi = lambda/Da;       % 方位向上3dB主瓣宽度
AL = Rc*Theta_azi;           % 合成孔径长度（这里考虑方位向正侧视）
Ta = 1.2*AL/Vr;              % 方位向合成孔径时间（要用地速来计算）
PRF = 1800;                  % 脉冲重复频率
Ka = 2*Vr^2/lambda/Rc;       % 多普勒调频率
tm = -1.5*Ta/2:1/PRF:1.5*Ta/2;       % 方位向时间变量
%% 偏航和俯仰指向抖动与成像质量的关系，这是理想情况下的
% 瞬时斜视角
theta_az_ideal = atan(Vr*tm/Rc);
% 理想双程方位向天线增益 Wa(t)
Wa_ideal = (sinc(Da*sin(theta_az_ideal)/lambda)).^2;
% 理想双程距离向天线增益 Wr(t)
Wr_ideal = (sinc(Dr/lambda*(Theta_range/2))).^2;
phase =pi*Ka.*tm.^2;
s_t_ideal=Wa_ideal*Wr_ideal.*exp(1j*phase);          %--产生LFM信号
h_f=conj(fft(s_t_ideal));                            %--匹配滤波信号
N = length(h_f);
pad_factor = 64;              % 补零实现刻度更加精细 不过上面进行过了调整 这里不进行调整也无所谓
N_pad = N*pad_factor;
% 时间间隔要重新计算
dx = Vr*1/PRF/pad_factor;
s_out_ideal=pad_ifft(fft(s_t_ideal).*(h_f),N_pad);
% 压缩后信号幅度
s_out_amp_ideal=abs(s_out_ideal);     
% 计算3dB主瓣宽度
residul = calcu3dB(abs(s_out_amp_ideal),dx);
%% 姿态指向抖动对归一化方位分辨率rou0的影响
f0_Hz = logspace(-2, 1, 300);          % 300个频点效果还不错
x_plot = 10 * log10(f0_Hz);            % 横坐标转换为对数分贝标度
jitter_amp = deg2rad(0.1);
rho0_yaw = zeros(1, length(f0_Hz));
rho0_roll = zeros(1, length(f0_Hz));
x_save=zeros(1,3);
for i= 1:length(f0_Hz)
    f0_i = f0_Hz(i);
    delta_theta_a_t = jitter_amp.*sin(2*pi*f0_i.*tm + phi0); 
    %-----------------------------方位向
    Wa_jitter = (sinc(Da*sin(theta_az_ideal - delta_theta_a_t)/lambda)).^2;
    W_t_jitter = Wa_jitter*Wr_ideal;    
    % 受扰动的回波信号 
    s_jitter = W_t_jitter.*exp(1j*pi*Ka*tm.^2);   
    % 匹配滤波输出信号
    s_jitter_azi = pad_ifft(fft(s_jitter).*(h_f),N_pad); 
    s_jitter_azi = abs(s_jitter_azi);
    rho0_yaw(i) = calcu3dB(abs(s_jitter_azi),dx)/residul;
    %-----------------------------距离向
    Wr_jitter_t = (sinc(Dr/lambda*(Theta_range/2 - delta_theta_a_t))).^2;
    W_range_jitter = Wr_jitter_t.*Wa_ideal;   
    % 受扰动的回波信号 
    s_jitter_range = W_range_jitter.*exp(1j*pi*Ka*tm.^2);   
    % 匹配滤波输出信号
    s_jitter_range = pad_ifft(fft(s_jitter_range).*(h_f),N_pad); 
    s_jitter_range = abs(s_jitter_range);
    rho0_roll(i) = calcu3dB(abs(s_jitter_range),dx)/residul;
end

%%  绘图 (模仿原论文图5)
figure;
hold on;
plot(x_plot, rho0_yaw,'--r', 'LineWidth', 1.5, 'DisplayName', '偏航/俯仰向');
plot(x_plot, rho0_roll,'-b', 'LineWidth', 1.2, 'DisplayName', '滚动向');

% 图表格式化
xlim([-20, 10]);
ylim([0.90, 1.1]);
set(gca, 'XTick', [-20, -10, 0, 10]);
set(gca, 'YTick', 0.90:0.05:1.05);

xlabel('f_0 / Hz（dB）', 'FontSize', 12);
ylabel('归一化分辨率 \rho_0', 'FontSize', 12);
title('姿态指向抖动对 \rho_0 的影响', 'FontSize', 14);

% 坐标轴与图例美化
lgd = legend('show');
set(lgd, 'Location', 'southeast', 'Box', 'off', 'FontSize', 11);
ax = gca; ax.TickDir = 'in'; box on;legend('AutoUpdate','off');  
hold off;
% 关键频率点（Hz）
f_mark = [0.03, 0.3];
x_mark = 10*log10(f_mark);   % 转换为横坐标刻度

% 画垂直虚线
for i = 1:length(x_mark)
    xline(x_mark(i), '--', 'Color', 'k', 'LineWidth', 1.2);
    text(x_mark(i), 0.900, num2str(f_mark(i)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', ...
        'FontSize', 10);
end

%% 计算补零FFT
function S_out = pad_ifft(S_f, N_pad)
% 计算原始信号长度
N = length(S_f);
% 零频搬至中心
S_f_shifted = fftshift(S_f);
% 预留空间
S_f_pad = zeros(1,N_pad);
% 将信号放置在频带中心
S_f_pad(N_pad/2-N/2+1:N_pad/2+N/2) = S_f_shifted;
% 计算FFT并补偿幅度缩放
S_out = fftshift(ifft(ifftshift(S_f_pad)))*N_pad/N;
end
function width = calcu3dB(S_mag, dx)
[peak_val,peak_idx] = max(S_mag); 
target = peak_val/sqrt(2);       % 3dB主瓣对应目标峰值的1/sqrt(2)倍
% 向左搜索
idx_L = peak_idx;
while idx_L>1 && S_mag(idx_L)>target
    idx_L = idx_L - 1;
end
frac_L = (target - S_mag(idx_L)) / (S_mag(idx_L+1) - S_mag(idx_L));
xl = idx_L + frac_L;
% 向右搜索
idx_R = peak_idx;
while idx_R<length(S_mag) && S_mag(idx_R)>target
    idx_R = idx_R + 1;
end
frac_R = (target - S_mag(idx_R)) / (S_mag(idx_R-1) - S_mag(idx_R));
xr = idx_R - frac_R;
width = (xr - xl) * dx;
end



