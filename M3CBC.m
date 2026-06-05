function [] = M3CBC(n,legendname,filename,comp)

t1=10000/1;
t2=11000/1;

t=t1/10000:1/10000:t2/10000;

R_bc=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):R_mmc1bc_l2l',1);
R_bc=R_bc(t1:t2);

X_bc=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):X_mmc1bc_l2l',1);
X_bc=X_bc(t1:t2);

Z_bc=complex(R_bc,X_bc);
Z_bc_mag=abs(Z_bc);
Z_bc_ph=angle(Z_bc);

Z_l=complex(10*0.1781598,10*3.1388);
Z_l_mag=abs(Z_l);
Z_l_ph=angle(Z_l);

Immc_Aneg_mag=getDataFromAnalogName(filename,'Main(0):Iwind_1',1);
Immc_Aneg_mag=Immc_Aneg_mag(t1:t2);
Immc_Aneg_ph=getDataFromAnalogName(filename,'Main(0):immcp1',1);
Immc_Aneg_ph=Immc_Aneg_ph(t1:t2);
Immc_Aneg=Immc_Aneg_mag.*exp(1i.*(Immc_Aneg_ph));

Immc_B_mag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):I_mmc1mb',1);
Immc_B_mag=Immc_B_mag(t1:t2);
Immc_B_ph=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):I_mmc1pb',1);
Immc_B_ph=Immc_B_ph(t1:t2);
Immc_B=Immc_B_mag.*exp(1i.*(Immc_B_ph));

Immc_C_mag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):I_mmc1mc',1);
Immc_C_mag=Immc_C_mag(t1:t2);
Immc_C_ph=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L_1(0):I_mmc1pc',1);
Immc_C_ph=Immc_C_ph(t1:t2);
Immc_C=Immc_C_mag.*exp(1i.*(Immc_C_ph));

for i=1:t2-t1+1
    phi_add(i)=angle(Immc_Aneg(i)/(Immc_B(i)-Immc_C(i)))+pi/2;
    x1(i)=imag(Z_bc_mag(i)*exp(1i*(Z_bc_ph(i)-phi_add(i))));
    x2(i)=imag(Z_l_mag*exp(1i*(Z_l_ph-phi_add(i))));
    alpha(i)=x1(i)/x2(i);
end

alpha1=alpha;

% %时间窗滑动
Fs = 10000;  % 采样率 10 kHz
% 初始化卡尔曼滤波器参数
A_kf = 1;  % 状态转移矩阵
H_kf = 1;  % 观测矩阵
Q_kf = 0.01;  % 过程噪声协方差
R_kf = 0.1;  % 观测噪声协方差
x_kf = 0;  % 状态初始值
P_kf = 1;  % 估计误差协方差初始值

% 滑动窗口长度和初始化结果向量
windowLength = 1e-3;  % 时间窗长度 20 ms
windowSamples = windowLength * Fs;  % 时间窗对应的样本数
stable_values = zeros(size(alpha1));  % 存储稳定值的向量

% 卡尔曼滤波器1
for i = 1:length(alpha1)
    % 预测步骤
    x_kf = A_kf * x_kf;
    P_kf = A_kf * P_kf * A_kf' + Q_kf;
    
    % 更新步骤
    K_kf = P_kf * H_kf' / (H_kf * P_kf * H_kf' + R_kf);
    x_kf = x_kf + K_kf * (alpha1(i) - H_kf * x_kf);
    P_kf = (1 - K_kf * H_kf) * P_kf;
    
    % 存储卡尔曼滤波后的稳定值
    stable_values(i) = x_kf;
end


% 取每个滑动窗口内的稳定值
windowed_stable_values = zeros(size(alpha1));
for i = 1:length(alpha1)
    if i <= windowSamples
        windowed_stable_values(i) = mean(alpha1(1:i));  % 初始部分窗口长度不足
    else
        windowed_stable_values(i) = mean(alpha1(i-windowSamples+1:i));  % 计算时间窗内的平均值
    end
end

% subplot(2, 1, 2);
plot(t, windowed_stable_values+comp,LineWidth=1.2,Color=legendname);

xlabel('Time / s');
ylabel('\alpha/pu');
% ylim([0.2,1.8]);
% xlim([t1/10000+0.05 t2/10000]);
ylim([0,8]);
xlim([t1/10000 t2/10000]);
legend('show',Location="northeast",FontName='Times New Roman');
set(gca, 'FontName', 'Times New Roman');

threshold_times = [];

% 设置判断阈值
t1_val = 0; % 下阈值
t2_val = 0.95; % 上阈值

% 遍历数据序列
for i = 1:length(windowed_stable_values)-(n-1)
    % 检查连续n个值是否在t1_val和t2_val之间
    if all(windowed_stable_values(i:i+n-1) > t1_val & windowed_stable_values(i:i+n-1) < t2_val)
        % 记录最后一个值对应的时间
        threshold_times = [threshold_times, t(i+n-1)];
    end
end

% 显示结果
disp('连续n个值在指定阈值之间的最后一个值对应时间:');
disp(threshold_times);

end

