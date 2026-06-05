function [] = M3CAGdemo(n,legendname,filename,comp)

t1=25000/5;
t2=28000/5;

t=t1/2000:1/2000:t2/2000;

Z_l=complex(20*0.1781598,20*3.1388);
Z_l_mag=abs(Z_l);
Z_l_ph=angle(Z_l);

Z_l_0=complex(20*2.952201,20*10.39898);
K = (Z_l_0-Z_l)/Z_l;


R_ag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):R_mmc1ag',1);
R_ag=R_ag(t1:t2);

X_ag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):X_mmc1ag',1);
X_ag=X_ag(t1:t2);

Z_ag=complex(R_ag,X_ag);
Z_ag_mag=abs(Z_ag);
Z_ag_ph=angle(Z_ag);

Immc_Aneg_mag=getDataFromAnalogName(filename,'Main(0):IM3C_mN',1);
Immc_Aneg_mag=Immc_Aneg_mag(t1:t2);

Immc_Aneg_ph=getDataFromAnalogName(filename,'Main(0):IM3C_pN',1);
Immc_Aneg_ph=Immc_Aneg_ph(t1:t2);

Immc_Aneg=Immc_Aneg_mag.*exp(1i.*(Immc_Aneg_ph));

Immc_A_0_mag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):I_mmc1m_0',1);
Immc_A_0_mag=Immc_A_0_mag(t1:t2);

Immc_A_0_ph=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):I_mmc1p_0',1);
Immc_A_0_ph=Immc_A_0_ph(t1:t2);
Immc_A_0=Immc_A_0_mag.*exp(1i.*(Immc_A_0_ph));


Immc_A_mag=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):I_mmc1ma',1);
Immc_A_mag=Immc_A_mag(t1:t2);

Immc_A_ph=getDataFromAnalogName(filename,'Main(0)\Protection_Panne_L2L(0):I_mmc1pa',1);
Immc_A_ph=Immc_A_ph(t1:t2);

Iwind_A_mag=getDataFromAnalogName(filename,"Main(0):IWind_mA",1);
Iwind_A_mag=Iwind_A_mag(t1:t2);

Iwind_A_ph=getDataFromAnalogName(filename,"Main(0):IWind_pA",1);
Iwind_A_ph=Iwind_A_ph(t1:t2);




Iwind_A=Iwind_A_mag.*exp(1i.*(Iwind_A_ph));
Immc_A=Immc_A_mag.*exp(1i.*(Immc_A_ph));

for i=1:t2-t1+1
    phi_add(i)=angle( (Iwind_A(i)+Immc_A(i)) / (Immc_A(i)+K*Immc_A_0(i)) );
    x1(i)=imag(Z_ag_mag(i)*exp(1i*(Z_ag_ph(i)-phi_add(i))));
    x2(i)=imag(Z_l_mag*exp(1i*(Z_l_ph-phi_add(i))));
    alpha(i)=x1(i)/x2(i);
end

% 
% for i=1:t2-t1+1
%     phi_add(i)=angle(Immc_Aneg(i)/(Immc_A(i)+K*Immc_A_0(i)));
%     x1(i)=imag(Z_ag_mag(i)*exp(1i*(Z_ag_ph(i)-phi_add(i))));
%     x2(i)=imag(Z_l_mag*exp(1i*(Z_l_ph-phi_add(i))));
%     alpha(i)=x1(i)/x2(i);
% end

alpha1=alpha;

% alpha1=smoothdata(alpha,"gaussian");

% % 进行EMD分解
% imf = emd(alpha1);
% plot(imf)
% % 提取最后一个IMF
% trend = imf(:, end);
% % 计算最后一个IMF的均值作为平稳值
% steady_value = mean(trend);
% % 可视化
% figure;
% subplot(2, 1, 1);
% plot(t, alpha1);
% title('原始序列');
% ylim([-1,1]);
% subplot(2, 1, 2);
% plot(t, trend);
% title('最后一个IMF（趋势分量）');
% hold on;
% plot(t, steady_value * ones(size(t)), 'r--');
% title('平稳值');
% legend('趋势分量', '平稳值');
% ylim([-1,1]);
% % 显示平稳值
% disp(['平稳值: ', num2str(steady_value)]);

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
        windowed_stable_values(i) = mean(alpha1(1:i));  % 初始部分窗 口长度不足
    else
        windowed_stable_values(i) = mean(alpha1(i-windowSamples+1:i));  % 计算时间窗内的平均值
    end
end

% 可视化
% figure;
% subplot(2, 1, 1);
% plot(t, alpha1);
% title('观测信号（平稳信号 + 噪音）');
% xlabel('时间 (s)');
% ylabel('幅值');
% ylim([-1,1])

% subplot(2, 1, 2);
plot(t, windowed_stable_values+comp,LineWidth=1.2,Color=legendname);

xlabel('Time / s');
ylabel('\alpha/pu');
ylim([0,3]);
xlim([2.5 2.8]);
% ylim([-30,-10]);
% xlim([2.56 2.58]);
legend('show',Location="northwest",FontName='Times New Roman');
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
