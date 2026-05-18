%% 实验四：微波成像仿真与处理实验
%  点目标正侧视SAR成像 —— 加窗前后的对比分析
%  雷达原理 2026年春季学期

clear; close all; clc;

%% ==================== 参数设置（表1） ====================
c  = 3e8;              % 光速 (m/s)
fc = 8850e6;           % 中心频率 (Hz)
lambda = c / fc;       % 波长 (m)
R0 = 6.3e3;            % 场景中心斜距 (m)
Tp = 10e-6;            % 脉冲宽度 (s)
Br = 50e6;             % 发射带宽 (Hz)
Da = 2;                % 方位向天线孔径 (m)
v  = 115;              % 平台运动速度 (m/s)
PRF = 500;             % 脉冲重复频率 (Hz)
Fs = 64e6;             % 采样频率 (MHz)

%% ==================== 派生参数 ====================
gamma = Br / Tp;                    % 调频率 (Hz/s)
Ka    = -2 * v^2 / (lambda * R0);   % 方位向多普勒调频率 (Hz/s)
rho_r = c / (2 * Br);               % 距离向理论分辨率 (m)
rho_a = Da / 2;                     % 方位向理论分辨率 (m)
Ls = lambda * R0 / Da;              % 合成孔径长度 (m)
Ts = Ls / v;                        % 合成孔径时间 (s)
Bd = 2 * v / Da;                    % 多普勒带宽 (Hz)

fprintf('===== 派生参数 =====\n');
fprintf('波长 = %.4f m, 调频率 = %.2e Hz/s\n', lambda, gamma);
fprintf('多普勒调频率 Ka = %.2f Hz/s\n', Ka);
fprintf('合成孔径长度 = %.2f m, 时间 = %.4f s, 多普勒带宽 = %.2f Hz\n', Ls, Ts, Bd);
fprintf('距离向理论分辨率 = %.2f m, 方位向理论分辨率 = %.2f m\n', rho_r, rho_a);

%% ==================== 坐标轴构建 ====================
Na = 1024;
eta = (-Na/2 : Na/2-1) / PRF;       % 方位向时间轴 (s)

Tr = 10e-6;
Nr = 2^nextpow2(Tr * Fs);
if Nr < 512, Nr = 512; end
dt = 1 / Fs;
tau0 = 2 * R0 / c;                  % 场景中心回波时延
t_fast = (-Nr/2 : Nr/2-1) * dt;     % 快时间轴 (相对 tau0)
R_axis = R0 + c * t_fast / 2;       % 绝对距离轴 (m)
range_offset = R_axis - R0;         % 相对距离轴 (m)
az_offset = eta * v;                % 方位位置轴 (m)

fprintf('方位向点数 Na = %d, 距离向点数 Nr = %d\n', Na, Nr);

%% ==================== 构造单点目标回波数据 ====================
fprintf('\n===== 构造回波数据 ... =====\n');

s_echo = zeros(Nr, Na);  % 回波矩阵 [距离向 × 方位向]

for m = 1:Na
    x_plat = v * eta(m);
    R_inst = sqrt(R0^2 + x_plat^2);
    tau = 2 * R_inst / c;
    tau_rel = tau - tau0;

    idx = abs(t_fast - tau_rel) <= Tp / 2;
    if any(idx)
        t_diff = (t_fast(idx) - tau_rel).';
        s_echo(idx, m) = exp(-1j * 4 * pi / lambda * R_inst) ...
                       .* exp(1j * pi * gamma * t_diff.^2);
    end
end

fprintf('回波数据构造完成: %d x %d\n', Nr, Na);

%% ==================== 距离向参考信号（加窗 & 不加窗） ====================
t_ref = (-Nr/2 : Nr/2-1).' * dt;
idx_ref = abs(t_ref) <= Tp/2;

% 不加窗（矩形窗）
s_ref_rect = zeros(Nr, 1);
s_ref_rect(idx_ref) = exp(1j * pi * gamma * t_ref(idx_ref).^2);
H_r_rect = conj(fft(ifftshift(s_ref_rect)));

% 加汉明窗
win_r = hamming(sum(idx_ref));
s_ref_hamm = zeros(Nr, 1);
s_ref_hamm(idx_ref) = win_r .* exp(1j * pi * gamma * t_ref(idx_ref).^2);
H_r_hamm = conj(fft(ifftshift(s_ref_hamm)));

%% ==================== 方位向参考信号（加窗 & 不加窗） ====================
eta_az = (-Na/2 : Na/2-1).' / PRF;
theta = v * eta_az / R0;
aa = (sinc(Da * theta / lambda)).^2;

% 不加窗：仅用天线方向图
s_ref_az_rect = aa .* exp(1j * pi * Ka * eta_az.^2);
H_az_rect = conj(fft(ifftshift(s_ref_az_rect)));

% 加汉明窗：天线方向图 × 汉明窗
win_a = hamming(Na);
s_ref_az_hamm = win_a .* aa .* exp(1j * pi * Ka * eta_az.^2);
H_az_hamm = conj(fft(ifftshift(s_ref_az_hamm)));

%% ==================== 定义二维脉冲压缩函数 ====================
process2D = @(H_r, H_az) deal( ...
    fftshift(ifft(fft(ifftshift(s_echo, 1), [], 1) .* H_r, [], 1), 1), ...  % 距离压缩
    @(s_rc) fftshift(ifft(fft(ifftshift(s_rc, 2), [], 2) .* H_az.', [], 2), 2) );  % 方位压缩

%% ==================== 处理：不加窗 ====================
fprintf('\n===== 处理：不加窗（矩形窗）... =====\n');
[s_rc_rect, azComp_rect] = process2D(H_r_rect, H_az_rect);
s_rd_rect = azComp_rect(s_rc_rect);

%% ==================== 处理：加汉明窗 ====================
fprintf('===== 处理：加汉明窗 ... =====\n');
[s_rc_hamm, azComp_hamm] = process2D(H_r_hamm, H_az_hamm);
s_rd_hamm = azComp_hamm(s_rc_hamm);

%% ==================== 测量分辨率 ====================
measureWidth = @(profile, axis_vals) deal( ...
    (find(profile(1:find(profile==max(profile),1)) <= 1/sqrt(2), 1, 'last')), ...
    abs(axis_vals(find(profile(find(profile==max(profile),1):end) <= 1/sqrt(2), 1, 'first') ...
        + find(profile==max(profile),1) - 1) - axis_vals( ...
        find(profile(1:find(profile==max(profile),1)) <= 1/sqrt(2), 1, 'last'))));

% 距离向
[~, idx_az_ctr] = min(abs(eta));
rp_rect = abs(s_rc_rect(:, idx_az_ctr)); rp_rect = rp_rect / max(rp_rect);
rp_hamm = abs(s_rc_hamm(:, idx_az_ctr)); rp_hamm = rp_hamm / max(rp_hamm);

fprintf('\n===== 分辨率对比 =====\n');
fprintf('【不加窗】距离向-3dB宽度: 约 %.2f m  |  ', ...
    abs(range_offset(find(rp_rect(find(rp_rect==1,1):end)<=1/sqrt(2),1,'first')+find(rp_rect==1,1)-1) ...
    - range_offset(find(rp_rect(1:find(rp_rect==1,1))<=1/sqrt(2),1,'last'))));

[~, rpk_r] = max(max(abs(s_rd_rect), [], 2));
azp_rect = abs(s_rd_rect(rpk_r, :)); azp_rect = azp_rect / max(azp_rect);
[~, azpk_r] = max(azp_rect);
l_r = find(azp_rect(1:azpk_r)<=1/sqrt(2),1,'last');
ri_r = find(azp_rect(azpk_r:end)<=1/sqrt(2),1,'first')+azpk_r-1;
if isempty(l_r), l_r=1; end; if isempty(ri_r), ri_r=length(azp_rect); end
fprintf('方位向-3dB宽度: %.2f m\n', abs(az_offset(ri_r)-az_offset(l_r)));

fprintf('【加窗后】距离向-3dB宽度: 约 %.2f m  |  ', ...
    abs(range_offset(find(rp_hamm(find(rp_hamm==1,1):end)<=1/sqrt(2),1,'first')+find(rp_hamm==1,1)-1) ...
    - range_offset(find(rp_hamm(1:find(rp_hamm==1,1))<=1/sqrt(2),1,'last'))));

[~, rpk_h] = max(max(abs(s_rd_hamm), [], 2));
azp_hamm = abs(s_rd_hamm(rpk_h, :)); azp_hamm = azp_hamm / max(azp_hamm);
[~, azpk_h] = max(azp_hamm);
l_h = find(azp_hamm(1:azpk_h)<=1/sqrt(2),1,'last');
ri_h = find(azp_hamm(azpk_h:end)<=1/sqrt(2),1,'first')+azpk_h-1;
if isempty(l_h), l_h=1; end; if isempty(ri_h), ri_h=length(azp_hamm); end
fprintf('方位向-3dB宽度: %.2f m\n', abs(az_offset(ri_h)-az_offset(l_h)));

fprintf('距离向理论分辨率: %.2f m, 方位向理论分辨率: %.2f m\n', rho_r, rho_a);

%% ==================== 图1：一维距离像对比 ====================
figure('Name', '一维距离像对比', 'Position', [50, 100, 1100, 500]);

subplot(1,2,1);
plot(range_offset, 20*log10(rp_rect + 1e-16), 'b-', 'LineWidth', 1.5);
xlabel('距离向 (相对场景中心) / m'); ylabel('归一化幅度 / dB');
title('不加窗（矩形窗）一维距离像');
grid on; xlim([-40, 40]); ylim([-50, 5]);
yline(-3, 'r--', 'LineWidth', 1);

subplot(1,2,2);
plot(range_offset, 20*log10(rp_hamm + 1e-16), 'b-', 'LineWidth', 1.5);
xlabel('距离向 (相对场景中心) / m'); ylabel('归一化幅度 / dB');
title('加汉明窗一维距离像');
grid on; xlim([-40, 40]); ylim([-50, 5]);
yline(-3, 'r--', 'LineWidth', 1);

sgtitle('点目标正侧视SAR一维距离像 — 加窗前后的对比');

%% ==================== 图2：二维RD成像结果对比 ====================
figure('Name', '二维RD成像对比', 'Position', [100, 30, 1300, 550]);

rd2dB = @(x) 20*log10(abs(x)/max(abs(x(:))) + 1e-16);

subplot(1,2,1);
imagesc(az_offset, R_axis, rd2dB(s_rd_rect));
colormap('jet'); colorbar; axis xy;
caxis([-40, 0]);
xlim([-30, 30]); ylim([R0-20, R0+20]);
xlabel('方位向 / m'); ylabel('距离向 / m');
title('不加窗（矩形窗）二维RD成像');

subplot(1,2,2);
imagesc(az_offset, R_axis, rd2dB(s_rd_hamm));
colormap('jet'); colorbar; axis xy;
caxis([-40, 0]);
xlim([-30, 30]); ylim([R0-20, R0+20]);
xlabel('方位向 / m'); ylabel('距离向 / m');
title('加汉明窗二维RD成像');

sgtitle('点目标正侧视SAR二维RD成像结果 — 加窗前后的对比');

fprintf('\n===== 仿真完成（单目标） =====\n');

%% ==================== 三个点目标：构造回波 & 二维成像 ====================
fprintf('\n========== 三个点目标仿真 ==========\n');

% 三个目标位置 [斜距 R (m), 方位位置 x (m)]
targets = [R0-8, -8;    % 目标1：左上方
           R0,    0;    % 目标2：中心
           R0+8,  +8];  % 目标3：右下方

fprintf('目标位置:\n');
for k = 1:3
    fprintf('  目标%d: 斜距 %.0f m, 方位 %+.0f m\n', k, targets(k,1), targets(k,2));
end

% 构造三目标回波（叠加）
s_echo3 = zeros(Nr, Na);
for m = 1:Na
    x_plat = v * eta(m);
    for k = 1:3
        Rk = targets(k,1);
        xk = targets(k,2);
        R_inst = sqrt(Rk^2 + (x_plat - xk)^2);
        tau = 2 * R_inst / c;
        tau_rel = tau - tau0;

        idx = abs(t_fast - tau_rel) <= Tp / 2;
        if any(idx)
            t_diff = (t_fast(idx) - tau_rel).';
            s_echo3(idx, m) = s_echo3(idx, m) ...
                + exp(-1j * 4 * pi / lambda * R_inst) ...
                .* exp(1j * pi * gamma * t_diff.^2);
        end
    end
end
fprintf('三目标回波构造完成。\n');

% 距离压缩（对三目标回波应用已有滤波器）
fprintf('三目标距离向脉冲压缩 ...\n');
S_echo3 = fft(ifftshift(s_echo3, 1), [], 1);
s_rc3_rect = fftshift(ifft(S_echo3 .* H_r_rect, [], 1), 1);    % 不加窗
s_rc3_hamm = fftshift(ifft(S_echo3 .* H_r_hamm, [], 1), 1);    % 加窗

% 方位压缩
fprintf('三目标方位向脉冲压缩 ...\n');
S_rc3_az_rect = fft(ifftshift(s_rc3_rect, 2), [], 2);
s_rd3_rect = fftshift(ifft(S_rc3_az_rect .* H_az_rect.', [], 2), 2);

S_rc3_az_hamm = fft(ifftshift(s_rc3_hamm, 2), [], 2);
s_rd3_hamm = fftshift(ifft(S_rc3_az_hamm .* H_az_hamm.', [], 2), 2);

fprintf('三目标二维成像完成。\n');

% 输出三目标各峰值位置
fprintf('\n----- 三目标峰值检测 -----\n');
for w = 1:2
    if w == 1
        s_rd3 = s_rd3_rect;
        name = '不加窗';
    else
        s_rd3 = s_rd3_hamm;
        name = '加窗';
    end
    img = abs(s_rd3);
    img_dB = 20*log10(img/max(img(:)) + 1e-16);
    fprintf('[%s]\n', name);
    % 找三个局部峰值
    temp = img;
    for n = 1:3
        [~, idx] = max(temp(:));
        [r, c] = ind2sub([Nr, Na], idx);
        fprintf('  峰值%d: 距离 %.0f m (idx=%d), 方位 %.1f m (idx=%d), %.1f dB\n', ...
            n, R_axis(r), r, az_offset(c), c, img_dB(r,c));
        % 屏蔽当前峰值邻域 (20x20 范围)
        r1 = max(1, r-10); r2 = min(Nr, r+10);
        c1 = max(1, c-10); c2 = min(Na, c+10);
        temp(r1:r2, c1:c2) = 0;
    end
end

%% ==================== 图3：三目标二维RD成像对比 ====================
figure('Name', '三目标二维RD成像对比', 'Position', [50, 30, 1300, 550]);

subplot(1,2,1);
imagesc(az_offset, R_axis, rd2dB(s_rd3_rect));
colormap('jet'); colorbar; axis xy;
caxis([-40, 0]);
xlim([-25, 25]); ylim([R0-20, R0+20]);
xlabel('方位向 / m'); ylabel('距离向 / m');
title('三目标 不加窗（矩形窗）');

subplot(1,2,2);
imagesc(az_offset, R_axis, rd2dB(s_rd3_hamm));
colormap('jet'); colorbar; axis xy;
caxis([-40, 0]);
xlim([-25, 25]); ylim([R0-20, R0+20]);
xlabel('方位向 / m'); ylabel('距离向 / m');
title('三目标 加汉明窗');

sgtitle('三目标正侧视SAR二维RD成像 — 加窗前后的对比');

fprintf('\n===== 全部仿真完成 =====\n');
