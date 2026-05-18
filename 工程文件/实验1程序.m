%% ==================== ʵ��һ����LFM�ź� �� ƥ���˲���� ====================
clear; clc; close all;

%% ==================== Part A������LFM + ˫��Ƶ�� + ƥ���˲� ====================

%% ========== A1������LFM�źţ��� ʱ�� + ˫��Ƶ�ף�dB��һ���� ==========
B = 10e6;          % ���� 10MHz
T = 10e-6;         % ʱ�� 10us
Fs = 40e6;         % ������ 40MHz
mu = B/T;          % ��Ƶ��
N = 1024;          % ��������
t = linspace(-T/2, T/2, N);

% ����LFM���ź�
s = exp(1j*pi*mu*t.^2);

% ʱ��ͼ
figure(1);
subplot(2,1,1);
plot(t*1e6, real(s), 'LineWidth',1);
xlabel('ʱ�� / \mus');
ylabel('ʵ��');
title('A1��LFM�ź� ʱ����');
grid on;

% ˫��Ƶ�� + dB��һ��
NFFT = N;
f = Fs/2 * linspace(-1, 1, NFFT);
S = fftshift(fft(s, NFFT));
S_amp = abs(S)/max(abs(S));       % ���ȹ�һ��
S_dB = 20*log10(S_amp);           % ת dB

subplot(2,1,2);
plot(f/1e6, S_dB, 'LineWidth',1);
xlabel('Ƶ�� / MHz');
ylabel('���� / dB');
title('A1��LFM�ź� ˫��Ƶ�ף�dB��һ����');
xlim([-20, 20]);
ylim([-60, 0]);
grid on;

%% ========== A2������ο��������� �ο�����˫��Ƶ�ף�dB��һ���� ==========
H = conj(fft(s, NFFT));   % ƥ���˲���Ƶ����
H_shift = fftshift(H);
H_amp = abs(H_shift)/max(abs(H_shift));
H_dB = 20*log10(H_amp);

figure(2);
plot(f/1e6, H_dB, 'LineWidth',1);
xlabel('Ƶ�� / MHz');
ylabel('���� / dB');
title('A2��ƥ��ο����� ˫��Ƶ�ף�dB��һ����');
xlim([-20, 20]);
ylim([-60, 0]);
grid on;

%% ========== A3��ƥ���˲� + ��sinc�Ա� + ���԰�� ==========
s_out = ifft(fft(s,NFFT) .* H);
s_out = fftshift(s_out);
t_out = linspace(-T/2, T/2, length(s_out));

% sinc�ο�
sinc_ref = sinc( B * t_out );

% dB��һ��
amp_out = 20*log10(abs(s_out)/max(abs(s_out)));
amp_sinc = 20*log10(abs(sinc_ref)/max(abs(sinc_ref)));

figure(3);
plot(t_out*1e6, amp_out, 'b', 'LineWidth',1.5);
hold on;
plot(t_out*1e6, amp_sinc, 'r--', 'LineWidth',1.5);
xlim([-1, 1]);
xlabel('ʱ�� / \mus');
ylabel('���� / dB');
title('A3��ƥ���˲��������sinc�Աȣ�');
legend('��ѹ���','sinc����');
grid on;

% �������԰��
peak = max(abs(s_out));
sidelobe = max(abs(s_out(abs(t_out) > 0.1e-6)));
PSLR_A = 20*log10(sidelobe/peak);

fprintf('==================================================\n');
fprintf('              ʵ��һ A���� ���\n');
fprintf('==================================================\n');
fprintf('���԰�� = %.2f dB\n', PSLR_A);
fprintf('������� �� %.2f us\n', 1/(B)/1e6);
fprintf('==================================================\n\n');


%% ==================== Part B��ƥ���˲���Ŀ���� ====================

%% 1. ��ȡ���ݣ����� + �ز� IQ��·��
tx_data = load('transmit_data.txt');
I_tx = tx_data(:,1);
Q_tx = tx_data(:,2);
s_tx = I_tx + 1j*Q_tx;
N_tx = length(s_tx);

rx_data = load('echo_data.txt');
I_rx = rx_data(:,1);
Q_rx = rx_data(:,2);
s_rx = I_rx + 1j*Q_rx;
N_rx = length(s_rx);

%% 2. ϵͳ����
Fs_B = 40e6;          % ������ 40MHz
c = 3e8;              % ����
t_tx = (0:N_tx-1)/Fs_B;

%% ==================== B1�������ź� ʱ�� + Ƶ�� ====================
figure(4);
subplot(2,1,1);
plot(t_tx*1e6, real(s_tx), 'LineWidth',1);
xlabel('ʱ�� / \mus'); ylabel('ʵ��');
title('B1�������ź�ʱ����'); grid on;

NFFT1 = N_tx;
f1 = Fs_B/2 * linspace(-1,1,NFFT1);
S_TX = fftshift(fft(s_tx));
S_B_amp = abs(S_TX) / max(abs(S_TX));
S_B_dB = 20*log10(S_B_amp + eps);

subplot(2,1,2);
plot(f1/1e6, S_B_dB, 'LineWidth',1);
xlabel('Ƶ�� / MHz'); ylabel('���� / dB');
title('B1�������ź�Ƶ�ף�dB��һ����');
xlim([-20,20]); ylim([-60,0]); grid on;

%% ==================== B2���ο�������ϵͳ������Ƶ�� ====================
N_fft = N_rx;
s_tx_pad = [s_tx; zeros(N_fft - N_tx, 1)];
S_TX_PAD = fft(s_tx_pad);
H_B = conj(S_TX_PAD);       % ϵͳ������ƥ���˲�����

figure(5);
f2 = Fs_B/2 * linspace(-1,1,N_fft);
H_B_shift = fftshift(H_B);
H_B_amp = abs(H_B_shift) / max(abs(H_B_shift));
H_B_dB = 20*log10(H_B_amp + eps);
plot(f2/1e6, H_B_dB, 'LineWidth',1);
xlabel('Ƶ�� / MHz'); ylabel('���� / dB');
title('B2���ο�����Ƶ�ף�dB��һ����');
xlim([-20,20]); ylim([-60,0]); grid on;

%% ==================== B3��ƥ���˲� + Ŀ���� ====================
s_rx_pad = [s_rx; zeros(N_fft - N_rx, 1)];
S_RX = fft(s_rx_pad);

% Ƶ����� �� ƥ���˲�
s_B_out = ifft(S_RX .* H_B);
s_B_out = fftshift(s_B_out);
amp_B_out = abs(s_B_out);

% ʱ���ᣨż�������������ƫ�ƣ�
if mod(N_fft, 2) == 0
    t_B_out = (-N_fft/2 : N_fft/2-1) / Fs_B;
else
    t_B_out = (-(N_fft-1)/2 : (N_fft-1)/2) / Fs_B;
end

% dB��һ��
amp_B_dB = 20*log10(amp_B_out / max(amp_B_out) + eps);

% ---- Ŀ���⣺���෶Χ��ȡ������ߵ�3�������� ----
max_target_time = 0.5e-6;
near_mask = t_B_out >= 0 & t_B_out <= max_target_time;
amp_near = amp_B_out;
amp_near(~near_mask) = 0;
[~, sort_idx] = sort(amp_near, 'descend');
top_idx = sort(sort_idx(1:3));
peak_times = t_B_out(top_idx);
pks = amp_B_out(top_idx);

% ---- ���԰�� & ������ȣ����ڷ����ź���������أ�----
N_auto = 2 * N_tx - 1;
s_auto_pad = [s_tx; zeros(N_auto - N_tx, 1)];
S_auto = fft(s_auto_pad);
R_tx = fftshift(ifft(S_auto .* conj(S_auto)));
amp_R = abs(R_tx);
t_R = (-(N_auto-1)/2 : (N_auto-1)/2) / Fs_B;

[main_peak, main_idx] = max(amp_R);

% ������ȣ�-4dB��
level_4dB = main_peak * 10^(-4/20);
left_idx = find(amp_R(1:main_idx) < level_4dB, 1, 'last');
right_idx = main_idx + find(amp_R(main_idx:end) < level_4dB, 1, 'first') - 1;
if isempty(left_idx), left_idx = 1; end
if isempty(right_idx), right_idx = N_auto; end
main_width = (right_idx - left_idx) / Fs_B;

% �԰��ƽ���ų����� 1.5�����ȣ�
guard_s = round(main_width * Fs_B * 1.5);
sidelobe_mask = true(N_auto, 1);
sidelobe_mask(main_idx-guard_s : main_idx+guard_s) = false;
sidelobe_mask(t_R <= 0) = false;
sidelobe_level = max(amp_R(sidelobe_mask));
PSLR_B = 20*log10(sidelobe_level / main_peak);

% ---- Ŀ����� ----
delta_t = diff(peak_times);
delta_R = c * delta_t / 2;

%% ---- B3 ��ͼ��ƥ���˲���� ----
figure(6);
plot(t_B_out*1e6, amp_B_dB, 'LineWidth', 1.5);
hold on;
xline(0, 'r--', 'LineWidth', 1);
xlabel('ʱ�� / \mus'); ylabel('���� / dB');
title(sprintf('B3��ƥ���˲����'));
xlim([0, 1.5]); ylim([-60, 5]); grid on;
hold off;

%% ==================== B���ֽ����� ====================
fprintf('==================================================\n');
fprintf('              ʵ��һ B���� ���\n');
fprintf('==================================================\n');
fprintf('���԰�� PSLR = %.2f dB\n', PSLR_B);
fprintf('������� (-4dB) = %.2f us (%.1f ��������)\n', main_width*1e6, main_width*Fs_B);
fprintf('\n��⵽��Ŀ��������%d\n', length(peak_times));
for i = 1:length(peak_times)
    fprintf('Ŀ�� %d��ʱ�� = %.4f us, ���� = %.2f m, ���� = %.1f (%.1f dB)\n', ...
        i, peak_times(i)*1e6, c*peak_times(i)/2, pks(i), 20*log10(pks(i)/max(amp_B_out)+eps));
end
fprintf('\nĿ�����룺\n');
for i = 1:length(delta_t)
    fprintf('  Ŀ��%d -> Ŀ��%d��%.2f m\n', i, i+1, delta_R(i));
end
fprintf('==================================================\n');
