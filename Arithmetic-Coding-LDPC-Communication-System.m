clear; clc; close all;
%% Read text
file = fopen('Oliver_1.txt');
if file == -1, error('File not found'); end
message = fread(file,'*char')';
fclose(file);
%% Arithmetic coding
symbols = double(uint8(message));
[counts, ~] = histcounts(symbols,0:256);
counts(counts==0) = 1;
arith_bits = arithenco(symbols, counts);
fprintf("Original bits (ASCII) = %d\n", length(symbols)*8);
fprintf("After arithmetic coding bits = %d\n", length(arith_bits));
%%  LDPC Setup
% DVB-S2 standard parameters
K_ldpc = 32400;
N_ldpc = 64800;
H = dvbs2ldpc(1/2, 'sparse');
encCfg = ldpcEncoderConfig(H);
decCfg = ldpcDecoderConfig(H);
pad = mod(-length(arith_bits), K_ldpc);
arith_padded = [arith_bits, zeros(1, pad)];
numBlocks = length(arith_padded) / K_ldpc;
% LDPC Encoding
polar_bits = []; % Variable name kept same as base code to minimize changes
for b = 1:numBlocks
   info = arith_padded((b-1)*K_ldpc+1 : b*K_ldpc)';
   encoded_block = ldpcEncode(info, encCfg);
   polar_bits = [polar_bits; encoded_block]; % Column vector for now
end
polar_bits = polar_bits'; % Convert to row for modulation logic
%% BPSK Modulation
Fs = 25000;
Tb = 1e-3;
fc = 10000;
Eb = 1;
dt = 1/Fs;
N = length(polar_bits);
t = 0:dt:N*Tb-dt;
Stream = repelem(polar_bits, Tb/dt);
Stream(Stream==1) = -1;
Stream(Stream==0) = 1;
tx = sqrt((2*Eb)/Tb).*cos(2*pi*fc*t).*Stream;
%% SNR Loop
SNRdB_vec = 0:2:10;
BER_vec = zeros(size(SNRdB_vec));
for ii = 1:length(SNRdB_vec)
   SNR = SNRdB_vec(ii);
  
   %% AWGN Channel
   rx = awgn(tx,SNR,'measured');
  
   %% -BPSK Demodulation
   Mixer = sqrt((2*Eb)/Tb).*cos(2*pi*fc*t).*rx;
   LPF = lowpass(Mixer,1/Tb,Fs);
   start_idx = round(Tb/(2*dt));
   step_idx  = round(Tb/dt);
   soft_llr_raw  = LPF(start_idx:step_idx:end);
  
   % LDPC requires LLR (Log-Likelihood Ratio)
   % For BPSK: LLR = 4 * Eb/N0 * rx_signal
   llr_input = 4 * 10^(SNR/10) * soft_llr_raw;
  
   %%LDPC Decoding
   decoded_bits_vec = [];
   for b = 1:numBlocks
       block_llr = llr_input((b-1)*N_ldpc+1 : b*N_ldpc)';
       % LDPC Decoder
       dec_info = ldpcDecode(block_llr, decCfg, 50);
       decoded_bits_vec = [decoded_bits_vec; dec_info];
   end
   decoded_bits = decoded_bits_vec(1:length(arith_padded)-pad)';
  
   %% BER
   BER_vec(ii) = sum(decoded_bits ~= arith_bits) / length(arith_bits);
end
%% Arithmetic Decoding
decoded_symbols = arithdeco(double(decoded_bits), counts, length(symbols));
RecoveredMessage = char(decoded_symbols);
%% Results
ErrorRate = 100 * sum(RecoveredMessage ~= message) / length(message);
fprintf("\n======= RESULTS =======\n");
fprintf("LDPC: K=%d, N=%d, Blocks=%d\n", K_ldpc, N_ldpc, numBlocks);
fprintf("Final BER (SNR=%ddB) = %.6f\n", SNRdB_vec(end), BER_vec(end));
fprintf("Incorrect characters = %.2f %%\n", ErrorRate);
fprintf("======================\n");
if isequal(RecoveredMessage,message)
   disp("SUCCESS: Text correctly recovered.");
else
   disp("WARNING: Errors in recovered text.");
end

% Figure 1: BER Performance
figure('Color', 'w', 'Name', 'BER Performance');
semilogy(SNRdB_vec, BER_vec, '-bo', 'LineWidth', 2, 'MarkerFaceColor', 'b');
grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('LDPC Performance Curve');
% Figure 2: BPSK Signal Waveform
figure('Color', 'w', 'Name', 'Signal Waveform');
plot(tx(1:400), 'b', 'LineWidth', 1.5); hold on;
plot(rx(1:400), 'r', 'LineWidth', 0.5);
grid on;
legend('Clean Signal', 'Noisy Signal');
xlabel('Samples');
ylabel('Amplitude');
title('BPSK Signal Waveform (Time Domain)');

figure('Color', 'w', 'Name', 'Soft Decision Distribution');
histogram(soft_llr_raw, 50, 'FaceColor', [0.4 0.6 0.8]);
grid on;
xlabel('Soft Decision Value');
ylabel('Count');
title('Distribution of Received Values');

