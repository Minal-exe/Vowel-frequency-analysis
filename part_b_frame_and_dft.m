%% ========================================================================
%  PART (b): Select a short frame from each recording and calculate its DFT
%  Needs part_a_record_vowels to have been run (reads results/vowel_data.mat).
%  ========================================================================
clearvars;

matfile = fullfile('results', 'vowel_data.mat');
if ~exist(matfile, 'file'), error('Run part_a_record_vowels first.'); end
load(matfile);                                  % cfg, sig, fs, ...
clear res;                                      % start the results fresh
logFile = fullfile(cfg.outDir, 'part_b_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

nV   = numel(cfg.vowels);
N    = round(cfg.frameMs*1e-3*fs);              % samples per frame
Nfft = cfg.Nfft;
fAx  = (0:Nfft/2)' * fs / Nfft;                 % frequency of each DFT bin
w    = hamming_win(N);                          % Hamming window

%% Select the frame, window it and take the DFT
for v = 1:nV
    x = sig{v};
    centre = find_vowel_centre(x, fs);          % middle of the steady vowel
    [frame, st] = get_frame(x, centre, N);
    frame = frame - mean(frame);
    xw = frame .* w;                            % windowed frame
    X  = fft(xw, Nfft);                         % DFT
    mag = abs(X(1:Nfft/2+1));
    res(v).centre = centre;                     %#ok<SAGROW>
    res(v).start  = st;
    res(v).frame  = frame;
    res(v).xw     = xw;
    res(v).X      = X;
    res(v).magdB  = 20*log10(mag / max(mag) + eps);   % 0 dB at the peak
    res(v).F0     = estimate_f0(get_frame(x, centre, round(0.040*fs)), fs);
end

fprintf('=====================================================\n');
fprintf(' PART (b): frame selection and DFT\n');
fprintf('=====================================================\n');
fprintf('Frame = %d ms = %d samples, Hamming window, %d-point DFT\n', cfg.frameMs, N, Nfft);
fprintf('True resolution fs/N = %.2f Hz, bin spacing fs/Nfft = %.3f Hz\n\n', fs/N, fs/Nfft);
fprintf('  Vowel   frame starts at sample   F0 (Hz)\n');
for v = 1:nV
    fprintf('   /%s/    %10d             %6.1f\n', cfg.vowels{v}, res(v).start, res(v).F0);
end
fprintf('\n');

%% Plots: the selected frame on each waveform, and the steps for /a/
fig1 = figure('Name', 'Selected frames', 'Position', [40 40 900 800]);
for v = 1:nV
    t = (0:numel(sig{v})-1)'/fs;  st = res(v).start;
    subplot(nV, 1, v);
    plot(t, sig{v}, 'Color', [0.6 0.6 0.6]); hold on;
    plot(t(st:st+N-1), sig{v}(st:st+N-1), 'r'); hold off;
    grid on; ylim([-1.05 1.05]); ylabel('Amplitude');
    title(sprintf('/%s/ - selected %d ms frame in red', cfg.vowels{v}, cfg.frameMs));
end
xlabel('Time (s)');
saveas(fig1, fullfile(cfg.outDir, 'fig1_waveforms.png'));

tms  = (0:N-1)' / fs * 1e3;
fig1b = figure('Name', 'Frame, window and DFT of /a/', 'Position', [100 60 800 750]);
subplot(3,1,1);
plot(tms, res(1).frame); hold on;
plot(tms, w*max(abs(res(1).frame)), 'r--'); hold off; grid on;
title('/a/: selected frame and Hamming window'); ylabel('Amplitude');
subplot(3,1,2);
plot(tms, res(1).xw); grid on;
title('/a/: windowed frame'); xlabel('Time (ms)'); ylabel('Amplitude');
subplot(3,1,3);
plot(fAx, res(1).magdB); grid on; xlim([0 cfg.fmax]); ylim([-80 5]);
title('/a/: DFT magnitude'); xlabel('Frequency (Hz)'); ylabel('|X| (dB)');
saveas(fig1b, fullfile(cfg.outDir, 'fig1b_frame_window_dft.png'));

%% Values for the manual calculation (vowel /a/)
A = res(1);
fprintf('==================  VALUES FOR MANUAL CHECK  ==================\n');
fprintf('fs = %d Hz, Ts = %.4f ms\n', fs, 1e3/fs);
fprintf('Frame: T = %d ms -> N = fs*T = %d samples\n', cfg.frameMs, N);
fprintf('Resolution fs/N = %.4f Hz, bin spacing fs/Nfft = %.4f Hz\n', fs/N, fs/Nfft);
i1 = round((N-1)/4);  i2 = floor((N-1)/2);
fprintf('Hamming: w[0] = %.4f, w[%d] = %.4f, w[%d] = %.4f\n', w(1), i1, w(i1+1), i2, w(i2+1));

m   = floor(N/2);                               % 4-point DFT of 4 windowed samples
x4  = round(A.xw(m+1:m+4) * 1e4) / 1e4;
X4h = my_dft(x4);                               % direct summation (hand method)
X4f = fft(x4(:)).';                             % MATLAB built-in, as a row
fprintf('\n4-point DFT check on xw[%d..%d] of /%s/:\n', m, m+3, cfg.vowels{1});
fprintf('  x[n] = [%s]\n', sprintf(' %.4f', x4));
fprintf('   k      my_dft X[k]              fft X[k]               |X[k]|\n');
for k = 0:3
    fprintf('   %d   %8.4f %+8.4fj    %8.4f %+8.4fj    %8.4f\n', k, ...
        real(X4h(k+1)), imag(X4h(k+1)), real(X4f(k+1)), imag(X4f(k+1)), abs(X4f(k+1)));
end
fprintf('  max |my_dft - fft| = %.2e\n', max(abs(X4h - X4f)));

[~, kmax] = max(A.magdB(fAx <= cfg.fmax));
fprintf('\nStrongest DFT peak of /%s/: index %d -> k = %d -> f = k*fs/Nfft = %.2f Hz\n', ...
    cfg.vowels{1}, kmax, kmax-1, (kmax-1)*fs/Nfft);
fprintf('F0 = fs/L: lag L = %d samples -> F0 = %.2f Hz\n', round(fs/A.F0), A.F0);
fprintf('Harmonics resolved when T >= 2/F0 = %.1f ms\n', 2000/A.F0);
fprintf('================================================================\n\n');

save(matfile, 'res', 'N', 'fAx', '-append');
fprintf('Saved frames and DFTs to %s\n', matfile);
diary off;

%% ------------------------------ helper functions -------------------------
function w = hamming_win(N)
% Hamming window: 0.54 - 0.46 cos(2 pi n/(N-1))
    n = (0:N-1)';
    w = 0.54 - 0.46*cos(2*pi*n/(N-1));
end

function [frame, st] = get_frame(x, centre, N)
% N samples of x centred on sample 'centre'.
    st = centre - floor(N/2);
    st = max(1, min(st, numel(x) - N + 1));
    frame = x(st:st+N-1);
    frame = frame(:);
end

function c = find_vowel_centre(x, fs)
% Centre of the longest stretch with 10 ms energy above 10% of the maximum.
    win = round(0.01*fs);  nfr = floor(numel(x)/win);
    E = zeros(nfr, 1);
    for i = 1:nfr
        seg  = x((i-1)*win+1 : i*win);
        E(i) = sum(seg.^2);
    end
    act = double(E > 0.1*max(E));
    d = diff([0; act; 0]);
    s = find(d == 1);  e = find(d == -1) - 1;
    [~, k] = max(e - s);
    c = round(((s(k)-1)*win + 1 + e(k)*win) / 2);
end

function F0 = estimate_f0(x, fs)
% Pitch from the autocorrelation peak between 70 and 400 Hz.
    x  = x(:) - mean(x);  N = numel(x);
    nf = 2^nextpow2(2*N);
    r  = real(ifft(abs(fft(x, nf)).^2));          % r(1) is lag 0
    lagMin = floor(fs/400);  lagMax = min(ceil(fs/70), N-1);
    [~, i] = max(r(lagMin+1 : lagMax+1));
    L  = lagMin + i - 1;
    Lh = round(L/2);                              % avoid picking twice the period
    if Lh >= lagMin && r(Lh+1) > 0.85*r(L+1), L = Lh; end
    F0 = fs / L;
end

function X = my_dft(x)
% Direct DFT: X[k] = sum x[n] exp(-j 2 pi k n/N)
    x = x(:).';  N = numel(x);  X = zeros(1, N);
    for k = 0:N-1
        for n = 0:N-1
            X(k+1) = X(k+1) + x(n+1) * exp(-1j*2*pi*k*n/N);
        end
    end
end