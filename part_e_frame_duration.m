%% ========================================================================
%  PART (e): Effect of frame duration and spectral resolution
%  Needs part_c_spectrum_peaks (reads results/vowel_data.mat).
%  Repeats the analysis with 5, 10, 20, 40 and 80 ms frames.
%  ========================================================================
clearvars;

matfile = fullfile('results', 'vowel_data.mat');
if ~exist(matfile, 'file'), error('Run parts (a), (b) and (c) first.'); end
load(matfile);                                  % cfg, sig, res, fs ...
if ~exist('res', 'var') || ~isfield(res, 'F'), error('Run part_c_spectrum_peaks first.'); end
logFile = fullfile(cfg.outDir, 'part_e_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

nV   = numel(cfg.vowels);
Nfft = cfg.Nfft;
D    = cfg.durStudyMs;  nD = numel(D);

%% Formants and harmonic count for every vowel and frame length
F1d = nan(nV, nD);  F2d = nan(nV, nD);  nHarm = zeros(nV, nD);
for v = 1:nV
    for d = 1:nD
        Nd = round(D(d)*1e-3*fs);
        B  = analyse_frame(sig{v}, res(v).centre, Nd, max(Nfft, Nd), fs, cfg.lpcOrder);
        F1d(v,d) = getF(B.F,1);  F2d(v,d) = getF(B.F,2);
        nHarm(v,d) = count_harmonics(B.magdB, B.f, 1000, -25);
    end
end

%% Identify each vowel by the nearest (F1,F2) from the reference frame
iRef = find(D == cfg.refMs, 1);
ref  = [F1d(:,iRef) F2d(:,iRef)];
ident = cell(nV, nD);  correct = zeros(1, nD);
for d = 1:nD
    for v = 1:nV
        dist = sqrt((log(ref(:,1)) - log(F1d(v,d))).^2 + (log(ref(:,2)) - log(F2d(v,d))).^2);
        [~, k] = min(dist);
        if isnan(F1d(v,d)) || isnan(F2d(v,d)), ident{v,d} = '?';
        else, ident{v,d} = cfg.vowels{k}; end
        correct(d) = correct(d) + strcmp(ident{v,d}, cfg.vowels{v});
    end
end

%% Print the results
fprintf('=====================================================\n');
fprintf(' PART (e): frame duration vs spectral resolution\n');
fprintf('=====================================================\n');
fprintf('  T(ms)     N   fs/N(Hz)   main lobe 4fs/N(Hz)   correct IDs\n');
for d = 1:nD
    Nd = round(D(d)*1e-3*fs);
    fprintf('  %4d  %5d   %7.1f   %14.1f           %d / %d\n', D(d), Nd, fs/Nd, 4*fs/Nd, correct(d), nV);
end
fprintf('\n  Peaks resolved below 1 kHz (harmonics):\n  Vowel');
fprintf('%7d ms', D);  fprintf('\n');
for v = 1:nV
    fprintf('   /%s/ ', cfg.vowels{v});  fprintf('%10d', nHarm(v,:));  fprintf('\n');
end
fprintf('\n  F1/F2 (Hz) and identified vowel at each frame length:\n');
for v = 1:nV
    fprintf('   /%s/ :', cfg.vowels{v});
    for d = 1:nD
        fprintf('  %2dms %4.0f/%4.0f->%s', D(d), F1d(v,d), F2d(v,d), ident{v,d});
    end
    fprintf('\n');
end
fprintf('\n');

rowsD = cell(nD*nV, 8);  r = 0;
for d = 1:nD
    for v = 1:nV
        r = r + 1;  Nd = round(D(d)*1e-3*fs);
        rowsD(r,:) = {D(d), Nd, fs/Nd, cfg.vowels{v}, round(F1d(v,d)), ...
                      round(F2d(v,d)), nHarm(v,d), ident{v,d}};
    end
end
Td = cell2table(rowsD, 'VariableNames', {'Frame_ms','N','Resolution_Hz','Vowel', ...
    'F1_Hz','F2_Hz','PeaksBelow1kHz','IdentifiedAs'});
writetable(Td, fullfile(cfg.outDir, 'frame_duration_study.csv'));

%% Plot 1: one vowel analysed with every frame length
sv   = find(strcmp(cfg.vowels, cfg.studyVowel), 1);
fig5 = figure('Name', 'Frame length study', 'Position', [120 40 900 900]);
for d = 1:nD
    Nd = round(D(d)*1e-3*fs);
    B  = analyse_frame(sig{sv}, res(sv).centre, Nd, max(Nfft, Nd), fs, cfg.lpcOrder);
    Xn = fft(B.xw, Nd);                         % plain N-point DFT, no padding
    fn = (0:floor(Nd/2))' * fs / Nd;
    mn = 20*log10(abs(Xn(1:floor(Nd/2)+1)) / max(abs(B.X)) + eps);
    subplot(nD, 1, d);
    plot(B.f, B.magdB, 'Color', [0.2 0.4 0.8]); hold on;
    plot(fn, mn, 'k.', 'MarkerSize', 10); hold off;
    grid on; xlim([0 cfg.fmax]); ylim([-80 8]); ylabel('dB');
    title(sprintf('/%s/, T = %d ms, N = %d, \\Delta f = fs/N = %.0f Hz', ...
        cfg.studyVowel, D(d), Nd, fs/Nd));
    if d == 1, legend('zero-padded DFT', 'N-point DFT bins', 'Location', 'northeast'); end
end
xlabel('Frequency (Hz)');
saveas(fig5, fullfile(cfg.outDir, 'fig5_frame_length_effect.png'));

%% Plot 2: formant estimates against frame length
fig6 = figure('Name', 'Formants vs frame length', 'Position', [140 120 900 420]);
subplot(1,2,1); plot(D, F1d', '-o', 'LineWidth', 1.4); grid on;
xlabel('Frame length (ms)'); ylabel('F1 (Hz)'); title('F1 vs frame length');
legend(strcat('/', cfg.vowels, '/'), 'Location', 'best');
subplot(1,2,2); plot(D, F2d', '-o', 'LineWidth', 1.4); grid on;
xlabel('Frame length (ms)'); ylabel('F2 (Hz)'); title('F2 vs frame length');
saveas(fig6, fullfile(cfg.outDir, 'fig6_formants_vs_frame_length.png'));

save(matfile, 'D', 'F1d', 'F2d', 'nHarm', 'ident', 'correct', '-append');
fprintf('Saved the frame-length study to %s\n', matfile);
diary off;

%% ------------------------------ helper functions -------------------------
function A = analyse_frame(x, centre, N, Nfft, fs, p)
% Window one frame, take its DFT, fit an LPC envelope and find formants.
    [frame, ~] = get_frame(x, centre, N);
    frame = frame - mean(frame);
    w     = hamming_win(N);
    xw    = frame .* w;                           % windowed frame
    X     = fft(xw, Nfft);                        % DFT
    mag   = abs(X(1:Nfft/2+1));
    A.f     = (0:Nfft/2)' * fs / Nfft;
    A.magdB = 20*log10(mag / max(mag) + eps);     % 0 dB at the highest peak
    pe = [frame(1); frame(2:end) - 0.97*frame(1:end-1)];   % pre-emphasis
    a  = lpc_levinson(pe .* w, p);                         % LPC coefficients
    [A.F, ~, ~] = lpc_formants(a, fs);
    A.xw = xw;  A.X = X;
end

function [frame, st] = get_frame(x, centre, N)
% N samples of x centred on sample 'centre'.
    st = centre - floor(N/2);
    st = max(1, min(st, numel(x) - N + 1));
    frame = x(st:st+N-1);
    frame = frame(:);
end

function w = hamming_win(N)
% Hamming window: 0.54 - 0.46 cos(2 pi n/(N-1))
    n = (0:N-1)';
    w = 0.54 - 0.46*cos(2*pi*n/(N-1));
end

function a = lpc_levinson(x, p)
% LPC coefficients [1 a1 ... ap] by autocorrelation + Levinson-Durbin.
    x = x(:);  N = numel(x);
    r = zeros(p+1, 1);
    for k = 0:p
        r(k+1) = sum(x(1:N-k) .* x(1+k:N));
    end
    a = zeros(p+1, 1);  a(1) = 1;  E = r(1);
    for i = 1:p
        acc = r(i+1);
        for j = 1:i-1
            acc = acc + a(j+1) * r(i-j+1);
        end
        k = -acc / E;
        aPrev = a;
        for j = 1:i-1
            a(j+1) = aPrev(j+1) + k * aPrev(i-j+1);
        end
        a(i+1) = k;
        E = E * (1 - k^2);
    end
    a = a.';
end

function [F, B, z1] = lpc_formants(a, fs)
% Formants from the roots of A(z): F = angle*fs/(2 pi), B = -(fs/pi) ln|z|.
    z = roots(a);
    z = z(imag(z) > 0);
    F = angle(z) * fs / (2*pi);
    B = -(fs/pi) * log(abs(z));
    keep = F > 200 & F < 4500 & B < 400;          % drop spurious roots
    z = z(keep);  F = F(keep);  B = B(keep);
    [F, order] = sort(F);  B = B(order);  z = z(order);
    if isempty(z), z1 = NaN; else, z1 = z(1); end
end

function n = count_harmonics(magdB, f, fmax, floorDb)
% Number of separate spectral peaks between 60 Hz and fmax.
    m = magdB(:);  k = numel(m);  f = f(:);
    idx = find(m(2:k-1) > m(1:k-2) & m(2:k-1) >= m(3:k)) + 1;
    top = max(m(f <= fmax));
    n = sum(f(idx) >= 60 & f(idx) <= fmax & m(idx) >= top + floorDb);
end

function v = getF(F, q)
% q-th formant, or NaN if it was not found.
    if numel(F) >= q, v = F(q); else, v = NaN; end
end