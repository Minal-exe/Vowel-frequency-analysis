%% ========================================================================
%  PART (c): Plot the magnitude spectrum and identify prominent peaks
%  Needs part_b_frame_and_dft (reads results/vowel_data.mat).
%  Marks the pitch harmonics (red triangles) and the formants F1-F3 (LPC).
%  ========================================================================
clearvars;

matfile = fullfile('results', 'vowel_data.mat');
if ~exist(matfile, 'file'), error('Run part_a and part_b first.'); end
load(matfile);                                  % cfg, sig, fs, res, N, fAx
if ~exist('res', 'var') || ~isfield(res, 'xw'), error('Run part_b_frame_and_dft first.'); end
logFile = fullfile(cfg.outDir, 'part_c_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

nV   = numel(cfg.vowels);
Nfft = cfg.Nfft;
w    = hamming_win(N);

%% LPC envelope, formants and spectral peaks for each vowel
for v = 1:nV
    frame = res(v).frame;
    pe = [frame(1); frame(2:end) - 0.97*frame(1:end-1)];   % pre-emphasis
    a  = lpc_levinson(pe .* w, cfg.lpcOrder);              % LPC coefficients
    H  = 1 ./ abs(fft(a, Nfft));                           % LPC envelope
    envdB = 20*log10(H(1:Nfft/2+1));
    res(v).envdB = envdB(:) - max(envdB) + 3;              % drawn 3 dB above the peaks
    [res(v).F, ~, res(v).z1] = lpc_formants(a, fs);        % F1, F2, F3 ...
    res(v).peaks = spectral_peaks(res(v).magdB, fAx, cfg.fmax, 0.6*res(v).F0, 8, -40);
end

%% Print the peaks
fprintf('=====================================================\n');
fprintf(' PART (c): prominent spectral peaks (0 - %d Hz)\n', cfg.fmax);
fprintf('=====================================================\n');
for v = 1:nV
    fprintf('  /%s/ : peaks at', cfg.vowels{v});
    fprintf(' %5.0f', fAx(res(v).peaks));
    fprintf(' Hz\n');
end
fprintf('\n');

%% Plot: DFT magnitude, LPC envelope, peaks and formants
fig2 = figure('Name', 'Magnitude spectra', 'Position', [60 40 900 900]);
for v = 1:nV
    A = res(v);
    subplot(nV, 1, v);
    plot(fAx, A.magdB, 'Color', [0.2 0.4 0.8]); hold on;      % DFT magnitude
    plot(fAx, A.envdB, 'k--', 'LineWidth', 1.4);               % LPC envelope
    plot(fAx(A.peaks), A.magdB(A.peaks), 'rv', 'MarkerFaceColor', 'r');
    for q = 1:min(3, numel(A.F))                               % mark F1-F3
        line([A.F(q) A.F(q)], [-80 5], 'Color', [0.85 0.33 0.1], ...
            'LineStyle', ':', 'LineWidth', 1.2);
        text(A.F(q), 2, sprintf(' F%d', q), 'Color', [0.85 0.33 0.1], 'FontWeight', 'bold');
    end
    hold off; grid on; xlim([0 cfg.fmax]); ylim([-80 8]); ylabel('|X| (dB)');
    title(sprintf('/%s/ : F0 = %.0f Hz, F1 = %.0f Hz, F2 = %.0f Hz', ...
        cfg.vowels{v}, A.F0, getF(A.F,1), getF(A.F,2)));
    if v == 1, legend('DFT magnitude', 'LPC envelope', 'Prominent peaks', 'Location', 'northeast'); end
end
xlabel('Frequency (Hz)');
saveas(fig2, fullfile(cfg.outDir, 'fig2_magnitude_spectra.png'));

%% Values for the manual calculation (first formant of /a/)
A = res(1);
fprintf('==================  VALUES FOR MANUAL CHECK  ==================\n');
if ~isempty(A.F) && ~isnan(real(A.z1))
    fprintf('F1 root of A(z): z = %.4f %+.4fj, |z| = %.4f, angle = %.4f rad\n', ...
        real(A.z1), imag(A.z1), abs(A.z1), angle(A.z1));
    fprintf('   F1 = angle*fs/(2*pi) = %.1f Hz, bandwidth = -(fs/pi)*ln|z| = %.1f Hz\n', ...
        angle(A.z1)*fs/(2*pi), -(fs/pi)*log(abs(A.z1)));
end
fprintf('================================================================\n\n');

save(matfile, 'res', '-append');
fprintf('Saved peaks and formants to %s\n', matfile);
diary off;

%% ------------------------------ helper functions -------------------------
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

function pk = spectral_peaks(magdB, f, fmax, minSep, nMax, floorDb)
% Largest local maxima, at least minSep Hz apart.
    m = magdB(:);  n = numel(m);  f = f(:);
    idx = find(m(2:n-1) > m(1:n-2) & m(2:n-1) >= m(3:n)) + 1;
    top = max(m(f <= fmax));
    idx = idx(f(idx) >= 50 & f(idx) <= fmax & m(idx) >= top + floorDb);
    [~, order] = sort(m(idx), 'descend');  idx = idx(order);
    keep = [];
    for i = 1:numel(idx)
        if isempty(keep) || all(abs(f(idx(i)) - f(keep)) >= minSep)
            keep(end+1) = idx(i); %#ok<AGROW>
        end
        if numel(keep) >= nMax, break; end
    end
    pk = sort(keep);
end

function v = getF(F, q)
% q-th formant, or NaN if it was not found.
    if numel(F) >= q, v = F(q); else, v = NaN; end
end