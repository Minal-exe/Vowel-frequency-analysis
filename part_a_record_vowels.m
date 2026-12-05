%% ========================================================================
%  PART (a): Record or load the vowels at a known sampling frequency
%  BEC504 DSP Experiential Learning - Frequency Analysis of Human Speech
%
%  Run this part first. It reads recordings/a, e, i, o, u (.m4a .wav .mp3
%  .ogg .flac), converts them to 16 kHz and saves results/vowel_data.mat
%  for the other parts. Settings for all parts are kept in cfg below.
%  ========================================================================
clear; clc; close all;

%% Settings (used by every part)
cfg.vowels     = {'a','e','i','o','u'};
cfg.dataDir    = 'recordings';      % folder with the five recordings
cfg.outDir     = 'results';         % everything is saved here
cfg.recordNow  = false;             % true = record from the microphone
cfg.fsRec      = 16000;             % live recording rate (Hz)
cfg.recSec     = 2;                 % seconds per live recording
cfg.fsAna      = 16000;             % all signals are analysed at 16 kHz
cfg.frameMs    = 30;                % main frame length (ms)
cfg.Nfft       = 4096;              % DFT length (zero padded)
cfg.lpcOrder   = 18;                % LPC order = 2 + fs/1000
cfg.fmax       = 4000;              % plot range (Hz)
cfg.durStudyMs = [5 10 20 40 80];   % frame lengths for part (e)
cfg.refMs      = 40;                % reference frame for identification
cfg.studyVowel = 'a';               % vowel used in the frame-length plot

if ~exist(cfg.outDir, 'dir'),  mkdir(cfg.outDir);  end
if ~exist(cfg.dataDir, 'dir'), mkdir(cfg.dataDir); end
matfile = fullfile(cfg.outDir, 'vowel_data.mat');
logFile = fullfile(cfg.outDir, 'part_a_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);                     % copy the command window to a text file

%% Acquire the five vowels
nV     = numel(cfg.vowels);
sig    = cell(1, nV);               % cleaned signals
fsOrig = zeros(1, nV);              % original sampling rates
source = cell(1, nV);

for v = 1:nV
    name = cfg.vowels{v};
    if cfg.recordNow
        x = record_vowel(name, cfg.fsRec, cfg.recSec);
        fsOrig(v) = cfg.fsRec;
        audiowrite(fullfile(cfg.dataDir, [name '.wav']), x, cfg.fsRec);
        source{v} = 'recorded live';
    else
        file = find_audio(cfg.dataDir, name);
        if ~isempty(file)
            [x, fsOrig(v)] = audioread(file);
            x = mean(x, 2);                     % stereo to mono
            source{v} = file;
        else
            warning('No recording for /%s/, using a synthetic demo vowel.', name);
            [x, fsOrig(v)] = synth_vowel(name, cfg.fsAna, v);
            source{v} = 'synthetic demo';
        end
    end
    if fsOrig(v) ~= cfg.fsAna                   % bring all to 16 kHz
        x = fft_resample(x, fsOrig(v), cfg.fsAna);
    end
    x = x(:) - mean(x);                         % remove DC offset
    sig{v} = x / max(abs(x));                   % normalise to +/-1
end
fs = cfg.fsAna;

%% Print and plot
fprintf('=====================================================\n');
fprintf(' PART (a): input signals\n');
fprintf('=====================================================\n');
for v = 1:nV
    fprintf('  /%s/ : original fs = %5d Hz -> analysed at %d Hz, %.2f s, source: %s\n', ...
        cfg.vowels{v}, fsOrig(v), fs, numel(sig{v})/fs, source{v});
end
fprintf('\n');

fig0 = figure('Name', 'Recordings', 'Position', [40 40 900 800]);
for v = 1:nV
    t = (0:numel(sig{v})-1)'/fs;
    subplot(nV, 1, v);
    plot(t, sig{v}, 'Color', [0.2 0.4 0.8]);
    grid on; ylim([-1.05 1.05]); ylabel('Amplitude');
    title(sprintf('/%s/ recording, analysed at fs = %d Hz', cfg.vowels{v}, fs));
end
xlabel('Time (s)');
saveas(fig0, fullfile(cfg.outDir, 'fig0_recordings.png'));

save(matfile, 'cfg', 'sig', 'fs', 'fsOrig', 'source');
fprintf('Saved %s\n', matfile);
diary off;

%% ------------------------------ helper functions -------------------------
function y = fft_resample(x, fsIn, fsOut)
% Change the sampling rate by keeping the low DFT bins (ideal low-pass).
    x = x(:);  N = numel(x);  M = round(N*fsOut/fsIn);
    X = fft(x);  Y = zeros(M, 1);
    h = floor(min(N, M)/2);
    Y(1:h) = X(1:h);
    Y(M-h+2:M) = X(N-h+2:N);
    y = real(ifft(Y)) * (M/N);
end

function file = find_audio(folder, name)
% Look for <name>.wav/.m4a/.mp3/.ogg/.flac in the folder.
    file = '';
    ext = {'.wav', '.m4a', '.mp3', '.ogg', '.flac'};
    for i = 1:numel(ext)
        f = fullfile(folder, [name ext{i}]);
        if exist(f, 'file'), file = f; return; end
    end
end

function x = record_vowel(name, fs, sec)
% Record one vowel from the default microphone.
    rec = audiorecorder(fs, 16, 1);
    input(sprintf('Press Enter, then say a steady /%s/ for %d s ... ', name, sec), 's');
    recordblocking(rec, sec);
    x = getaudiodata(rec);
    fprintf('   recorded /%s/\n', name);
end

function [x, fs] = synth_vowel(name, fs, seed)
% Demo vowel: 120 Hz pulse train through three formant resonators.
    tab = struct('a', [730 1090 2440], 'e', [450 1950 2600], 'i', [270 2290 3010], ...
                 'o', [500 850 2400],  'u', [300 870 2240]);
    Fm = tab.(name);  Bw = [80 100 120];
    rng(seed);
    n  = round(1.0*fs);  t = (0:n-1)'/fs;
    f0 = 120*(1 + 0.01*sin(2*pi*5*t));
    ph = cumsum(f0/fs);
    e  = [0; diff(floor(ph))];
    y  = e;
    for q = 1:3
        r = exp(-pi*Bw(q)/fs);
        y = filter(1-r, [1 -2*r*cos(2*pi*Fm(q)/fs) r^2], y);
    end
    y = filter(1, [1 -0.9], y);
    y = [zeros(round(0.3*fs),1); y; zeros(round(0.3*fs),1)];
    y = y + 1e-3*max(abs(y))*randn(size(y));
    x = y / max(abs(y));
end