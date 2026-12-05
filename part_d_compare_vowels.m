%% ========================================================================
%  PART (d): Compare the spectral patterns of the different vowels
%  Needs part_c_spectrum_peaks (reads results/vowel_data.mat).
%  ========================================================================
clearvars;

matfile = fullfile('results', 'vowel_data.mat');
if ~exist(matfile, 'file'), error('Run parts (a), (b) and (c) first.'); end
load(matfile);                                  % cfg, res, fAx, fs ...
if ~exist('res', 'var') || ~isfield(res, 'F'), error('Run part_c_spectrum_peaks first.'); end
logFile = fullfile(cfg.outDir, 'part_d_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

nV   = numel(cfg.vowels);
cols = lines(nV);

%% Plot 1: all spectral envelopes on one axis
fig3 = figure('Name', 'Vowel comparison', 'Position', [80 80 900 420]);
hold on;
for v = 1:nV
    e = res(v).envdB - max(res(v).envdB(fAx <= cfg.fmax));
    plot(fAx, e, 'LineWidth', 1.6, 'Color', cols(v,:));
end
hold off; grid on; xlim([0 cfg.fmax]); ylim([-60 3]);
xlabel('Frequency (Hz)'); ylabel('Envelope (dB, normalised)');
legend(strcat('/', cfg.vowels, '/'), 'Location', 'northeast');
title('Spectral envelopes of the five vowels');
saveas(fig3, fullfile(cfg.outDir, 'fig3_envelope_comparison.png'));

%% Plot 2: F1-F2 vowel chart (F2 on x, F1 on y, both axes reversed)
fig4 = figure('Name', 'F1-F2 chart', 'Position', [100 100 600 500]);
hold on;
for v = 1:nV
    plot(getF(res(v).F,2), getF(res(v).F,1), 'o', 'MarkerSize', 12, ...
        'MarkerFaceColor', cols(v,:), 'MarkerEdgeColor', 'k');
    text(getF(res(v).F,2), getF(res(v).F,1), sprintf('   /%s/', cfg.vowels{v}), 'FontSize', 13);
end
hold off; grid on;
set(gca, 'XDir', 'reverse', 'YDir', 'reverse');
xlabel('F2 (Hz)'); ylabel('F1 (Hz)');
title('F1-F2 vowel chart (front vowels left, open vowels bottom)');
saveas(fig4, fullfile(cfg.outDir, 'fig4_F1_F2_chart.png'));

%% Formant table
fprintf('=====================================================\n');
fprintf(' PART (d): formant summary (%d ms frame)\n', cfg.frameMs);
fprintf('=====================================================\n');
fprintf('  Vowel   F0(Hz)   F1(Hz)   F2(Hz)   F3(Hz)   F2-F1(Hz)\n');
rows = cell(nV, 6);
for v = 1:nV
    F = res(v).F;
    fprintf('   /%s/   %6.0f   %6.0f   %6.0f   %6.0f   %8.0f\n', cfg.vowels{v}, ...
        res(v).F0, getF(F,1), getF(F,2), getF(F,3), getF(F,2)-getF(F,1));
    rows(v,:) = {cfg.vowels{v}, round(res(v).F0), round(getF(F,1)), ...
        round(getF(F,2)), round(getF(F,3)), round(getF(F,2)-getF(F,1))};
end
T = cell2table(rows, 'VariableNames', {'Vowel','F0_Hz','F1_Hz','F2_Hz','F3_Hz','F2minusF1_Hz'});
writetable(T, fullfile(cfg.outDir, 'vowel_formants.csv'));

F1all = arrayfun(@(r) getF(r.F,1), res);
F2all = arrayfun(@(r) getF(r.F,2), res);
[~, iF1] = max(F1all);  [~, iF2] = max(F2all);  [~, jF2] = min(F2all);
fprintf('  Highest F1 (most open)  : /%s/\n', cfg.vowels{iF1});
fprintf('  Highest F2 (most front) : /%s/\n', cfg.vowels{iF2});
fprintf('  Lowest  F2 (most back)  : /%s/\n\n', cfg.vowels{jF2});
diary off;

%% ------------------------------ helper function --------------------------
function v = getF(F, q)
% q-th formant, or NaN if it was not found.
if numel(F) >= q, v = F(q); else, v = NaN; end
end