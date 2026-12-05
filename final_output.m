%% ========================================================================
%  FINAL OUTPUT: summary of the whole experiment
%  Needs parts (a) to (e) to have been run (reads results/vowel_data.mat).
%  ========================================================================
clearvars;

matfile = fullfile('results', 'vowel_data.mat');
if ~exist(matfile, 'file'), error('Run parts (a) to (e) first.'); end
load(matfile);
if ~exist('correct', 'var'), error('Run part_e_frame_duration first.'); end
logFile = fullfile(cfg.outDir, 'final_output.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

nV = numel(cfg.vowels);  nD = numel(D);
F1all = arrayfun(@(r) getF(r.F,1), res);
F2all = arrayfun(@(r) getF(r.F,2), res);
[~, iF1] = max(F1all);  [~, iF2] = max(F2all);  [~, jF2] = min(F2all);

fprintf('######################  FINAL OUTPUT  ######################\n');
fprintf('Sampling: analysed at %d Hz | main frame %d ms (N = %d) | %d-point DFT\n', ...
    fs, cfg.frameMs, N, cfg.Nfft);
fprintf('\n  Vowel   F0(Hz)   F1(Hz)   F2(Hz)   F3(Hz)\n');
for v = 1:nV
    fprintf('   /%s/   %6.0f   %6.0f   %6.0f   %6.0f\n', cfg.vowels{v}, res(v).F0, ...
        getF(res(v).F,1), getF(res(v).F,2), getF(res(v).F,3));
end

ok1 = strcmp(cfg.vowels{iF1}, 'a');                % /a/ is the most open vowel
ok2 = any(strcmp(cfg.vowels{iF2}, {'i','e'}));     % a front vowel has the highest F2
ok3 = any(strcmp(cfg.vowels{jF2}, {'u','o'}));     % a back vowel has the lowest F2
fprintf('\n  Expected pattern vs measured:\n');
fprintf('   [%s] highest F1 is /a/        (measured: /%s/)\n', passLabel(ok1), cfg.vowels{iF1});
fprintf('   [%s] highest F2 is /i/ or /e/ (measured: /%s/)\n', passLabel(ok2), cfg.vowels{iF2});
fprintf('   [%s] lowest F2 is /u/ or /o/  (measured: /%s/)\n', passLabel(ok3), cfg.vowels{jF2});

fprintf('\n  Frame length study (identification against the %d ms reference):\n', cfg.refMs);
for d = 1:nD
    fprintf('   %3d ms : resolution %5.1f Hz, %d / %d vowels identified\n', ...
        D(d), fs/round(D(d)*1e-3*fs), correct(d), nV);
end
dFull = find(correct == nV, 1);
if isempty(dFull)
    fprintf('  No frame length identified all five vowels.\n');
else
    fprintf('  Shortest frame that identified all five vowels: %d ms\n', D(dFull));
end

fprintf('\n  Saved in "%s": fig0 to fig6 (.png), vowel_formants.csv,\n', cfg.outDir);
fprintf('  frame_duration_study.csv and one text log for each part\n');
fprintf('############################################################\n');
diary off;

%% ------------------------------ helper functions -------------------------
function s = passLabel(ok)
% Short pass/fail label for the printed checks.
if ok, s = 'OK   '; else, s = 'CHECK'; end
end

function v = getF(F, q)
% q-th formant, or NaN if it was not found.
if numel(F) >= q, v = F(q); else, v = NaN; end
end