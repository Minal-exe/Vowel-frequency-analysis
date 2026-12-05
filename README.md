# Vowel-frequency-analysis
MATLAB analysis of recorded vowels /a e i o u: 30 ms Hamming-windowed frames, DFT magnitude spectra, F0 and formant (F1-F3) estimation with LPC, F1-F2 vowel comparison, and how frame length (5-80 ms) affects spectral resolution

# Frequency Analysis of Human Speech for Vowel Identification

BEC504 Digital Signal Processing, Experiential Learning, V semester (A section), ECE, NIE, AY 2026-27.

Team: Minal P Gowda (4NI24EC076), Amaresh M Nagali (4NI24EC011), Lohith Kumar K (4NI24EC062).

The project records the vowels /a/, /e/, /i/, /o/ and /u/, cuts a 30 ms frame out of each, computes its DFT and finds the spectral peaks and formants (F1, F2, F3). It then compares the vowels on an F1-F2 chart and repeats the analysis for frames of 5, 10, 20, 40 and 80 ms to show how frame duration changes spectral resolution and whether the vowel can still be identified.

## What each part does

| Script | Problem part | What it does |
| --- | --- | --- |
| `parts/part_a_record_vowels.m` | (a) | Loads the five recordings, resamples them to 16 kHz, removes DC and normalises. Can also record from the microphone. |
| `parts/part_b_frame_and_dft.m` | (b) | Picks a 30 ms frame from the steady voiced part, applies a Hamming window, takes a 4096-point DFT and estimates F0. Prints the values used for the hand calculation. |
| `parts/part_c_spectrum_peaks.m` | (c) | Plots the magnitude spectra, finds the prominent peaks and estimates F1 to F3 from an LPC envelope. |
| `parts/part_d_compare_vowels.m` | (d) | Overlays the five envelopes, draws the F1-F2 vowel chart and prints the formant table. |
| `parts/part_e_frame_duration.m` | (e) | Repeats the analysis for 5, 10, 20, 40 and 80 ms frames and checks which vowels are still identified. |
| `parts/final_output.m` | summary | Prints the formant table, three pass/fail checks on the expected vowel pattern and the frame-length summary. |
| `parts/run_all_parts.m` | all | Runs the six scripts above in order. |
| `vowel_frequency_analysis.m` | all | The same program as one single script, if you prefer one file. |

Base MATLAB only, no toolboxes. Written for R2019b or newer (it uses `table` and `writetable`).

## Folder layout

```
vowel-frequency-analysis/
    README.md
    vowel_frequency_analysis.m
    parts/
        part_a_record_vowels.m
        part_b_frame_and_dft.m
        part_c_spectrum_peaks.m
        part_d_compare_vowels.m
        part_e_frame_duration.m
        final_output.m
        run_all_parts.m
    recordings/        a, e, i, o, u audio files
    results/           figures, CSV files and logs (created when you run)
```

## How to run

1. Put the `parts` folder and a `recordings` folder with the five audio files in one working folder.
2. Open MATLAB in that working folder (not inside `parts`, because `recordings` and `results` are looked up in the current folder), add `parts` to the path, and run the parts one at a time, in order:

```matlab
addpath('parts')
part_a_record_vowels
part_b_frame_and_dft
part_c_spectrum_peaks
part_d_compare_vowels
part_e_frame_duration
final_output
```

3. Or run everything in one go:

```matlab
run_all_parts
```

Each part saves its work to `results/vowel_data.mat`, and the next part loads it, so keep the order. Part (a) clears the workspace, so it is always the first one to run.

## Recordings

The audio was recorded by us on a phone in a quiet room, each vowel held steady for about two seconds. The files here are `a.m4a`, `e.m4a`, `i.m4a`, `o.m4a` and `u.m4a`. WAV, MP3, OGG and FLAC work as well. No external dataset is used.

To record from MATLAB instead, set `cfg.recordNow = true` at the top of `part_a_record_vowels.m`. It asks for each vowel in turn and saves 16 kHz files into `recordings`.

If the folder has no recordings at all, part (a) falls back to synthetic demo vowels so the pipeline still runs end to end. The Command Window says "synthetic demo" for each one when that happens.

## Settings you can change

All of them are in `cfg` at the top of `part_a_record_vowels.m`: the main frame length `frameMs` (30 ms), the DFT length `Nfft` (4096), the LPC order `lpcOrder` (18), the plot range `fmax` (4000 Hz) and the frame lengths for the resolution study `durStudyMs`.

## Results

Measured on our recordings with the 30 ms frame:

| Vowel | F0 (Hz) | F1 (Hz) | F2 (Hz) | F3 (Hz) |
| --- | --- | --- | --- | --- |
| /a/ | 90 | 546 | 914 | 2236 |
| /e/ | 95 | 415 | 2009 | 2685 |
| /i/ | 91 | 349 | 2143 | 2607 |
| /o/ | 96 | 375 | 880 | 2177 |
| /u/ | 101 | 381 | 848 | 2094 |

/a/ has the highest F1 (most open), /i/ the highest F2 (most front) and /u/ the lowest F2 (most back). /o/ and /u/ sit close together, so they are the pair most easily confused.

Frame length study, with vowels identified by their nearest (F1, F2) point from the 40 ms frame:

| Frame | N | Resolution fs/N | Vowels identified |
| --- | --- | --- | --- |
| 5 ms | 80 | 200 Hz | 3 / 5 |
| 10 ms | 160 | 100 Hz | 3 / 5 |
| 20 ms | 320 | 50 Hz | 4 / 5 |
| 40 ms | 640 | 25 Hz | 5 / 5 |
| 80 ms | 1280 | 12.5 Hz | 5 / 5 |

Harmonics (F0 near 90 Hz) only separate once the frame is longer than about 22 ms, and formant estimates settle from 40 ms. The 40 ms frame is the reference, so its 5/5 holds by construction. The 80 ms result is the independent check.

## Output files

All saved in `results`:

- `fig0_recordings.png`: the five recordings at 16 kHz
- `fig1_waveforms.png`: waveforms with the analysed frame marked in red
- `fig1b_frame_window_dft.png`: frame, Hamming window, windowed frame and DFT of /a/
- `fig2_magnitude_spectra.png`: DFT magnitude, LPC envelope, peaks and formants for each vowel
- `fig3_envelope_comparison.png`: the five envelopes on one axis
- `fig4_F1_F2_chart.png`: the F1-F2 vowel chart
- `fig5_frame_length_effect.png`: /a/ analysed with five frame lengths
- `fig6_formants_vs_frame_length.png`: F1 and F2 against frame length
- `vowel_formants.csv`, `frame_duration_study.csv`: the numbers behind the plots
- `vowel_data.mat`: the data passed from one part to the next (regenerated every run)

Parts (b) and (c) also print a "VALUES FOR MANUAL CHECK" block. Those numbers are the ones used for the hand calculations in the report.
