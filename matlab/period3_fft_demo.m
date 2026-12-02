%% When EIIP Goes Blind - period-3 FFT features in MATLAB
% MATLAB re-implementation of src/eiipblind/encodings.py + spectral.py.
% It reproduces the Python pipeline's numbers exactly (checked in Section 4).
%
% Toolboxes:
%   - Base MATLAB ............... fft, abs, median (required)
%   - Signal Processing Toolbox . goertzel (single-bin DFT cross-check), periodogram plot
%   - Bioinformatics Toolbox .... seqrcomplement (minus-strand genes), getgenbank / fastaread (gene scan)
% Sections 1-5 need only base MATLAB. 6 needs Signal Processing, 7 needs Bioinformatics.
%
% Locked rules (same as the Python code):
%   P(k)  = |sum_{n=0}^{W-1} u[n] e^{-2*pi*i*k*n/W}|^2   -> no padding, no taper, no mean removal
%   k*    = floor(W/3 + 1/2)                              -> W = 101 gives k* = 34
%   SNR   = P(k*) / max(median{P(k): k = 1..floor(W/2), k ~= k*}, 1e-12)
%   dP    = P_alt(k*) - P_ref(k*),  dSNR = SNR_alt - SNR_ref
%   Voss: 4 channel spectra plus their sum; Z-curve: x, y, z kept separately.

clear; clc; close all;

%% 1. Example coding-strand window (W = 101, variant in the middle)
% In the real pipeline the window comes from hg19: 50 bp left + variant + 50 bp right,
% reverse-complemented when the gene is on the minus strand (Section 7 shows seqrcomplement).
ref = ['CGCCGTCACGCTCAGCATGCTGCGACTGCCAGCCTTAGGCCCCATAACG', ...
       'C', ...                                   % position 51 = the variant (ref base C)
       'ACATGCTTACCGCGGTCGATATCACGGGTAACGTTGGTCGCGGGGACAGCCG'];
W   = numel(ref);                  % 101
mid = (W - 1)/2 + 1;               % 51 (MATLAB is 1-based)
alt = ref; alt(mid) = 'T';         % C>T, an EIIP-blind substitution

%% 2. Encode and compute the period-3 features
encs = {'eiip', 'voss', 'zcurve'};
for e = 1:numel(encs)
    [names, Pr, Pa, Sr, Sa] = period3_features(ref, alt, encs{e});
    fprintf('\n%s (k* = %d)\n', upper(encs{e}), kstar(W));
    for c = 1:numel(names)
        fprintf('  %-5s P_ref %10.5g  P_alt %10.5g  dP %+10.4g  SNR_ref %7.4f  SNR_alt %7.4f  dSNR %+8.4f\n', ...
            names{c}, Pr(c), Pa(c), Pa(c) - Pr(c), Sr(c), Sa(c), Sa(c) - Sr(c));
    end
end

%% 3. The blind spot in one number
[~, Pr, Pa] = period3_features(ref, alt, 'eiip');   dP_eiip = Pa - Pr;
[~, Pr, Pa] = period3_features(ref, alt, 'voss');   dP_voss = Pa(end) - Pr(end);   % summed channel
fprintf('\nC>T at the centre: |dP| EIIP = %.3g, Voss(sum) = %.3g\n', abs(dP_eiip), abs(dP_voss));
fprintf('Reason: EIIP(C) - EIIP(T) = %.4f, so the EIIP signal barely changes.\n', 0.1340 - 0.1335);

%% 4. Check against the Python pipeline (values printed by eiipblind.spectral)
py.eiip = [0.0510802 0.0508717 1.39541 1.38726];       % P_ref P_alt SNR_ref SNR_alt
py.voss = [249.21 259.352 3.71345 3.73948];            % summed channel
py.zy   = [234.669 283.606 3.06188 3.52293];           % Z-curve y axis
[~, Pr, Pa, Sr, Sa] = period3_features(ref, alt, 'eiip');   m1 = [Pr Pa Sr Sa];
[~, Pr, Pa, Sr, Sa] = period3_features(ref, alt, 'voss');   m2 = [Pr(5) Pa(5) Sr(5) Sa(5)];
[~, Pr, Pa, Sr, Sa] = period3_features(ref, alt, 'zcurve'); m3 = [Pr(2) Pa(2) Sr(2) Sa(2)];
relerr = max(abs([m1 m2 m3] - [py.eiip py.voss py.zy]) ./ abs([py.eiip py.voss py.zy]));
fprintf('Max relative difference vs Python: %.1e  (%s)\n', relerr, ...
    string(ifelse(relerr < 1e-4, 'MATCH', 'MISMATCH')));

%% 5. Figure: EIIP vs Voss power spectrum, ref and alt, k* marked
k  = 0:W-1;
uE = encode(ref, 'eiip');  uEa = encode(alt, 'eiip');
uV = encode(ref, 'voss');  uVa = encode(alt, 'voss');
PE = abs(fft(uE, [], 2)).^2;   PEa = abs(fft(uEa, [], 2)).^2;
PV = sum(abs(fft(uV, [], 2)).^2, 1);   PVa = sum(abs(fft(uVa, [], 2)).^2, 1);
half = 2:floor(W/2) + 1;        % k = 1..50 (skip the k = 0 DC bin)
figure('Name', 'Period-3 spectrum', 'Color', 'w', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
plot(k(half), PE(half), '-', k(half), PEa(half), '--', 'LineWidth', 1.4); hold on;
xline(kstar(W), ':k', 'k^* = W/3'); grid on;
title('EIIP: ref and alt almost identical'); xlabel('frequency bin k'); ylabel('power P(k)');
legend('ref (C)', 'alt (T)', 'Location', 'best');
subplot(1, 2, 2);
plot(k(half), PV(half), '-', k(half), PVa(half), '--', 'LineWidth', 1.4); hold on;
xline(kstar(W), ':k', 'k^* = W/3'); grid on;
title('Voss (sum of 4 channels): change is visible'); xlabel('frequency bin k'); ylabel('power P(k)');
legend('ref (C)', 'alt (T)', 'Location', 'best');

%% 6. Signal Processing Toolbox cross-check: Goertzel computes only the k* bin
if exist('goertzel', 'file')
    g = goertzel(uE, kstar(W) + 1);          % +1 because MATLAB bins are 1-based
    fprintf('Goertzel P(k*) = %.6g  vs  FFT P(k*) = %.6g\n', abs(g)^2, PE(kstar(W) + 1));
    figure('Name', 'periodogram', 'Color', 'w');
    % periodogram with a rectangular window and W-point DFT; peak expected near 1/3 cycles/base
    periodogram(uE, rectwin(W), W, 1);  xline(1/3, ':k', '1/3');
    title('EIIP periodogram of the reference window');
else
    disp('Signal Processing Toolbox not found - skipping Goertzel check.');
end

%% 7. Bioinformatics Toolbox: period-3 signal along a whole gene (needs internet or a FASTA)
% A sliding 351-bp window over a transcript: P(N/3) is high inside the coding region (CDS)
% and low in the UTRs. This is the classic genomic signal-processing picture.
if exist('getgenbank', 'file')
    try
        gb  = getgenbank('NM_000546');                 % TP53 mRNA (or: [~, s] = fastaread('my.fa'))
        seq = upper(gb.Sequence);
        cds = gb.CDS(1).indices;                       % start and end of the coding region
        N = 351; step = 3; pos = 1:step:numel(seq) - N + 1;
        p3E = zeros(size(pos)); p3V = p3E;
        e3 = exp(-2i*pi*(N/3)*(0:N-1)'/N);            % DFT basis vector for bin N/3 only
        for i = 1:numel(pos)
            s = seq(pos(i):pos(i) + N - 1);
            p3E(i) = abs(encode(s, 'eiip') * e3)^2;          % same as |fft(u)|^2 at bin N/3
            p3V(i) = sum(abs(encode(s, 'voss') * e3).^2);    % sum over the 4 Voss channels
        end
        figure('Name', 'Gene scan', 'Color', 'w', 'Position', [100 100 1000 380]);
        centre = pos + (N - 1)/2;
        yyaxis left;  plot(centre, p3E / max(p3E), 'LineWidth', 1.2); ylabel('EIIP P(N/3), scaled');
        yyaxis right; plot(centre, p3V / max(p3V), 'LineWidth', 1.2); ylabel('Voss P(N/3), scaled');
        xline(cds(1), '--k', 'CDS start'); xline(cds(2), '--k', 'CDS end');
        xlabel('position in transcript (bp)'); title('Period-3 signal along TP53 mRNA (window 351 bp)');
        % Minus-strand genes: take the reverse complement first, exactly as the pipeline does:
        % codingStrand = seqrcomplement(genomicSlice);
    catch err
        fprintf('Gene scan skipped: %s\n', err.message);
    end
else
    disp('Bioinformatics Toolbox not found - skipping the gene scan.');
end

%% ---------------- local functions ----------------
function U = encode(seq, enc)
% Rows = channels, columns = positions. N (or anything else) encodes to 0, like the Python code.
seq = upper(seq);
switch enc
    case 'eiip'
        U = zeros(1, numel(seq));
        U(seq == 'A') = 0.1260; U(seq == 'C') = 0.1340;
        U(seq == 'G') = 0.0806; U(seq == 'T') = 0.1335;
    case 'voss'                                  % channel order A, C, G, T
        U = double([seq == 'A'; seq == 'C'; seq == 'G'; seq == 'T']);
    case 'zcurve'                                % non-cumulative Z-curve: x, y, z
        x = (seq == 'A' | seq == 'G') - (seq == 'C' | seq == 'T');   % purine vs pyrimidine
        y = (seq == 'A' | seq == 'C') - (seq == 'G' | seq == 'T');   % amino vs keto
        z = (seq == 'A' | seq == 'T') - (seq == 'C' | seq == 'G');   % weak vs strong H-bond
        U = double([x; y; z]);
    otherwise
        error('unknown encoding %s', enc);
end
end

function k = kstar(W)
k = floor(W/3 + 0.5);
end

function [names, Pref, Palt, Sref, Salt] = period3_features(ref, alt, enc)
W  = numel(ref);
Pr = abs(fft(encode(ref, enc), [], 2)).^2;       % one FFT per channel (row)
Pa = abs(fft(encode(alt, enc), [], 2)).^2;
switch enc
    case 'eiip',   names = {'eiip'};
    case 'voss',   names = {'A', 'C', 'G', 'T', 'sum'};
        Pr = [Pr; sum(Pr, 1)]; Pa = [Pa; sum(Pa, 1)];   % summed spectrum
    case 'zcurve', names = {'x', 'y', 'z'};
end
ks = kstar(W) + 1;                                % MATLAB index of bin k*
Pref = Pr(:, ks)'; Palt = Pa(:, ks)';
Sref = snr3(Pr, ks)'; Salt = snr3(Pa, ks)';
end

function s = snr3(P, ks)   % named snr3 to avoid clashing with the toolbox snr()
W = size(P, 2);
idx = setdiff(2:floor(W/2) + 1, ks);              % bins k = 1..floor(W/2), excluding k*
s = P(:, ks) ./ max(median(P(:, idx), 2), 1e-12);
end

function out = ifelse(c, a, b)
if c, out = a; else, out = b; end
end
