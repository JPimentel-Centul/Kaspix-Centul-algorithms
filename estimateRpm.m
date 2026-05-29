function [rpmEstimate, estValid, score, diagnostics] = estimateRpm(spectra, freqRes, binCount, config)
% spectra:   2 x binCount matrix (row 1 = X axis, row 2 = Y axis)
% freqRes:   frequency resolution (Hz)
% binCount:  number of bins in single-sided spectrum
% config:    struct with fields:
%   .rpmRangeMinHz         - lower bound of search range (Hz)
%   .rpmRangeMaxHz         - upper bound of search range (Hz)
%   .rpmPeakToMedianRatio  - minimum peak/median ratio
%   .harmonic2fToMedianRatio - minimum harmonic/local-median ratio at 2f
%   .harmonic3fToMedianRatio - minimum harmonic/local-median ratio at 3f
%   .rpmCandidatesPerAxis  - optional top-K local peaks per axis (default: 2)
%   .subHarmonicRatio      - optional sub-harmonic detection threshold (default: 2.0)
%   .weightPeakRatio       - optional scoring weight for peakRatio (default: 1.0)
%   .weightHarm2f          - optional scoring weight for harm2fRatio (default: 1.0)
%   .weightHarm3f          - optional scoring weight for harm3fRatio (default: 1.0)
%   .weightSupport         - optional scoring weight for support (default: 1.0)
%   .weightPenalty         - optional scoring weight for sub-harmonic penalty (default: 1.0)
%
% diagnostics: struct array with intermediate values from all evaluated groups.
%   All ratio features are raw (no normalization or saturation) so they can
%   be used directly as ML training features independent of config.
%
%   .peakBin             - bin index of the candidate peak
%   .peakFreqHz          - frequency of the candidate peak (Hz)
%   .peakRatio           - peak/median ratio (raw)
%   .harm2fRatio         - best harmonic/localMedian at 2f (raw)
%   .harm3fRatio         - best harmonic/localMedian at 3f (raw)
%   .subHarmRatio        - subpeak/median ratio at f/2 (raw)
%   .subHarmConfirmed    - true if f/2 has bidirectional harmonic confirmation
%   .subHarmPenalty      - sub-harmonic penalty feature: max(0, subHarmRatio-1) * confirmed
%   .score               - final additive score
%   .support             - number of axes in the group
%   .peakMedianPass      - peak-to-median check result
%   .winner              - true for the selected best candidate
%   .rpmEstimate         - RPM this candidate would produce (peakFreqHz * 60)
%   .estValid            - estimation validity (true only on the winner)

    rpmEstimate = 0;
    estValid = false;
    score = 0;
    diagnostics = emptyDiagnostics();

    % --- 1. Resolution guard ---
    if (config.rpmRangeMaxHz - config.rpmRangeMinHz) / freqRes < 3
        return;
    end

    % Search range bin indices
    binMin = max(ceil(config.rpmRangeMinHz / freqRes) + 1, 1);
    binMax = min(floor(config.rpmRangeMaxHz / freqRes) + 1, binCount);
    numAxes = size(spectra, 1);

    if binMax < binMin
        return;
    end

    % --- Optional parameters with defaults ---
    maxCandidatesPerAxis = 2;
    if isfield(config, 'rpmCandidatesPerAxis')
        maxCandidatesPerAxis = max(1, round(config.rpmCandidatesPerAxis));
    end

    subHarmonicThreshold = 2.0;
    if isfield(config, 'subHarmonicRatio')
        subHarmonicThreshold = config.subHarmonicRatio;
    end

    % Scoring weights (temporary defaults for calibration)
    wPeak    = 1.0; if isfield(config, 'weightPeakRatio'), wPeak    = config.weightPeakRatio; end
    wHarm2f  = 1.0; if isfield(config, 'weightHarm2f'),    wHarm2f  = config.weightHarm2f;    end
    wHarm3f  = 1.0; if isfield(config, 'weightHarm3f'),    wHarm3f  = config.weightHarm3f;    end
    wSupport = 1.0; if isfield(config, 'weightSupport'),   wSupport = config.weightSupport;   end
    wPenalty = 1.0; if isfield(config, 'weightPenalty'),    wPenalty = config.weightPenalty;    end

    harmonic2fToMedianRatio = config.harmonic2fToMedianRatio;
    harmonic3fToMedianRatio = config.harmonic3fToMedianRatio;

    % --- 2. Candidate search: top-K local peaks per axis ---
    candidateRows = [];
    for ax = 1:numAxes
        candidateBins = getTopCandidateBins(spectra(ax, :), binMin, binMax, ...
            maxCandidatesPerAxis);

        if ~isempty(candidateBins)
            candidateRows = [candidateRows; ...
                [candidateBins(:), repmat(ax, numel(candidateBins), 1)]]; %#ok<AGROW>
        end
    end

    if isempty(candidateRows)
        return;
    end

    % --- 3. Candidate grouping (within +/-1 bin) ---
    candidateRows = sortrows(candidateRows, 1);
    groups = struct('bins', {}, 'axes', {});

    currentBins = candidateRows(1, 1);
    currentAxes = candidateRows(1, 2);

    for k = 2:size(candidateRows, 1)
        candidateBin = candidateRows(k, 1);
        candidateAxis = candidateRows(k, 2);

        if abs(candidateBin - currentBins(1)) <= 1
            currentBins(end + 1, 1) = candidateBin; %#ok<AGROW>
            currentAxes(end + 1, 1) = candidateAxis; %#ok<AGROW>
        else
            groups(end + 1).bins = currentBins; %#ok<AGROW>
            groups(end).axes = currentAxes;

            currentBins = candidateBin;
            currentAxes = candidateAxis;
        end
    end

    groups(end + 1).bins = currentBins;
    groups(end).axes = currentAxes;

    % --- 4. Evaluate every group ---
    harmonicHalfWidth = 5;
    minLocalBins      = 7;

    bestScore = -inf;
    bestIdx   = 0;

    for g = 1:numel(groups)
        groupBins = groups(g).bins;
        groupAxes = groups(g).axes;

        % Find strongest peak in group
        peakBinGroup = groupBins(1);
        peakAxisGroup = groupAxes(1);
        peakMagGroup = 0;

        for m = 1:numel(groupBins)
            candidateBin = groupBins(m);
            candidateAxis = groupAxes(m);
            candidateMag = spectra(candidateAxis, candidateBin);

            if candidateMag > peakMagGroup
                peakMagGroup = candidateMag;
                peakBinGroup = candidateBin;
                peakAxisGroup = candidateAxis;
            end
        end

        % Peak-to-median ratio (raw)
        medianVal = median(spectra(peakAxisGroup, binMin:binMax));
        peakRatioGroup = peakMagGroup / max(medianVal, eps);
        peakMedianPassGroup = peakRatioGroup >= config.rpmPeakToMedianRatio;

        % Harmonic confirmation at 2f and 3f (raw ratios)
        [~, harm2fRatio] = harmonicPass(spectra, peakBinGroup, 2, ...
            binCount, harmonicHalfWidth, minLocalBins, harmonic2fToMedianRatio);
        [~, harm3fRatio] = harmonicPass(spectra, peakBinGroup, 3, ...
            binCount, harmonicHalfWidth, minLocalBins, harmonic3fToMedianRatio);

        % Cross-axis support
        supportGroup = numel(unique(groupAxes));

        % --- Sub-harmonic check at f/2 with bidirectional confirmation ---
        subHarmRatioGroup = 0;
        subHarmConfirmed = false;
        subBin = round((peakBinGroup - 1) / 2) + 1;

        if subBin >= binMin && subBin <= binMax
            subStart = max(subBin - 1, binMin);
            subEnd   = min(subBin + 1, binMax);
            subPeak  = 0;

            for ax = 1:numAxes
                subPeak = max(subPeak, max(spectra(ax, subStart:subEnd)));
            end

            searchMedian = median(spectra(peakAxisGroup, binMin:binMax));
            subHarmRatioGroup = subPeak / max(searchMedian, eps);

            if subHarmRatioGroup >= subHarmonicThreshold
                [subHarm2fPass, ~] = harmonicPass(spectra, subBin, 2, ...
                    binCount, harmonicHalfWidth, minLocalBins, harmonic2fToMedianRatio);
                subHarmConfirmed = subHarm2fPass;
            end
        end

        % --- Sub-harmonic penalty feature (raw, unweighted) ---
        % Only active when bidirectional confirmation exists.
        % The ML model determines the weight; no saturation or
        % attenuation is applied here.
        subHarmPenalty = max(0, subHarmRatioGroup - 1.0) * double(subHarmConfirmed);

        % --- Additive score using raw features ---
        scoreGroup = wPeak    * peakRatioGroup ...
                   + wHarm2f  * harm2fRatio ...
                   + wHarm3f  * harm3fRatio ...
                   + wSupport * (supportGroup - 1) ...
                   - wPenalty * subHarmPenalty;

        % All candidates compete by score. peakMedianPass only affects
        % estValid (output validity), not ranking eligibility.
        if scoreGroup > bestScore
            bestScore = scoreGroup;
            bestIdx = g;
        end

        % --- Store diagnostics (all raw, config-independent) ---
        diagnostics(g).peakBin          = peakBinGroup;
        diagnostics(g).peakFreqHz       = (peakBinGroup - 1) * freqRes;
        diagnostics(g).peakRatio        = peakRatioGroup;
        diagnostics(g).harm2fRatio      = harm2fRatio;
        diagnostics(g).harm3fRatio      = harm3fRatio;
        diagnostics(g).subHarmRatio     = subHarmRatioGroup;
        diagnostics(g).subHarmConfirmed = subHarmConfirmed;
        diagnostics(g).subHarmPenalty   = subHarmPenalty;
        diagnostics(g).score            = scoreGroup;
        diagnostics(g).support          = supportGroup;
        diagnostics(g).peakMedianPass   = peakMedianPassGroup;
        diagnostics(g).winner           = false;
        diagnostics(g).rpmEstimate      = (peakBinGroup - 1) * freqRes * 60;
        diagnostics(g).estValid         = false;
    end

    % --- 5. Final output ---
    if bestIdx == 0
        score = 0;
        return;
    end

    diagnostics(bestIdx).winner = true;
    score = max(bestScore, 0);

    peakBin = diagnostics(bestIdx).peakBin;
    fCandidate = (peakBin - 1) * freqRes;
    rpmEstimate = fCandidate * 60;

    % Decision: viable candidate with sufficient evidence
    estValid = diagnostics(bestIdx).peakMedianPass && (score >= 2);

    diagnostics(bestIdx).estValid = estValid;
end

function candidateBins = getTopCandidateBins(axisSpectrum, binMin, binMax, maxCandidates)
    searchBins = binMin:binMax;
    searchSpectrum = axisSpectrum(searchBins);
    n = numel(searchSpectrum);

    if n == 0
        candidateBins = [];
        return;
    end

    localMask = false(1, n);

    if n == 1
        localMask(1) = true;
    else
        localMask(1) = searchSpectrum(1) >= searchSpectrum(2);
        localMask(end) = searchSpectrum(end) > searchSpectrum(end - 1);

        if n > 2
            localMask(2:end-1) = ...
                (searchSpectrum(2:end-1) > searchSpectrum(1:end-2)) & ...
                (searchSpectrum(2:end-1) >= searchSpectrum(3:end));
        end
    end

    localIdx = find(localMask);

    if isempty(localIdx)
        [~, idx] = max(searchSpectrum);
        localIdx = idx;
    end

    [~, order] = sort(searchSpectrum(localIdx), 'descend');
    localIdx = localIdx(order);
    localIdx = localIdx(1:min(maxCandidates, numel(localIdx)));
    candidateBins = searchBins(localIdx);
end

function [pass, bestRatio] = harmonicPass(spectra, peakBin, multiple, binCount, ...
        harmonicHalfWidth, minLocalBins, harmonicToMedianRatio)
    numAxes = size(spectra, 1);
    harmonicBin = round(multiple * (peakBin - 1)) + 1;
    pass = false;
    bestRatio = 0;

    if harmonicBin > binCount
        return;
    end

    harmStart = max(harmonicBin - 1, 1);
    harmEnd   = min(harmonicBin + 1, binCount);
    localStart = max(harmonicBin - harmonicHalfWidth, 1);
    localEnd   = min(harmonicBin + harmonicHalfWidth, binCount);

    if (localEnd - localStart + 1) < minLocalBins
        return;
    end

    for ax = 1:numAxes
        harmMag = max(spectra(ax, harmStart:harmEnd));
        localMed = median(spectra(ax, localStart:localEnd));
        ratio = harmMag / max(localMed, eps);

        if ratio > bestRatio
            bestRatio = ratio;
        end

        if ratio >= harmonicToMedianRatio
            pass = true;
        end
    end
end

function d = emptyDiagnostics()
    d = struct( ...
        'peakBin', 0, ...
        'peakFreqHz', 0, ...
        'peakRatio', 0, ...
        'harm2fRatio', 0, ...
        'harm3fRatio', 0, ...
        'subHarmRatio', 0, ...
        'subHarmConfirmed', false, ...
        'subHarmPenalty', 0, ...
        'score', 0, ...
        'support', 0, ...
        'peakMedianPass', false, ...
        'winner', false, ...
        'rpmEstimate', 0, ...
        'estValid', false);
end
