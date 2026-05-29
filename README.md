# RPM Estimation Method

## Objective

Estimate shaft rotational speed directly from short-window vibration spectra on the sensor, under tight compute, memory, and energy constraints. The estimator is designed as a lightweight feature-extraction stage, not as a full tacholess order-tracking pipeline.

The primary output is:

- `rpmEstimate`: RPM value for the current window
- `rpmValid`: boolean validity flag

Invalid or ambiguous windows return `rpmEstimate = 0`.

## Context

- Input is a single-sided magnitude spectrum per axis, produced by the sensor-side FFT pipeline.
- The firmware target is tri-axial; the MATLAB prototype is validated on two co-located axes from the dataset.
- Cloud configuration provides the expected RPM range and decision thresholds.

## Method Summary

For each window, the estimator applies a constrained multi-hypothesis peak-selection procedure:

1. Restrict the search to a configured RPM frequency interval.
2. Extract the top-K local spectral peaks per axis, rather than a single maximum.
3. Merge nearby peaks across axes into candidate groups (`±1` bin tolerance).
4. Treat each group as an RPM hypothesis and evaluate it independently.
5. Select the winning hypothesis by a priority cascade.
6. Accept the winner only if its evidence is strong enough and it is not likely to be a harmonic of a lower-frequency fundamental.

## Why This Design

The estimator is intentionally heuristic:

- stronger than naive single-peak selection
- much cheaper than ridge tracking / probabilistic tacholess methods
- robust to axis disagreement, harmonic dominance, and local spectral clutter
- compatible with embedded deployment

The multi-candidate step is the key practical improvement over a pure dominant-peak approach: it allows a weaker but more physically consistent fundamental to survive when one axis is dominated by a harmonic or spurious line.

## Detailed Logic

### 1. Resolution Guard

If the configured RPM interval spans fewer than three FFT bins, the spectrum is considered too coarse for reliable discrimination and the function returns invalid.

### 2. Candidate Generation

Within the search interval, each axis contributes up to `rpmCandidatesPerAxis` local maxima, ranked by magnitude.

This prevents early commitment to a single axis-wise maximum.

### 3. Cross-Axis Grouping

All candidate bins are sorted and grouped using `±1` bin proximity. Each group is interpreted as one rotational-speed hypothesis.

### 4. Group Evaluation

For each group:

- the representative bin is the candidate with the largest magnitude in the group
- `peak-to-median ratio` is computed on the representative axis over the full RPM search band
- harmonic evidence is tested at `2f` and `3f`
- cross-axis support contributes to the score

Score definition:

- `+1` if `2f` is supported
- `+1` if `3f` is supported
- `+1` for each additional supporting axis beyond the first

### 5. Sub-Harmonic Rejection

The algorithm checks whether the selected peak is more likely to be a harmonic than the true fundamental. It inspects energy near `f/2` and marks the group as harmonic-derived if the sub-harmonic evidence exceeds a configurable threshold.

This reduces false acceptance of `2x` rotational components as RPM.

### 6. Winner Selection

Groups are ranked by the following priority:

1. ratio pass over ratio fail
2. non-harmonic over harmonic
3. higher score
4. higher cross-axis support
5. higher peak-to-median ratio
6. higher peak magnitude

### 7. Decision Rule

The selected group is accepted only if:

`rpmValid = ratioPass && (score >= 2) && ~isHarmonic`

Otherwise, the window is rejected and `rpmEstimate = 0`.

## Intended Behavior

The estimator is biased toward precision over recall:

- uncertain windows should be rejected
- harmonic-only evidence should not be enough
- agreement across axes is useful but not sufficient by itself in the 2-axis prototype

In the firmware setting, the RPM feature is one signal among several downstream condition-monitoring features. The validity flag is therefore as important as the numeric estimate.

## Non-Goals

This method does not attempt to:

- estimate a continuous speed trajectory across time
- perform full tacholess order tracking
- model acceleration dynamics explicitly
- resolve dense spectral mixtures beyond local heuristic ranking

Those are cloud-side or offline-analysis concerns, not sensor-side feature extraction concerns.
