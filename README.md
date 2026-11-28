# Advanced-Tapering-Techniques-for-FFT-Based-Sample-Rate-Conversion

MATLAB implementation of FFT-based sample rate conversion and DDC taper analysis.

## MATLAB Scripts

### Code01 – Taper Generation and Impulse Response Analysis

Generates and evaluates the tapering windows used in the FFT-SRC framework (No Taper, Cosine, Hann, Blackman, Chebyshev, and DDC). The script compares their impulse responses and validates the taper implementations before using them in the SRC experiments.

---

### Code02 – Real Audio SRC Evaluation

Performs FFT-based sample rate conversion on real audio signals and compares the spectrograms obtained with different tapering methods.

---

### Code03 – Reference SRC Benchmark

Implements the reference FFT-SRC benchmark using a synthetic test signal and compares the performance of all tapering methods.

---

### Code04 – Time-Domain Ringing Analysis

Investigates the influence of spectral tapering techniques and transition bandwidths on time-domain ringing using a rectangular pulse signal.

The script compares the reconstructed waveforms with ideal aperiodic sinc interpolation, evaluates pre-ringing and post-ringing characteristics, and quantifies the total ringing duration (T150) at a relative amplitude threshold of −150 dB.

It also analyzes the temporal decay and far-tail attenuation of the investigated tapering techniques.

---

## Script Overview

| Code | File | Description |
|------|------|-------------|
| Code01 | compare_tapers_impulse_response.m | Taper generation and impulse response analysis |
| Code02 | Python_like_Figure_AUDIO_ALL_Heatmap.m | Real audio SRC evaluation |
| Code03 | Python_like_Figure_ALL_WINDOWS_Heatmap.m | Reference benchmark reproduction |
| Code04 | time_domain_analysis.m | Rectangular pulse reconstruction, ringing duration, and temporal decay analysis |

---

**Author:**  
Taha Abdessalem Merad
