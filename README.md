# ECG Signal Denoising — Master's Thesis Project

**Power Line Interference, Baseline Wander and EMG Noises Filtering from ECG Signal**

Master's thesis in Electronics of Embedded Systems (ESE), Ferhat Abbas University Sétif 1, Algeria — defended 7 July 2025.

- **Authors:** Achraf Semcha & Khayreddine Achacha
- **Supervisor:** Prof. Ferhat Hamida Abdelhak
- **Department:** Electronics, Faculty of Technology

## The problem

The electrocardiogram (ECG) is a key, non-invasive tool for diagnosing heart conditions, but recorded ECG signals are frequently corrupted by noise that can hide clinically important features. This project studies three common noise types:

1. **Baseline wander** — slow, low-frequency drift of the signal baseline
2. **Power-line interference** — 50 Hz interference from the electrical network
3. **EMG noise** — electromyographic noise from muscle contractions

## Approach

A clean ECG signal from the **ST long-term PhysioNet database** was corrupted with simulated noise components in Python, then several digital filtering techniques were implemented and compared. Performance was evaluated with the **signal-to-noise ratio (SNR, dB)**.

### Methods compared (thesis, Chapter III)

| Noise type | Methods compared | SNR noisy | SNR denoised |
|---|---|---|---|
| Baseline wander | Cuomo filter | −0.67 dB | 11.04 dB |
| Baseline wander | Savitzky–Golay filter | −0.67 dB | **11.11 dB** |
| Power-line (50 Hz) | Ahlström adaptive filter | −0.67 dB | 20.11 dB |
| Power-line (50 Hz) | Notch filter | −0.67 dB | **26.73 dB** |
| EMG noise | Window-based method | 9.90 dB | **11.57 dB** |
| EMG noise | Wavelet thresholding | 9.90 dB | 11.32 dB |

### Best-methods cascade (thesis result)

The three best-performing methods were then applied sequentially to one ECG signal corrupted by all three noises at once:

`Savitzky–Golay (baseline) → Notch 50 Hz (power line) → Window method (EMG)`

| Stage | SNR |
|---|---|
| Composite noisy ECG | −3.92 dB |
| After baseline removal | 3.55 dB |
| After 50 Hz removal | 6.51 dB |
| After EMG removal | **7.43 dB** |

Each stage improved SNR while preserving the ECG waveform morphology. EMG was the hardest noise to remove because it overlaps the useful signal frequencies.

## Code in this repository

`ecg_denoising.py` is the simulation code shared during the thesis work (latest version, June 2025), lightly formatted with comments — logic unchanged. It demonstrates an alternative cascade:

`Cuomo 2016 filter → Ahlström adaptive filter → LMS adaptive filter`

- Loads a PhysioNet ECG record with `wfdb` (record `s20071`, 250 Hz, 10 s)
- Simulates baseline drift (0.25 Hz), 50 Hz power-line noise and band-pass-filtered EMG noise
- Applies the three filters in sequence
- Plots clean / noisy / intermediate / final signals and prints SNR at each stage

> Note: the thesis's final best-methods cascade (Savitzky–Golay + Notch + Window) is documented above; the included script is the Cuomo/Ahlström/LMS simulation version from the project work. Both are part of the same study.

### Run it

```bash
pip install numpy scipy matplotlib wfdb
python ecg_denoising.py
```

You need the PhysioNet record `s20071` available locally (via the `wfdb` package / PhysioNet) for `wfdb.rdsamp` to load it.

## Tech stack

Python · NumPy · SciPy (`scipy.signal`) · Matplotlib · WFDB · PhysioNet ST long-term database · Digital signal processing (adaptive filtering, notch filtering, Savitzky–Golay, wavelet thresholding)

## Honest scope

- This is an academic simulation study on recorded PhysioNet data with simulated noise — not a medical device and not validated for clinical use.
- Future work proposed in the thesis: implement the best methods on embedded hardware (e.g. STM32, Raspberry Pi Pico) for portable, real-time ECG monitoring, considering execution time and memory constraints.

## Keywords

ECG denoising · baseline wander · power-line interference · EMG noise · signal processing · digital filtering · SNR · wavelet transform · adaptive filtering · PhysioNet
