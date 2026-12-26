"""
ECG signal denoising simulation
================================
Master's thesis: "Power Line Interference, Baseline Wander and EMG
Noises Filtering from ECG Signal"
Electronics of Embedded Systems (ESE), Ferhat Abbas University
Setif 1, Algeria - defended 7 July 2025.

Authors:    Achraf Semcha & Khayreddine Achacha
Supervisor: Prof. Ferhat Hamida Abdelhak

This is the simulation code shared during the thesis work (latest
version, June 2025), lightly formatted with comments for readability.
The logic is unchanged from the original.

Pipeline demonstrated here:
    clean PhysioNet ECG
      + simulated baseline drift + 50 Hz power-line noise + EMG noise
      -> Cuomo 2016 filter
      -> Ahlstrom adaptive filter
      -> LMS adaptive filter
    SNR is printed at each stage.

Requires: numpy, scipy, matplotlib, wfdb, and the PhysioNet record
's20071' available locally.
"""

import numpy as np
import matplotlib.pyplot as plt
import wfdb
import scipy.signal
from math import cos, pi, log10

# --- Load a clean ECG record from PhysioNet (via wfdb) ---
def get_ecg_signal(sig_name='s20071', sampfrom=0, sampto=2500):
    signals, _ = wfdb.rdsamp(sig_name, sampfrom=sampfrom, sampto=sampto)
    return signals[:, 0]

# --- Simulate 50 Hz power-line interference ---
def power_line_noise(frq=250, duree=10, amplitude=0.5):
    t = np.arange(0, frq * duree)
    return amplitude * np.sin(2 * np.pi * 50 / frq * t)

# --- Simulate slow baseline wander (0.25 Hz drift) ---
def baseline_drift_noise(frq=250, duree=10, amplitude=0.5):
    t = np.linspace(0, duree, frq * duree)
    return amplitude * np.sin(2 * pi * 0.25 * t)

# --- Simulate EMG (muscle) noise: band-pass filtered random noise ---
def generate_realistic_emg(length, frq=250, amplitude=0.3):
    noise = np.random.normal(0, 1, length)
    b, a = scipy.signal.butter(2, [20/(frq/2), 100/(frq/2)], btype='bandpass')
    emg = scipy.signal.filtfilt(b, a, noise)
    emg = amplitude * emg / np.max(np.abs(emg))
    return emg

# --- Cuomo (2016) denoising filter (baseline wander) ---
def denoise_cuomo2016(s, frq=250, mu=0.25, sigma=0.9):
    N = 2
    tau = 1 / frq
    b0, b1, b2 = 1, -2 * np.cos(mu * tau), 1
    a1 = 2 * np.exp(-sigma * tau * np.sqrt(2)) * np.cos(mu * tau)
    a2 = -np.exp(-2 * sigma * tau * np.sqrt(2))
    n = len(s)
    ph = np.zeros(n + 2 * N)
    s0 = np.zeros(n + N)
    s0[N: n + N] = s
    sh = np.zeros(n + N)
    for j in range(N, n + N):
        ph[j] = b0 * s0[j] + b1 * s0[j - 1] + b2 * s0[j - 2] + a1 * ph[j - 1] + a2 * ph[j - 2]
    for j in reversed(range(0, n)):
        sh[j] = b0 * ph[j + N] + b1 * ph[j + 1 + N] + b2 * ph[j + 2 + N] + a1 * sh[j + 1] + a2 * sh[j + 2]
    return sh[0:n]

# --- Ahlstrom adaptive filter (50 Hz power-line removal) ---
def adaptive_ahlstrom_filter(x, frq=250, f=50, d=0.001):
    N = cos(2 * pi * f / frq)
    n = len(x)
    e = np.zeros(n)
    y = np.zeros(n)
    e[0], e[1] = x[0], x[1]
    for i in range(2, n):
        e_est = 2 * N * e[i - 1] - e[i - 2]
        f_val = (x[i] - e_est) - (x[i - 1] - e[i - 1])
        if f_val > 0:
            e_est += d
        elif f_val < 0:
            e_est -= d
        e[i] = e_est
        y[i] = x[i] - e_est
    return y

# --- LMS adaptive filter (EMG noise reduction) ---
def lms_filter(signal, mu=0.0005, M=20):
    n = len(signal)
    w = np.zeros(M)
    y = np.zeros(n)
    e = np.zeros(n)
    for i in range(M, n):
        x_vec = signal[i-M:i]
        y[i] = np.dot(w, x_vec)
        e[i] = signal[i] - y[i]
        w = w + mu * e[i] * x_vec
    return y, e

# --- Signal power and SNR helpers ---
def power_signal(s):
    return np.mean(s ** 2)

def compute_snr(original, estimate):
    noise = original - estimate
    p_signal = power_signal(original)
    p_noise = power_signal(noise)
    if p_noise == 0:
        return float('inf')
    return 10 * log10(p_signal / p_noise)

# ================= Main simulation =================
frq = 250
duration = 10
n_samples = frq * duration
t = np.linspace(0, duration, n_samples)

ecg = get_ecg_signal('s20071', sampfrom=0, sampto=n_samples)
noise_bl = baseline_drift_noise(frq=frq, duree=duration, amplitude=0.5)
noise_pl = power_line_noise(frq=frq, duree=duration, amplitude=0.5)
noise_emg = generate_realistic_emg(n_samples, frq=frq, amplitude=0.4)
ecg_noisy = ecg + noise_bl + noise_pl + noise_emg

ecg_after_cuomo = denoise_cuomo2016(ecg_noisy, frq=frq, mu=0.2, sigma=2.0)
ecg_after_ahlstrom = adaptive_ahlstrom_filter(ecg_after_cuomo, frq=frq, f=50, d=0.001)

lms_output, lms_error = lms_filter(ecg_after_ahlstrom, mu=0.0005, M=20)
ecg_final = lms_output

snr_noisy = compute_snr(ecg, ecg_noisy)
snr_after_filters = compute_snr(ecg, ecg_after_ahlstrom)
snr_final = compute_snr(ecg, ecg_final)

plt.figure(figsize=(14, 16))

plt.subplot(4, 1, 1)
plt.plot(t, ecg, color='blue')
plt.title("Step 1: Clean ECG Signal")
plt.xlabel("Time (s)")
plt.ylabel("Amplitude")

plt.subplot(4, 1, 2)
plt.plot(t, ecg_noisy, color='blue')
plt.title("Step 2: Combined Noisy ECG")
plt.xlabel("Time (s)")
plt.ylabel("Amplitude")

plt.subplot(4, 1, 3)
plt.plot(t, ecg_after_ahlstrom, color='blue')
plt.title("Step 3: ECG after Cuomo & Ahlstrom Filters\n(Baseline & 50 Hz Removed)")
plt.xlabel("Time (s)")
plt.ylabel("Amplitude")

plt.subplot(4, 1, 4)
plt.plot(t, ecg_final, color='blue')
plt.title("Step 4: Final Denoised ECG after LMS Adaptive Filter\n(EMG Noise Reduced)")
plt.xlabel("Time (s)")
plt.ylabel("Amplitude")

plt.tight_layout()
plt.show()

print("\n================== SNR Information ==================")
print(f"SNR (noisy ECG):              {snr_noisy:.2f} dB")
print(f"SNR (after Cuomo & Ahlstrom): {snr_after_filters:.2f} dB")
print(f"SNR (final denoised - LMS):     {snr_final:.2f} dB")
