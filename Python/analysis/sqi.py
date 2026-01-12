import numpy as np
from scipy.signal import welch, periodogram
from scipy.stats import entropy

def calculate_ecg_metrics(signal: np.ndarray, fs: float) -> dict:
    """
    Computes SQI metrics for ECG signal.
    
    Args:
        signal: ECG signal array.
        fs: Sampling frequency.
        
    Returns:
        dict: Dictionary of metrics.
    """
    # Handle NaNs: Fill with mean to preserve time structure for FFT/Welch
    if np.any(np.isnan(signal)):
        sig = signal.copy()
        sig[np.isnan(sig)] = np.nanmean(sig)
    else:
        sig = signal

    if len(sig) < fs: # Need at least 1 second
        return {k: np.nan for k in ['rel_power_qrs', 'mean', 'std', 'autocorr', 'entropy', 'zcr', 'snr']}

    # 1. Relative power QRS band energy [5-15Hz]
    f, Pxx = welch(sig, fs, nperseg=min(len(sig), 1024))
    total_power = np.trapz(Pxx, f)
    
    qrs_mask = (f >= 5) & (f <= 15)
    qrs_power = np.trapz(Pxx[qrs_mask], f[qrs_mask])
    
    rel_power_qrs = qrs_power / total_power if total_power > 0 else 0
    
    # 2. Mean & Std
    mean_val = np.mean(sig)
    std_val = np.std(sig)
    
    # 3. Autocorrelation (max at plausible lag)
    # Lag between 0.4s (150 bpm) and 1.2s (50 bpm)
    # Actually let's just take the max autocorrelation in a reasonable range (e.g. > 0.2s)
    # to avoid the peak at lag 0.
    corr = np.correlate(sig - mean_val, sig - mean_val, mode='full')
    corr = corr[len(corr)//2:]
    corr /= corr[0] # Normalize
    
    min_lag = int(0.2 * fs)
    max_lag = int(2.0 * fs)
    if len(corr) > min_lag:
        autocorr_max = np.max(corr[min_lag:min(len(corr), max_lag)])
    else:
        autocorr_max = 0
        
    # 4. Entropy (Shannon entropy of distribution)
    # Bin the signal
    hist, _ = np.histogram(sig, bins='auto', density=True)
    ent = entropy(hist)
    
    # 5. ZCR
    # Zero crossings around the mean
    zero_crossings = np.where(np.diff(np.sign(sig - mean_val)))[0]
    zcr = len(zero_crossings) / (len(sig) / fs)
    
    # 6. SNR standard
    # Power in 5-15Hz vs Power outside (up to Nyquist or reasonable limit like 40Hz)
    # Let's define Noise as Power in <5Hz + Power in >15Hz (up to 40Hz)
    noise_mask = ((f < 5) | (f > 15)) & (f <= 40)
    noise_power = np.trapz(Pxx[noise_mask], f[noise_mask])
    
    snr = 10 * np.log10(qrs_power / noise_power) if noise_power > 0 else np.nan
    
    return {
        'rel_power_qrs': rel_power_qrs,
        'mean': mean_val,
        'std': std_val,
        'autocorr': autocorr_max,
        'entropy': ent,
        'zcr': zcr,
        'snr': snr
    }

def calculate_ppg_metrics(signal: np.ndarray, fs: float) -> dict:
    """
    Computes SQI metrics for PPG signal.
    
    Args:
        signal: PPG signal array.
        fs: Sampling frequency.
        
    Returns:
        dict: Dictionary of metrics.
    """
    # Handle NaNs
    if np.any(np.isnan(signal)):
        sig = signal.copy()
        sig[np.isnan(sig)] = np.nanmean(sig)
    else:
        sig = signal

    if len(sig) < fs:
        return {k: np.nan for k in ['rel_power_1_225', 'perfusion_index', 'autocorr', 'entropy', 'zcr', 'snr']}

    # 1. Relative power 1-2.25 Hz frequency band to the PSD in the entire signal (0–8 Hz)
    f, Pxx = welch(sig, fs, nperseg=min(len(sig), 1024))
    
    band_mask = (f >= 1) & (f <= 2.25)
    band_power = np.trapz(Pxx[band_mask], f[band_mask])
    
    total_mask = (f >= 0) & (f <= 8)
    total_power = np.trapz(Pxx[total_mask], f[total_mask])
    
    rel_power = band_power / total_power if total_power > 0 else 0
    
    # 2. Perfusion index
    # (Max - Min) / Mean * 100 (if DC component is preserved)
    # If signal is filtered/detrended, Mean might be ~0.
    # Assuming raw signal or signal with DC.
    # If mean is close to 0, PI is unstable.
    # Let's use AC/DC where AC is std and DC is mean.
    # Standard PI = (AC_peak_to_peak / DC_level) * 100
    mean_val = np.mean(sig)
    if abs(mean_val) > 1e-6:
        pi = (np.ptp(sig) / mean_val) * 100
    else:
        pi = np.nan
        
    # 3. Autocorrelation
    corr = np.correlate(sig - np.mean(sig), sig - np.mean(sig), mode='full')
    corr = corr[len(corr)//2:]
    if corr[0] != 0:
        corr /= corr[0]
    
    min_lag = int(0.3 * fs) # ~200 bpm
    max_lag = int(2.0 * fs) # ~30 bpm
    if len(corr) > min_lag:
        autocorr_max = np.max(corr[min_lag:min(len(corr), max_lag)])
    else:
        autocorr_max = 0
        
    # 4. Entropy
    hist, _ = np.histogram(sig, bins='auto', density=True)
    ent = entropy(hist)
    
    # 5. ZCR
    zero_crossings = np.where(np.diff(np.sign(sig - np.mean(sig))))[0]
    zcr = len(zero_crossings) / (len(sig) / fs)
    
    # 6. SNR standard
    # Signal: 1-2.25 Hz
    # Noise: 0-8 Hz excluding 1-2.25 Hz
    noise_mask = (total_mask) & (~band_mask)
    noise_power = np.trapz(Pxx[noise_mask], f[noise_mask])
    
    snr = 10 * np.log10(band_power / noise_power) if noise_power > 0 else np.nan
    
    return {
        'rel_power_1_225': rel_power,
        'perfusion_index': pi,
        'autocorr': autocorr_max,
        'entropy': ent,
        'zcr': zcr,
        'snr': snr
    }
