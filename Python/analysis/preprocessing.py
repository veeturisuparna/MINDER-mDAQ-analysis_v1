import numpy as np
import scipy.signal as signal
import scipy.ndimage as ndimage

# =========================================================
#                 PPG PROCESSING (MAX30101)
# =========================================================

def filter_ppg_robust(signal_data: np.ndarray, fs: float, 
                      fs_target: float = None,
                      lowcut: float = 0.5, 
                      highcut: float = 5.0, 
                      filter_order: int = 4,
                      method: str = 'linear',
                      wavelet_name: str = 'morlet') -> np.ndarray:
    """
    Applies a robust cascading filter pipeline optimized for MAX30101 PPG.
    
    Args:
        signal_data (np.ndarray): The raw PPG signal (e.g., Green or IR channel).
        fs (float): Input sampling frequency in Hz (e.g., 100).
        fs_target (float, optional): Target sampling frequency. 
                                     Defaults to None (Output FS = Input FS = 100Hz).
                                     Set to 20.0 only if strictly following original MSPTDfast paper.
        lowcut (float): High-pass cutoff. Defaults to 0.5 Hz (30 BPM).
        highcut (float): Low-pass cutoff. Defaults to 5.0 Hz (300 BPM + Motion Rejection).
        filter_order (int): Order of the Butterworth filter (linear mode).
        method (str): 'linear' (default) or 'wavelet'.
        wavelet_name (str): Wavelet to use for 'wavelet' method (requires ssqueezepy).

    Returns:
        np.ndarray: The clean, filtered, and Z-score normalized signal.
    """
    
    # 1. Handle NaNs/Invalid segments
    clean_signal = _handle_invalid_segments(signal_data)

    # 2. Despiking (Hardware specific correction)
    # MAX30101 can throw random spikes due to ambient light glitches.
    ppg_despiked = ndimage.median_filter(clean_signal, size=5)

    # 3. Downsampling (Conditional)
    if fs_target is not None and fs > fs_target:
        q = int(fs / fs_target)
        if q > 1:
            ppg_processed = signal.decimate(ppg_despiked, q, ftype='fir')
            current_fs = fs_target
        else:
            ppg_processed = ppg_despiked
            current_fs = fs
    else:
        # No downsampling (Maintain 100Hz)
        ppg_processed = ppg_despiked
        current_fs = fs

    # 4. Linear Detrending
    ppg_detrended = signal.detrend(ppg_processed, type='linear')

    # 5. Robust Filtering (Bandpass)
    if method == 'linear':
        ppg_filtered = _filter_linear_ppg(ppg_detrended, current_fs, lowcut, highcut, filter_order)
    elif method == 'wavelet':
        # Warning: Wavelet approach may be unstable on high-motion PPG without tuning
        ppg_filtered = _filter_wavelet(ppg_detrended, current_fs, lowcut, highcut, wavelet_name)
    else:
        raise ValueError(f"Unknown method '{method}'. Use 'linear' or 'wavelet'.")

    # 6. Amplitude Normalization (Z-score)
    if np.std(ppg_filtered) > 0:
        ppg_normalized = (ppg_filtered - np.mean(ppg_filtered)) / np.std(ppg_filtered)
    else:
        ppg_normalized = ppg_filtered

    return ppg_normalized

# =========================================================
#                 ECG PROCESSING (Upper Arm)
# =========================================================

def filter_ecg_robust(signal_data: np.ndarray, fs: float, 
                      lowcut: float = 0.5, 
                      highcut: float = 20.0, 
                      powerline_freq: float = 50.0,
                      filter_order: int = 2,
                      method: str = 'linear',
                      wavelet_name: str = 'morlet') -> np.ndarray:
    """
    Applies a robust cascading filter pipeline optimized for Upper Arm ECG.
    Supports both Linear (IIR) and Wavelet (CWT) based filtering.
    """
    
    # 1. Handle NaNs
    clean_signal = _handle_invalid_segments(signal_data)

    if method == 'linear':
        return _filter_linear_ecg(clean_signal, fs, lowcut, highcut, powerline_freq, filter_order)
    elif method == 'wavelet':
        return _filter_wavelet(clean_signal, fs, lowcut, highcut, wavelet_name)
    else:
        raise ValueError(f"Unknown method '{method}'. Use 'linear' or 'wavelet'.")

# =========================================================
#                 SHARED HELPERS & UTILS
# =========================================================

def identify_invalid_segments(ppg_ir: np.ndarray, ppg_red: np.ndarray) -> np.ndarray:
    """Identifies segments where PPG sensors are likely disconnected (-99 values)."""
    invalid_ir = np.isclose(ppg_ir, -99.0) | np.isnan(ppg_ir)
    invalid_red = np.isclose(ppg_red, -99.0) | np.isnan(ppg_red)
    return invalid_ir | invalid_red

def _handle_invalid_segments(data: np.ndarray) -> np.ndarray:
    """Internal helper to interpolate over NaN or -99 values."""
    signal_copy = data.copy()
    invalid_mask = np.isnan(signal_copy) | (signal_copy == -99.0)
    
    if np.any(invalid_mask):
        valid_indices = np.where(~invalid_mask)[0]
        invalid_indices = np.where(invalid_mask)[0]
        
        if len(valid_indices) > 0:
            signal_copy[invalid_indices] = np.interp(invalid_indices, valid_indices, signal_copy[valid_indices])
        else:
            return np.zeros_like(signal_copy)
    return signal_copy

def _filter_linear_ppg(data: np.ndarray, fs: float, lowcut: float, highcut: float, filter_order: int) -> np.ndarray:
    """PPG Zero-Phase Butterworth filtering."""
    nyquist = 0.5 * fs
    low = lowcut / nyquist
    high = highcut / nyquist
    sos = signal.butter(filter_order, [low, high], btype='band', output='sos')
    return signal.sosfiltfilt(sos, data)

def _filter_linear_ecg(signal_data: np.ndarray, fs: float, lowcut: float, highcut: float, 
                       powerline_freq: float, filter_order: int) -> np.ndarray:
    """ECG standard IIR cascade filtering (Notch + Bandpass)."""
    sos_hp = signal.butter(filter_order, lowcut, btype='highpass', fs=fs, output='sos')
    filtered = signal.sosfiltfilt(sos_hp, signal_data)

    nyquist = fs / 2.0
    current_freq = powerline_freq
    while current_freq < nyquist:
        b_notch, a_notch = signal.iirnotch(w0=current_freq, Q=30.0, fs=fs)
        filtered = signal.filtfilt(b_notch, a_notch, filtered)
        current_freq += powerline_freq

    sos_lp = signal.butter(filter_order, highcut, btype='lowpass', fs=fs, output='sos')
    filtered = signal.sosfiltfilt(sos_lp, filtered)
    return filtered

def _filter_wavelet(data: np.ndarray, fs: float, lowcut: float, highcut: float, wavelet_name: str) -> np.ndarray:
    """Wavelet-based denoising using ssqueezepy."""
    try:
        import ssqueezepy as sq
    except ImportError:
        print("Warning: 'ssqueezepy' not found. Installing or falling back to linear is recommended.")
        raise ImportError("Method 'wavelet' requires the 'ssqueezepy' library.")

    Wx, scales = sq.cwt(data, wavelet=wavelet_name, fs=fs)
    wavelet_obj = sq.Wavelet(wavelet_name)
    peak_freq = 1.0
    if hasattr(wavelet_obj, 'config'):
        config = wavelet_obj.config
        if 'mu' in config: 
            peak_freq = config['mu'] / (2 * np.pi)
        elif 'beta' in config and 'gamma' in config:
            peak_freq = (config['beta'] / config['gamma'])**(1/config['gamma']) / (2 * np.pi)
            
    freqs = (peak_freq * fs) / scales
    valid_freq_mask = (freqs >= lowcut) & (freqs <= highcut)
    valid_freq_mask = valid_freq_mask[:, np.newaxis]
    Wx_filtered = Wx * valid_freq_mask
    
    sigma = np.median(np.abs(Wx[-1])) / 0.6745
    threshold = sigma * np.sqrt(2 * np.log(len(data)))
    
    magnitude = np.abs(Wx_filtered)
    Wx_thresholded = np.sign(Wx_filtered) * np.maximum(magnitude - threshold, 0)
    
    reconstructed = sq.icwt(Wx_thresholded, wavelet=wavelet_name, scales=scales)
    return np.real(reconstructed)

# import numpy as np
# import scipy.signal as signal
# import scipy.ndimage as ndimage

# # =========================================================
# #                 PPG PROCESSING (MAX30101)
# # =========================================================

# def filter_ppg_robust(signal_data: np.ndarray, fs: float, 
#                       fs_target: float = 20.0,
#                       lowcut: float = 0.5, 
#                       highcut: float = 5.0, 
#                       filter_order: int = 4,
#                       method: str = 'linear',
#                       wavelet_name: str = 'morlet') -> np.ndarray:
#     """
#     Applies a robust cascading filter pipeline optimized for MAX30101 PPG.
#     Includes hardware-specific artifact removal (despiking) and downsampling optimization.

#     Args:
#         signal_data (np.ndarray): The raw PPG signal (e.g., Green or IR channel).
#         fs (float): Input sampling frequency in Hz (e.g., 100, 400).
#         fs_target (float): Target sampling frequency for MSPTDfast optimization. 
#                            Defaults to 20.0 Hz.
#         lowcut (float): High-pass cutoff. Defaults to 0.5 Hz (30 BPM).
#         highcut (float): Low-pass cutoff. Defaults to 5.0 Hz (300 BPM + Motion Rejection).
#         filter_order (int): Order of the Butterworth filter (linear mode).
#         method (str): 'linear' (default) or 'wavelet'.
#         wavelet_name (str): Wavelet to use for 'wavelet' method (requires ssqueezepy).

#     Returns:
#         np.ndarray: The clean, filtered, and Z-score normalized signal at the TARGET fs.
#     """
    
#     # 1. Handle NaNs/Invalid segments
#     # Interpolate over dropouts (-99 or NaN) to prevent filter ringing
#     clean_signal = _handle_invalid_segments(signal_data)

#     # 2. Despiking (Hardware specific correction)
#     # MAX30101 can throw random spikes due to ambient light glitches.
#     # We use a median filter to squash these before processing.
#     ppg_despiked = ndimage.median_filter(clean_signal, size=5)

#     # 3. Downsampling (The MSPTDfast Innovation)
#     # Calculate downsampling factor
#     q = int(fs / fs_target)
    
#     # scipy.signal.decimate includes a built-in anti-aliasing low-pass filter.
#     # This acts as a massive robust filter against 50/60Hz mains noise.
#     if q > 1:
#         ppg_downsampled = signal.decimate(ppg_despiked, q, ftype='fir')
#         current_fs = fs_target
#     else:
#         # If target fs >= input fs, skip downsampling
#         ppg_downsampled = ppg_despiked
#         current_fs = fs

#     # 4. Linear Detrending
#     # Removes linear drift caused by slow sensor pressure changes.
#     ppg_detrended = signal.detrend(ppg_downsampled, type='linear')

#     # 5. Robust Filtering (Bandpass)
#     if method == 'linear':
#         ppg_filtered = _filter_linear_ppg(ppg_detrended, current_fs, lowcut, highcut, filter_order)
#     elif method == 'wavelet':
#         ppg_filtered = _filter_wavelet(ppg_detrended, current_fs, lowcut, highcut, wavelet_name)
#     else:
#         raise ValueError(f"Unknown method '{method}'. Use 'linear' or 'wavelet'.")

#     # 6. Amplitude Normalization (Z-score)
#     # Essential for consistent peak detection thresholds
#     if np.std(ppg_filtered) > 0:
#         ppg_normalized = (ppg_filtered - np.mean(ppg_filtered)) / np.std(ppg_filtered)
#     else:
#         ppg_normalized = ppg_filtered

#     return ppg_normalized

# # =========================================================
# #                 ECG PROCESSING (Upper Arm)
# # =========================================================

# def filter_ecg_robust(signal_data: np.ndarray, fs: float, 
#                       lowcut: float = 0.5, 
#                       highcut: float = 40.0, 
#                       powerline_freq: float = 60.0,
#                       filter_order: int = 2,
#                       method: str = 'linear',
#                       wavelet_name: str = 'morlet') -> np.ndarray:
#     """
#     Applies a robust cascading filter pipeline optimized for Upper Arm ECG.
#     Now supports both Linear (IIR) and Wavelet (CWT) based filtering.

#     Args:
#         signal_data (np.ndarray): The raw ECG signal.
#         fs (float): Sampling frequency in Hz.
#         lowcut (float): High-pass cutoff. 
#                         - 0.5 Hz: Standard monitoring (preserves ST/T).
#                         - 3.0-5.0 Hz: Aggressive QRS detection only.
#         highcut (float): Low-pass cutoff. 
#                          - 40.0 Hz: Recommended for arm ECG (removes EMG/Mains).
#         powerline_freq (float): Mains frequency (50.0 or 60.0 Hz). Only used in 'linear' mode.
#         filter_order (int): Order of the Butterworth filters (linear mode).
#         method (str): 'linear' (default) or 'wavelet'.
#         wavelet_name (str): Wavelet to use for 'wavelet' method (requires ssqueezepy).

#     Returns:
#         np.ndarray: The clean, filtered signal.
#     """
    
#     # 1. Handle NaNs
#     # Filtering creates garbage if NaNs exist. We interpolate them temporarily.
#     clean_signal = _handle_invalid_segments(signal_data)

#     if method == 'linear':
#         return _filter_linear_ecg(clean_signal, fs, lowcut, highcut, powerline_freq, filter_order)
#     elif method == 'wavelet':
#         return _filter_wavelet(clean_signal, fs, lowcut, highcut, wavelet_name)
#     else:
#         raise ValueError(f"Unknown method '{method}'. Use 'linear' or 'wavelet'.")

# # =========================================================
# #                 SHARED HELPERS & UTILS
# # =========================================================

# def identify_invalid_segments(ppg_ir: np.ndarray, ppg_red: np.ndarray) -> np.ndarray:
#     """
#     Identifies segments where PPG sensors are likely disconnected (-99 values).
#     Returns a boolean mask (True = Invalid) that should be applied to ignore specific time windows.
#     """
#     invalid_ir = np.isclose(ppg_ir, -99.0) | np.isnan(ppg_ir)
#     invalid_red = np.isclose(ppg_red, -99.0) | np.isnan(ppg_red)
    
#     return invalid_ir | invalid_red

# def _handle_invalid_segments(data: np.ndarray) -> np.ndarray:
#     """Internal helper to interpolate over NaN or -99 values."""
#     signal_copy = data.copy()
#     invalid_mask = np.isnan(signal_copy) | (signal_copy == -99.0)
    
#     if np.any(invalid_mask):
#         valid_indices = np.where(~invalid_mask)[0]
#         invalid_indices = np.where(invalid_mask)[0]
        
#         if len(valid_indices) > 0:
#             signal_copy[invalid_indices] = np.interp(invalid_indices, valid_indices, signal_copy[valid_indices])
#         else:
#             return np.zeros_like(signal_copy)
            
#     return signal_copy

# def _filter_linear_ppg(data: np.ndarray, fs: float, lowcut: float, highcut: float, filter_order: int) -> np.ndarray:
#     """
#     Internal function for PPG Zero-Phase Butterworth filtering.
#     Simple Bandpass (No notch needed due to aggressive downsampling).
#     """
#     nyquist = 0.5 * fs
#     low = lowcut / nyquist
#     high = highcut / nyquist
    
#     # SOS format is numerically more stable for narrow filters
#     sos = signal.butter(filter_order, [low, high], btype='band', output='sos')
    
#     # sosfiltfilt ensures zero-phase distortion (forward-backward filtering)
#     return signal.sosfiltfilt(sos, data)

# def _filter_linear_ecg(signal_data: np.ndarray, fs: float, lowcut: float, highcut: float, 
#                        powerline_freq: float, filter_order: int) -> np.ndarray:
#     """
#     Internal function for ECG standard IIR cascade filtering.
#     Includes: Baseline Removal -> Notch Comb (Mains) -> High Freq Suppression.
#     """
    
#     # 1. Stage 1: Baseline Wander Removal (High-Pass)
#     # Using SOS format for stability at low frequencies / high sampling rates
#     sos_hp = signal.butter(filter_order, lowcut, btype='highpass', fs=fs, output='sos')
#     filtered = signal.sosfiltfilt(sos_hp, signal_data)

#     # 2. Stage 2: Powerline & Harmonic Removal (Notch Comb)
#     # Iterate through harmonics until Nyquist frequency
#     nyquist = fs / 2.0
#     current_freq = powerline_freq
    
#     while current_freq < nyquist:
#         # Design a narrow notch filter (High Q factor for precision)
#         # Q=30 gives roughly +/- 1Hz bandwidth at 60Hz
#         b_notch, a_notch = signal.iirnotch(w0=current_freq, Q=30.0, fs=fs)
#         filtered = signal.filtfilt(b_notch, a_notch, filtered)
#         current_freq += powerline_freq

#     # 3. Stage 3: High Frequency Noise Suppression (Low-Pass)
#     sos_lp = signal.butter(filter_order, highcut, btype='lowpass', fs=fs, output='sos')
#     filtered = signal.sosfiltfilt(sos_lp, filtered)

#     return filtered

# def _filter_wavelet(data: np.ndarray, fs: float, lowcut: float, highcut: float, wavelet_name: str) -> np.ndarray:
#     """
#     Internal function for Wavelet-based denoising using ssqueezepy.
#     Shared by both ECG and PPG pipelines (generic implementation).
#     """
#     try:
#         import ssqueezepy as sq
#     except ImportError:
#         print("Warning: 'ssqueezepy' not found. Installing or falling back to linear is recommended.")
#         raise ImportError("Method 'wavelet' requires the 'ssqueezepy' library.")

#     # 1. CWT
#     Wx, scales = sq.cwt(data, wavelet=wavelet_name, fs=fs)
    
#     # 2. Convert scales to frequencies
#     wavelet_obj = sq.Wavelet(wavelet_name)
#     peak_freq = 1.0
#     if hasattr(wavelet_obj, 'config'):
#         config = wavelet_obj.config
#         if 'mu' in config: 
#             peak_freq = config['mu'] / (2 * np.pi)
#         elif 'beta' in config and 'gamma' in config:
#             peak_freq = (config['beta'] / config['gamma'])**(1/config['gamma']) / (2 * np.pi)
            
#     freqs = (peak_freq * fs) / scales
    
#     # 3. Bandpass Masking (Time-Frequency Domain)
#     valid_freq_mask = (freqs >= lowcut) & (freqs <= highcut)
#     valid_freq_mask = valid_freq_mask[:, np.newaxis]
#     Wx_filtered = Wx * valid_freq_mask
    
#     # 4. Soft Thresholding (VisuShrink)
#     # Estimate noise level from the finest scale
#     sigma = np.median(np.abs(Wx[-1])) / 0.6745
#     threshold = sigma * np.sqrt(2 * np.log(len(data)))
    
#     magnitude = np.abs(Wx_filtered)
#     Wx_thresholded = np.sign(Wx_filtered) * np.maximum(magnitude - threshold, 0)
    
#     # 5. Inverse CWT
#     reconstructed = sq.icwt(Wx_thresholded, wavelet=wavelet_name, scales=scales)
#     return np.real(reconstructed)

