import numpy as np
import wfdb.processing
import sys
import os
import warnings

print(f"DEBUG: sys.path: {sys.path}")
print(f"DEBUG: CWD: {os.getcwd()}")

# --- Optional Imports ---
try:
    import neurokit2 as nk
except ImportError:
    nk = None

try:
    import vg_beat_detectors 
except ImportError:
    vg_beat_detectors = None

try:
    from ecg2rr import detector as ECG2RRDetector
except ImportError:
    ECG2RRDetector = None

# --- E2E-PPG Imports (Modular Structure) ---
# Reference: https://github.com/HealthSciTech/E2E-PPG
E2E_PPG_AVAILABLE = False
# Attempt to import specific modules from the E2E-PPG library structure
    # This assumes the E2E-PPG folder is in the python path
try:
    from e2epyppg import ppg_sqa as sqa
    from e2epyppg import ppg_reconstruction as reconstruction
    from e2epyppg import kazemi_peak_detection as kazemi_ppg_detector
    E2E_PPG_AVAILABLE = True
    print("E2E-PPG modules (sqa, reconstruction, kazemi) loaded successfully.")
except ImportError:
    print("E2E-PPG modules not found.")


try:
    # Try direct import if ppg_beats is in path
    from ppg_beats.msptdfastv2 import MSPTDfastv2
except ImportError:
    try:
        # Try relative to analysis package
        from analysis.ppg_beats.msptdfastv2 import MSPTDfastv2
    except ImportError:
        try:
            # Try absolute from src
            from src.analysis.ppg_beats.msptdfastv2 import MSPTDfastv2
        except ImportError:
            print("DEBUG: Failed to import MSPTDfastv2 from all known paths.")
            MSPTDfastv2 = None

_ECG2RR_DETECTOR_INSTANCE = None

# =========================================================
#                 ECG DETECTION
# =========================================================

def detect_ecg_peaks(signal: np.ndarray, fs: float, method: str = 'promac') -> np.ndarray:
    """Detects R-peaks in ECG signal using configurable algorithms."""
    global _ECG2RR_DETECTOR_INSTANCE

    clean_sig = signal.copy()
    if np.any(np.isnan(clean_sig)):
        clean_sig[np.isnan(clean_sig)] = np.nanmean(clean_sig)

    try:
        if method == 'promac':
            if nk is None: raise ImportError("NeuroKit2 required.")
            cleaned = nk.ecg_clean(clean_sig, sampling_rate=fs, method="neurokit")
            _, info = nk.ecg_peaks(cleaned, sampling_rate=fs, method="promac")
            return info['ECG_R_Peaks']

        elif method == 'pantompkins':
            if nk is None: raise ImportError("NeuroKit2 required.")
            cleaned = nk.ecg_clean(clean_sig, sampling_rate=fs, method="neurokit")
            _, info = nk.ecg_peaks(cleaned, sampling_rate=fs, method="pantompkins")
            return info['ECG_R_Peaks']

        elif method == 'ecg2rr':
            if ECG2RRDetector is None: raise ImportError("ecg2rr required.")
            if _ECG2RR_DETECTOR_INSTANCE is None:
                _ECG2RR_DETECTOR_INSTANCE =  ECG2RRDetector.ECG_detector(sampling_rate=100, stride=250, threshold=0.05)
            peaks, probs = _ECG2RR_DETECTOR_INSTANCE.find_peaks(clean_sig)
            filtered_peaks = _ECG2RR_DETECTOR_INSTANCE.remove_close(peaks=peaks, peak_probs=probs, threshold_ms=200)
            return np.array(filtered_peaks, dtype=int)

        elif method == 'vg':
            if vg_beat_detectors is None: raise ImportError("vg_beat_detectors required.")
            detector = vg_beat_detectors.FastNVGDetector(sampling_frequency=fs)
            peaks = detector.detect(clean_sig)
            return np.array(peaks, dtype=int)

        elif method == 'xqrs':
            inds = wfdb.processing.xqrs_detect(sig=clean_sig, fs=fs, verbose=False)
            return inds

        else:
            raise ValueError(f"Unknown ECG method: {method}")

    except Exception as e:
        print(f"Error in ECG detection ({method}): {e}")
        return np.array([], dtype=int)

# =========================================================
#                 PPG DETECTION & ANALYSIS
# =========================================================

def detect_ppg_peaks(signal: np.ndarray, fs: float, method: str = 'msptd') -> np.ndarray:
    """
    Wrapper for detecting peaks.
    If 'e2e' is selected, it runs the full reconstruction pipeline and returns peaks 
    from the reconstructed signal.
    """
    if method == 'e2e':
        _, peaks, _ = analyze_ppg_e2e(signal, fs)
        return peaks
    
    # Fallback to MSPTD
    clean_sig = signal.copy()
    if np.any(np.isnan(clean_sig)):
        clean_sig[np.isnan(clean_sig)] = np.nanmean(clean_sig)
        
    try:
        if MSPTDfastv2 is None:
            print("Warning: MSPTDfastv2 missing.")
            return np.array([])
        peaks, onsets = MSPTDfastv2.detect_beats(clean_sig, fs)
        return np.array(peaks, dtype=int)
    except Exception as e:
        print(f"Error in PPG detection: {e}")
        return np.array([])

def analyze_ppg_e2e(signal: np.ndarray, fs: float):
    """
    Runs the HealthSciTech E2E-PPG Pipeline: SQA -> Reconstruction -> Peak Detection.
    
    Args:
        signal (np.ndarray): Raw PPG signal (1D array).
        fs (float): Sampling frequency.
    
    Returns:
        tuple: (reconstructed_signal, peak_indices, noisy_indices)
    """
    if not E2E_PPG_AVAILABLE:
        raise ImportError("E2E-PPG modules (sqa, reconstruction, kazemi_peak_detection) not found. Check python path.")

    # Ensure signal is float32 as preferred by some tensor ops usually involved
    sig_input = signal.astype(np.float32)
    
    try:
        # 1. Signal Quality Assessment (SQA)
        # Returns indices of clean and noisy segments (usually 1s or 2s windows)
        clean_ind, noisy_ind = sqa(sig=sig_input, sampling_rate=fs, filter_signal=False)
        
        # 2. Reconstruction
        # Uses the noisy indices to reconstruct/denoise specific parts of the signal
        # E2E-PPG 'reconstruction' returns the full signal with noisy parts fixed.
        sig_reconstructed, clean_ind, noisy_ind = reconstruction(
            sig=sig_input,
            clean_indices=clean_ind,
            noisy_indices=noisy_ind,
            sampling_rate=fs,
            filter_signal=False
        )
        
        # 3. Peak Detection
        # We use the Kazemi detector provided by the repo on the fully reconstructed signal.
        # Note: Kazemi detector arguments based on common usage in their repo.
        # overlap=0.5, minlen=5 (seconds) are defaults often used. 
        # For short static analysis (e.g. 10s), minlen might need adjustment if it's too aggressive.
        
        # Determine seconds based on signal length
        total_seconds = len(sig_reconstructed) / fs
        
        # Kazemi detector generally works on segments. If we pass the whole signal:
        # We need to make sure 'minlen' isn't larger than our signal.
        min_len_param = min(5, total_seconds) if total_seconds > 0 else 5
        
        peaks = kazemi_ppg_detector(
            sig_reconstructed, 
            sampling_rate=fs, 
            seconds=int(total_seconds) if total_seconds > 1 else 1,
            overlap=0.5, 
            minlen=min_len_param
        )
        
        # kazemi_ppg_detector might return a list of lists if it processes segments internally,
        # or a flat list. The snippet implies it might need handling. 
        # If it returns a list of lists (per segment), we need to flatten/merge unique peaks.
        # However, checking the source of standard Kazemi implementations, it often returns a single list for single input.
        # We ensure it's a flat numpy array of integers.
        
        final_peaks = []
        if isinstance(peaks, (list, np.ndarray)):
            # Flatten if necessary
            flattened = []
            for item in peaks:
                if isinstance(item, (list, np.ndarray)):
                    flattened.extend(item)
                else:
                    flattened.append(item)
            final_peaks = np.unique(flattened).astype(int)
        
        return sig_reconstructed, final_peaks, noisy_ind

    except Exception as e:
        print(f"Critical Error in E2E-PPG Analysis: {e}")
        # Fallback: return original signal
        return signal, np.array([]), []