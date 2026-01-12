import numpy as np
from scipy import signal
# from utils import tidy_beats


def tidy_beats(beat_indices):
    """
    Cleans up beat detections.
    Makes the vector of beat indices into a column vector of unique values.
    
    Args:
        beat_indices: a list or array containing the indices of beat detections
        
    Returns:
        beat_indices: a cleaned up array of indices of beat detections (sorted and unique)
    """
    # Ensure it's a numpy array
    beat_indices = np.array(beat_indices)
    
    # Flatten if necessary (though 1D array is expected)
    beat_indices = beat_indices.flatten()
    
    # Only keep unique values and sort them
    beat_indices = np.unique(beat_indices)
    
    return beat_indices


class MSPTDfastv2:
    def __init__(self):
        pass

    @staticmethod
    def detect_beats(sig, fs):
        """
        MSPTDfast (v2.0) PPG beat detector.
        
        Args:
            sig: a vector of PPG values
            fs: the sampling frequency of the PPG in Hz
            
        Returns:
            peaks: indices of detected pulse peaks
            onsets: indices of detected pulse troughs (i.e. onsets)
        """
        # Specify MSPTD configuration used in MSPTDfast v.1.1
        options = {
            'find_trs': True,
            'find_pks': True,
            'do_ds': True,
            'ds_freq': 20,
            'use_reduced_lms_scales': True,  # default 30 bpm
            'win_len': 6,
            'win_overlap': 0.2,
            'optimisation': False,
            'plaus_hr_bpm': [30, 200],
            'lms_calc_method': 1
        }
        
        # Detect beats using MSPTD algorithm with this configuration
        peaks, onsets = MSPTDfastv2.msptdpcref_beat_detector(sig, fs, options)
        
        return peaks, onsets

    @staticmethod
    def msptdpcref_beat_detector(sig, fs, options):
        # Setup default options if missing (already handled in detect_beats, but good practice)
        
        # Window signal
        no_samps_in_win = int(options['win_len'] * fs)
        if len(sig) <= no_samps_in_win:
            win_starts = [0]
            win_ends = [len(sig)]
        else:
            win_offset = int(round(no_samps_in_win * (1 - options['win_overlap'])))
            win_starts = list(range(0, len(sig) - no_samps_in_win + 1, win_offset))
            win_ends = [s + no_samps_in_win for s in win_starts]
            if win_ends[-1] < len(sig):
                win_starts.append(len(sig) - no_samps_in_win)
                win_ends.append(len(sig))
        
        # Downsample signal setup
        ds_factor = 1
        ds_fs = fs
        do_ds = options['do_ds']
        if do_ds:
            min_fs = options['ds_freq']
            if fs > min_fs:
                ds_factor = int(np.floor(fs / min_fs))
                ds_fs = fs / ds_factor
            else:
                do_ds = False
        
        peaks = []
        onsets = []
        
        for win_no in range(len(win_starts)):
            # Extract this window's data
            win_sig = sig[win_starts[win_no]:win_ends[win_no]]
            
            # Downsample signal
            if do_ds:
                # MATLAB downsample(x, n) keeps first sample then every nth sample
                rel_sig = win_sig[::ds_factor]
                rel_fs = ds_fs
            else:
                rel_sig = win_sig
                rel_fs = fs
            
            # Detect peaks and onsets
            p, t = MSPTDfastv2.detect_peaks_and_onsets_using_msptd(rel_sig, rel_fs, options)
            
            # Resample peaks
            if do_ds:
                p = p * ds_factor
                t = t * ds_factor
            
            # Correct peak indices
            tol_durn = 0.05
            if rel_fs < 10:
                tol_durn = 0.2
            elif rel_fs < 20:
                tol_durn = 0.1
            
            tol = int(np.ceil(fs * tol_durn))
            
            for pk_no in range(len(p)):
                # Ensure indices are within bounds
                start_idx = max(0, p[pk_no] - tol)
                end_idx = min(len(win_sig), p[pk_no] + tol + 1)
                
                if start_idx < end_idx:
                    segment = win_sig[start_idx:end_idx]
                    temp = np.argmax(segment)
                    p[pk_no] = start_idx + temp # Adjust relative to window
            
            # Correct onset indices
            for onset_no in range(len(t)):
                start_idx = max(0, t[onset_no] - tol)
                end_idx = min(len(win_sig), t[onset_no] + tol + 1)
                
                if start_idx < end_idx:
                    segment = win_sig[start_idx:end_idx]
                    temp = np.argmin(segment)
                    t[onset_no] = start_idx + temp
            
            # Store peaks and onsets (adjust for window start)
            win_peaks = p + win_starts[win_no]
            peaks.extend(win_peaks)
            win_onsets = t + win_starts[win_no]
            onsets.extend(win_onsets)
            
        # Tidy up
        peaks = tidy_beats(peaks)
        onsets = tidy_beats(onsets)
        
        return peaks, onsets

    @staticmethod
    def detect_peaks_and_onsets_using_msptd(x, fs, options):
        N = len(x)
        L = int(np.ceil(N / 2) - 1)
        
        # Step 0: don't calculate scales outside range of plausible HRs
        plaus_hr_hz = np.array(options['plaus_hr_bpm']) / 60.0
        init_scales = np.arange(1, L + 1)
        durn_signal = len(x) / fs
        init_scales_fs = (L / init_scales) / durn_signal
        
        if options['use_reduced_lms_scales']:
            init_scales_inc_log = init_scales_fs >= plaus_hr_hz[0]
        else:
            init_scales_inc_log = np.ones(len(init_scales), dtype=bool)
            
        # Find last True value
        true_indices = np.where(init_scales_inc_log)[0]
        if len(true_indices) > 0:
            max_scale = true_indices[-1] + 1 # +1 because MATLAB is 1-based index logic but here we use it as count/index
        else:
            max_scale = 1 # Fallback
            
        # Step 1: calculate local maxima and local minima scalograms
        x = signal.detrend(x)
        
        m_max = None
        m_min = None
        
        if options['find_pks']:
            m_max = np.zeros((max_scale, N), dtype=bool)
        if options['find_trs']:
            m_min = np.zeros((max_scale, N), dtype=bool)
            
        # Populate LMS matrices (Method 1 implementation from MATLAB)
        m_max, m_min = MSPTDfastv2.find_lms_using_msptd_approach(max_scale, x, options)
        
        # Step 2: find scale with most local maxima/minima
        lambda_max = 0
        lambda_min = 0
        
        if options['find_pks']:
            gamma_max = np.sum(m_max, axis=1)
            lambda_max = np.argmax(gamma_max) # 0-based index
            
        if options['find_trs']:
            gamma_min = np.sum(m_min, axis=1)
            lambda_min = np.argmax(gamma_min)
            
        # Step 3: Use lambda to remove elements where k > lambda
        # MATLAB: first_scale_to_include = find(init_scales_inc_log,1);
        first_scale_idx = np.where(init_scales_inc_log)[0][0] if np.any(init_scales_inc_log) else 0
        
        if options['find_pks']:
            # Slice rows. MATLAB: m_max(first_scale_to_include:lambda_max,:)
            # Python: lambda_max is the index of the max, so we include it.
            # But wait, MATLAB lambda_max is the index in the full array?
            # In MATLAB: gamma_max = sum(m_max,2). m_max has max_scale rows.
            # So lambda_max is index within 1..max_scale.
            # Here lambda_max is 0..max_scale-1.
            # We want to keep rows up to lambda_max.
            # But we also want to drop rows before first_scale_idx?
            # MATLAB: m_max = m_max(first_scale_to_include:lambda_max,:);
            # If lambda_max < first_scale_to_include, result is empty.
            
            # We need to be careful. lambda_max is the index of the BEST scale.
            # If the best scale is smaller than first_scale_idx (which shouldn't happen if we logic correctly),
            # but here gamma_max is calculated on the FULL m_max (size max_scale).
            
            # Let's assume lambda_max is valid.
            # We want to keep rows from first_scale_idx to lambda_max (inclusive).
            
            # However, if we slice, we change the dimensions.
            # The next step is column-wise summation.
            # sum(~m_max)
            
            # If we slice, we only sum over the selected scales.
            
            # Python slicing: [start:end] (end exclusive)
            # So [first_scale_idx : lambda_max + 1]
            
            if lambda_max >= first_scale_idx:
                m_max_subset = m_max[first_scale_idx : lambda_max + 1, :]
            else:
                m_max_subset = np.zeros((0, N), dtype=bool) # Empty
                
        if options['find_trs']:
            if lambda_min >= first_scale_idx:
                m_min_subset = m_min[first_scale_idx : lambda_min + 1, :]
            else:
                m_min_subset = np.zeros((0, N), dtype=bool)

        # Step 4: Find peaks
        p = []
        t = []
        
        if options['find_pks']:
            # MATLAB: m_max_sum = sum(~m_max); p = find(~m_max_sum);
            # Note: ~m_max means "not a maximum".
            # If a point is a maximum at ALL scales (in the subset), then sum(~m_max) == 0.
            # So we are looking for columns where ALL values are True (since m_max is True if it is a max).
            # Wait, MATLAB: sum(~m_max).
            # If m_max(k, i) is True (it IS a max), then ~m_max is False (0).
            # If it is a max at ALL scales, sum is 0.
            # So yes, we want columns where sum of inverted is 0.
            
            if m_max_subset.shape[0] > 0:
                m_max_sum = np.sum(~m_max_subset, axis=0)
                p = np.where(m_max_sum == 0)[0]
            else:
                p = np.array([])
                
        if options['find_trs']:
            if m_min_subset.shape[0] > 0:
                m_min_sum = np.sum(~m_min_subset, axis=0)
                t = np.where(m_min_sum == 0)[0]
            else:
                t = np.array([])
                
        return p, t

    @staticmethod
    def find_lms_using_msptd_approach(max_scale, x, options):
        N = len(x)
        m_max = None
        m_min = None
        
        if options['find_pks']:
            m_max = np.zeros((max_scale, N), dtype=bool)
            # Populate
            for k in range(1, max_scale + 1): # k is scale (1-based in logic, but used as offset)
                # MATLAB: for i = (k+2):(N-k+1) -> indices
                # Python indices: i-1 in MATLAB is i in Python (0-based)
                # MATLAB i ranges from k+2 to N-k+1
                # MATLAB i-1 ranges from k+1 to N-k
                # Python i ranges from k+1 to N-k (inclusive of start, exclusive of end?)
                
                # Let's look at logic:
                # x(i-1) > x(i-k-1) && x(i-1) > x(i+k-1)
                # Python: x[j] > x[j-k] and x[j] > x[j+k]
                # where j is the index of the potential peak.
                # j must be such that j-k >= 0 and j+k < N
                # j >= k and j < N - k
                # So j ranges from k to N - k - 1
                
                # Vectorized approach for speed
                # j range:
                j_start = k
                j_end = N - k # exclusive
                
                if j_start < j_end:
                    # Slices
                    center = x[j_start:j_end]
                    left = x[j_start-k : j_end-k]
                    right = x[j_start+k : j_end+k]
                    
                    is_max = (center > left) & (center > right)
                    
                    # Map back to m_max
                    # m_max row index is k-1 (since k starts at 1)
                    # columns are j_start to j_end
                    m_max[k-1, j_start:j_end] = is_max
                    
        if options['find_trs']:
            m_min = np.zeros((max_scale, N), dtype=bool)
            for k in range(1, max_scale + 1):
                j_start = k
                j_end = N - k
                
                if j_start < j_end:
                    center = x[j_start:j_end]
                    left = x[j_start-k : j_end-k]
                    right = x[j_start+k : j_end+k]
                    
                    is_min = (center < left) & (center < right)
                    m_min[k-1, j_start:j_end] = is_min
                    
        return m_max, m_min
