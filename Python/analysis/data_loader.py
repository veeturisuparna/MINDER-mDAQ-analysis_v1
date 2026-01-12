import os
import csv
import logging
import pandas as pd
import numpy as np
from typing import Dict, List, Tuple, Optional
from tqdm import tqdm

def load_mdaq_folder(mdaq_folder: str, start_time_ms: int) -> pd.DataFrame:
    """
    Processes mDAQ data from a folder containing sequentially numbered CSV files.
    Calculates timestamps based on the initial start time and accumulated
    inter-sample intervals (ISI) from the mDAQ files.

    Args:
        mdaq_folder: Path to the folder containing mDAQ CSV files (e.g., 1.csv, 2.csv...).
        start_time_ms: The starting timestamp (milliseconds).

    Returns:
        pd.DataFrame: DataFrame containing the merged data with 'timestamp_ms' index.
    """
    mdaq_data = []
    isi_accumulator_us = 0
    
    if not os.path.isdir(mdaq_folder):
        raise NotADirectoryError(f"mDAQ folder not found: {mdaq_folder}")

    # Find CSV files named with digits
    files = [f for f in os.listdir(mdaq_folder) if f.endswith('.csv') and f[:-4].isdigit()]
    sorted_files = sorted(files, key=lambda x: int(x[:-4]))

    if not sorted_files:
        raise FileNotFoundError(f"No mDAQ CSV files found in: {mdaq_folder}")

    # Columns based on mDAQ_file_merge.py
    columns = [
        'ecg', 'eda', 'ppg_ir', 'ppg_red', 'acc_x', 'acc_y', 'acc_z',
        'gyr_x', 'gyr_y', 'gyr_z', 'batt', 'relative_humidity', 'ambient_temp', 'body_temp'
    ]
    
    # We will build a list of dicts for DataFrame creation
    data_rows = []

    for filename in tqdm(sorted_files, desc="Loading mDAQ files"):
        file_path = os.path.join(mdaq_folder, filename)
        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                reader = csv.reader(f)
                try:
                    next(reader) # Skip header
                except StopIteration:
                    continue

                for row in reader:
                    if len(row) < 12:
                        continue

                    try:
                        isi_us = int(float(row[11]))
                        isi_accumulator_us += isi_us
                        timestamp_ms = start_time_ms + (isi_accumulator_us // 1000)

                        # Extract values
                        # row indices based on mDAQ_file_merge.py
                        # 0: ecg, 1: eda, 2: ir, 3: red, 4-6: acc, 7-9: gyr, 12: batt, 13: rh, 14: amb, 15: body
                        
                        vals = {
                            'timestamp_ms': timestamp_ms,
                            'ecg': float(row[0]) if row[0] else np.nan,
                            'eda': row[1], # Keep as object/string if needed, or float? mDAQ_file_merge kept as string. Let's try float but handle errors.
                            'ppg_ir': float(row[2]) if len(row) > 2 and row[2] else np.nan,
                            'ppg_red': float(row[3]) if len(row) > 3 and row[3] else np.nan,
                            'acc_x': float(row[4]) if len(row) > 4 and row[4] else np.nan,
                            'acc_y': float(row[5]) if len(row) > 5 and row[5] else np.nan,
                            'acc_z': float(row[6]) if len(row) > 6 and row[6] else np.nan,
                            'gyr_x': float(row[7]) if len(row) > 7 and row[7] else np.nan,
                            'gyr_y': float(row[8]) if len(row) > 8 and row[8] else np.nan,
                            'gyr_z': float(row[9]) if len(row) > 9 and row[9] else np.nan,
                            'batt': float(row[12]) if len(row) > 12 and row[12] else np.nan,
                            'relative_humidity': float(row[13]) if len(row) > 13 and row[13] else np.nan,
                            'ambient_temp': float(row[14]) if len(row) > 14 and row[14] else np.nan,
                            'body_temp': float(row[15]) if len(row) > 15 and row[15] else np.nan,
                        }
                        
                        # EDA special handling if it's raw string
                        try:
                            vals['eda'] = float(vals['eda'])
                        except (ValueError, TypeError):
                            vals['eda'] = np.nan

                        data_rows.append(vals)

                    except (ValueError, IndexError):
                        continue
                        
        except Exception as e:
            logging.error(f"Error reading {filename}: {e}")

    df = pd.DataFrame(data_rows)
    if not df.empty:
        df = df.sort_values('timestamp_ms').drop_duplicates(subset=['timestamp_ms'], keep='last')
        
        # Resample to 100Hz (10ms)
        # Create a new time index
        t_start = df['timestamp_ms'].iloc[0]
        t_end = df['timestamp_ms'].iloc[-1]
        
        # 100Hz = 10ms interval
        new_index = np.arange(t_start, t_end + 1, 10)
        
        # Set index to timestamp_ms
        df = df.set_index('timestamp_ms')
        
        # Reindex and interpolate
        # Use 'index' to keep numeric index for interpolation
        df_resampled = df.reindex(df.index.union(new_index)).interpolate(method='index').reindex(new_index)
        
        # Reset index to make timestamp_ms a column again
        df_resampled = df_resampled.reset_index().rename(columns={'index': 'timestamp_ms'})
        
        return df_resampled
        
    return df

def load_labels(file_path: str) -> pd.DataFrame:
    """
    Loads labels from a CSV file.
    Expects columns: 'timestamp_ms', 'label' (or similar).
    """
    df = pd.read_csv(file_path)
    # Normalize column names
    df.columns = [c.lower() for c in df.columns]
    
    if 'timestamp_ms' not in df.columns:
        # Try to find a timestamp column
        ts_cols = [c for c in df.columns if 'time' in c or 'ts' in c]
        if ts_cols:
            df = df.rename(columns={ts_cols[0]: 'timestamp_ms'})
        else:
            raise ValueError("Label file must have a timestamp column")
            
    if 'label' not in df.columns:
        # Try to find a label column
        lbl_cols = [c for c in df.columns if 'label' in c or 'event' in c or 'tag' in c]
        if lbl_cols:
            df = df.rename(columns={lbl_cols[0]: 'label'})
        else:
            raise ValueError("Label file must have a label column")

    return df[['timestamp_ms', 'label']]

def merge_labels(data_df: pd.DataFrame, labels_df: pd.DataFrame) -> pd.DataFrame:
    """
    Merges labels into the data DataFrame using nearest timestamp.
    """
    data_df = data_df.sort_values('timestamp_ms')
    labels_df = labels_df.sort_values('timestamp_ms')
    
    # Ensure types match
    data_df['timestamp_ms'] = data_df['timestamp_ms'].astype(np.int64)
    labels_df['timestamp_ms'] = labels_df['timestamp_ms'].astype(np.int64)
    
    merged = pd.merge_asof(
        data_df,
        labels_df,
        on='timestamp_ms',
        direction='nearest',
        tolerance=100 
    )
    
    # If labels are states, we might want to ffill?
    # But let's stick to simple merge for now, or maybe ffill if 'label' is NaN?
    # Actually, if labels are sparse timestamps, merge_asof with direction='backward' might be better to apply label to subsequent samples?
    # But visualize_mdaq_V3 treats them as point events for plotting (InfiniteLine).
    # Let's just return the merged dataframe with sparse labels.
    
    return merged
