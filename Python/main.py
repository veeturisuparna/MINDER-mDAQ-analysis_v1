import sys
import os
import numpy as np
import pandas as pd
from PyQt5.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QPushButton, QLabel, QFileDialog, QTableWidget, QTableWidgetItem,
    QHeaderView, QMessageBox, QSplitter, QFrame, QTabWidget, QCheckBox,
    QProgressBar, QGroupBox, QFormLayout
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
import pyqtgraph as pg

# --- 1. SETUP PATHS & IMPORTS ---
# Ensure we can find the 'analysis' folder relative to this file
current_dir = os.path.dirname(os.path.abspath(__file__)) # src/gui
src_dir = os.path.dirname(current_dir)                   # src
if src_dir not in sys.path:
    sys.path.append(src_dir)

# Import the EXISTING logic from your image
try:
    from analysis import preprocessing, peak_detection, sqi, data_loader
except ImportError as e:
    # Fallback/Debug print if files are missing
    print(f"Critical Import Error: {e}")
    print(f"Looking in: {src_dir}")

# --- 2. HELPER CLASSES ---

class PlainAxis(pg.AxisItem):
    """Formats plot axes to simple decimals."""
    def tickStrings(self, values, scale, spacing):
        return [f"{v:.2f}" for v in values]

class StitchingWorker(QThread):
    """Background thread to combine multiple CSV files."""
    progress = pyqtSignal(int)
    finished = pyqtSignal(object) # Returns combined DataFrame
    error = pyqtSignal(str)

    def __init__(self, folder):
        super().__init__()
        self.folder = folder

    def run(self):
        try:
            # Sort files to ensure time order
            files = [f for f in os.listdir(self.folder) if f.lower().endswith('.csv')]
            files.sort()

            if not files:
                self.error.emit("No CSV files found in folder.")
                return

            df_list = []
            total = len(files)

            for i, f in enumerate(files):
                path = os.path.join(self.folder, f)
                try:
                    df = pd.read_csv(path)
                    # Normalize columns (Upper case for check, then standard mapping)
                    df.columns = [c.upper() for c in df.columns]
                    
                    # Map to standard names expected by the GUI
                    rename_map = {}
                    for c in df.columns:
                        if 'ECG' in c: rename_map[c] = 'ecg'
                        elif 'PPG' in c and 'RED' not in c: rename_map[c] = 'ppg_ir'
                        elif 'TIMESTAMP' in c: rename_map[c] = 'timestamp_ms'
                    
                    df.rename(columns=rename_map, inplace=True)
                    
                    # Keep only relevant columns to save memory
                    cols_to_keep = [c for c in ['ecg', 'ppg_ir', 'timestamp_ms'] if c in df.columns]
                    df_list.append(df[cols_to_keep])
                    
                except Exception as e:
                    print(f"Skipping {f}: {e}")
                
                self.progress.emit(int((i / total) * 100))

            if not df_list:
                self.error.emit("Failed to load any data.")
                return

            # Combine
            full_df = pd.concat(df_list, ignore_index=True)
            
            # Create timestamp if missing (assume 250Hz)
            if 'timestamp_ms' not in full_df.columns:
                full_df['timestamp_ms'] = np.arange(len(full_df)) * (1000/250.0)
                
            self.finished.emit(full_df)

        except Exception as e:
            self.error.emit(str(e))

# --- 3. MAIN WINDOW CLASS ---

class MainWindow(QMainWindow):
    def __init__(self, config=None):
        super().__init__()
        self.setWindowTitle("BioSignal Stitched Analysis")
        self.resize(1400, 900)
        
        self.config = config if config else {}
        self.data_df = None
        self.fs = 250.0  # Default, will calculate on load
        
        # UI State
        self.time_array = None
        self.ecg_filtered = None
        self.ppg_filtered = None
        
        self.init_ui()
        
        # Auto-load if config passed from Wizard
        if self.config.get('mdaq_folder'):
            self.start_loading(self.config['mdaq_folder'])

    def init_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        layout = QVBoxLayout(central)

        # -- Toolbar --
        toolbar = QHBoxLayout()
        
        self.btn_load = QPushButton("Load Folder")
        self.btn_load.clicked.connect(self.browse_folder)
        toolbar.addWidget(self.btn_load)
        
        self.btn_reset = QPushButton("Reset Zoom")
        self.btn_reset.clicked.connect(self.reset_views)
        toolbar.addWidget(self.btn_reset)
        
        self.btn_analyze = QPushButton("Run Analysis (Current View)")
        self.btn_analyze.setStyleSheet("background-color: #4CAF50; color: white;")
        self.btn_analyze.clicked.connect(self.analyze_view)
        toolbar.addWidget(self.btn_analyze)
        
        self.progress = QProgressBar()
        self.progress.setVisible(False)
        toolbar.addWidget(self.progress)
        
        layout.addLayout(toolbar)

        # -- Checkboxes --
        checks = QHBoxLayout()
        self.cb_raw = QCheckBox("Show Raw")
        self.cb_raw.stateChanged.connect(self.update_plots)
        checks.addWidget(self.cb_raw)
        
        self.cb_clean = QCheckBox("Show Clean")
        self.cb_clean.setChecked(True)
        self.cb_clean.stateChanged.connect(self.update_plots)
        checks.addWidget(self.cb_clean)
        
        self.cb_peaks = QCheckBox("Show Peaks")
        self.cb_peaks.setChecked(True)
        self.cb_peaks.stateChanged.connect(self.update_plots)
        checks.addWidget(self.cb_peaks)
        
        layout.addLayout(checks)

        # -- Plots (Splitter) --
        splitter = QSplitter(Qt.Vertical)
        
        # ECG
        self.ecg_plot = pg.PlotWidget(title="ECG", axisItems={'left': PlainAxis(orientation='left')})
        self.ecg_plot.showGrid(x=True, y=True)
        self.ecg_plot.addLegend()
        self.ecg_plot.setMouseEnabled(x=True, y=True) # ENABLE ZOOM/PAN
        splitter.addWidget(self.ecg_plot)
        
        # PPG
        self.ppg_plot = pg.PlotWidget(title="PPG", axisItems={'left': PlainAxis(orientation='left')})
        self.ppg_plot.showGrid(x=True, y=True)
        self.ppg_plot.setXLink(self.ecg_plot) # Link X-Axis
        self.ppg_plot.setMouseEnabled(x=True, y=True)
        splitter.addWidget(self.ppg_plot)
        
        layout.addWidget(splitter)
        
        # -- Results Table --
        self.table = QTableWidget()
        self.table.setColumnCount(3)
        self.table.setHorizontalHeaderLabels(["Metric", "ECG", "PPG"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setMaximumHeight(200)
        layout.addWidget(self.table)

    def browse_folder(self):
        d = QFileDialog.getExistingDirectory(self, "Select Data Folder")
        if d:
            self.start_loading(d)

    def start_loading(self, folder):
        self.progress.setVisible(True)
        self.progress.setValue(0)
        
        self.worker = StitchingWorker(folder)
        self.worker.progress.connect(self.progress.setValue)
        self.worker.finished.connect(self.on_data_loaded)
        self.worker.error.connect(lambda e: QMessageBox.critical(self, "Error", e))
        self.worker.start()

    def on_data_loaded(self, df):
        self.progress.setVisible(False)
        self.data_df = df
        
        # Calculate Time & FS
        t_ms = self.data_df['timestamp_ms'].values
        duration_s = (t_ms[-1] - t_ms[0]) / 1000.0
        self.fs = len(df) / duration_s if duration_s > 0 else 250.0
        self.time_array = (t_ms - t_ms[0]) / 1000.0
        
        QMessageBox.information(self, "Loaded", f"Stitched {len(df)} samples.\nDuration: {duration_s/60:.1f} mins\nEst. FS: {self.fs:.1f} Hz")
        
        self.process_signals()
        self.reset_views()
        self.update_plots()

    def process_signals(self):
        """Uses the EXISTING analysis folder logic."""
        if self.data_df is None: return
        
        try:
            # 1. Filter ECG
            # Check which function exists in your preprocessing.py
            if hasattr(preprocessing, 'filter_ecg_robust'):
                self.ecg_filtered = preprocessing.filter_ecg_robust(self.data_df['ecg'].values, self.fs)
            else:
                self.ecg_filtered = preprocessing.filter_ecg(self.data_df['ecg'].values, self.fs)
                
            # 2. Filter PPG
            if hasattr(preprocessing, 'filter_ppg_robust'):
                self.ppg_filtered = preprocessing.filter_ppg_robust(self.data_df['ppg_ir'].values, self.fs)
            else:
                # Fallback if specific function missing
                self.ppg_filtered = self.data_df['ppg_ir'].values 
                
        except Exception as e:
            QMessageBox.warning(self, "Processing Error", f"Could not process signals: {e}")
            # Fallback to raw so user sees something
            self.ecg_filtered = self.data_df['ecg'].values
            self.ppg_filtered = self.data_df['ppg_ir'].values

    def analyze_view(self):
        """Runs peak detection and SQI on the currently zoomed area."""
        if self.data_df is None: return
        
        # Get visible range
        view_range = self.ecg_plot.getViewBox().viewRange()[0]
        t_min, t_max = view_range
        
        mask = (self.time_array >= t_min) & (self.time_array <= t_max)
        if not np.any(mask): return
        
        ecg_sub = self.ecg_filtered[mask]
        ppg_sub = self.ppg_filtered[mask]
        
        try:
            # Detect Peaks
            ecg_peaks = peak_detection.detect_ecg_peaks(ecg_sub, self.fs)
            ppg_peaks = peak_detection.detect_ppg_peaks(ppg_sub, self.fs)
            
            # Map back to global time for plotting
            start_idx = np.where(mask)[0][0]
            self.plot_peaks(ecg_peaks + start_idx, ppg_peaks + start_idx)
            
            # SQI
            ecg_sqi = sqi.calculate_ecg_metrics(ecg_sub, self.fs)
            # Check if ppg metric function exists or use placeholder
            if hasattr(sqi, 'calculate_ppg_metrics'):
                ppg_sqi = sqi.calculate_ppg_metrics(ppg_sub, self.fs)
            else:
                ppg_sqi = {'note': 'Not impl'}
                
            self.update_table(ecg_sqi, ppg_sqi)
            
        except Exception as e:
            QMessageBox.warning(self, "Analysis Error", str(e))

    def plot_peaks(self, ecg_idxs, ppg_idxs):
        # Remove old peaks
        if hasattr(self, 'ecg_scatter'): self.ecg_plot.removeItem(self.ecg_scatter)
        if hasattr(self, 'ppg_scatter'): self.ppg_plot.removeItem(self.ppg_scatter)
        
        # Plot new
        t = self.time_array
        if len(ecg_idxs) > 0:
            self.ecg_scatter = pg.ScatterPlotItem(x=t[ecg_idxs], y=self.ecg_filtered[ecg_idxs], pen='r', brush='r')
            self.ecg_plot.addItem(self.ecg_scatter)
            
        if len(ppg_idxs) > 0:
            self.ppg_scatter = pg.ScatterPlotItem(x=t[ppg_idxs], y=self.ppg_filtered[ppg_idxs], pen='c', brush='c')
            self.ppg_plot.addItem(self.ppg_scatter)

    def update_table(self, ecg_data, ppg_data):
        self.table.setRowCount(0)
        all_keys = sorted(list(set(ecg_data.keys()) | set(ppg_data.keys())))
        
        for k in all_keys:
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(k))
            
            e_val = ecg_data.get(k, '-')
            if isinstance(e_val, float): e_val = f"{e_val:.4f}"
            self.table.setItem(r, 1, QTableWidgetItem(str(e_val)))
            
            p_val = ppg_data.get(k, '-')
            if isinstance(p_val, float): p_val = f"{p_val:.4f}"
            self.table.setItem(r, 2, QTableWidgetItem(str(p_val)))

    def update_plots(self):
        if self.data_df is None: return
        
        self.ecg_plot.clear()
        self.ppg_plot.clear()
        
        t = self.time_array
        
        # Plot ECG
        if self.cb_raw.isChecked():
            self.ecg_plot.plot(t, self.data_df['ecg'].values, pen=pg.mkPen('gray', width=1), autoDownsample=True)
        if self.cb_clean.isChecked():
            self.ecg_plot.plot(t, self.ecg_filtered, pen=pg.mkPen('g', width=1), autoDownsample=True)
            
        # Plot PPG
        if self.cb_raw.isChecked():
            self.ppg_plot.plot(t, self.data_df['ppg_ir'].values, pen=pg.mkPen('gray', width=1), autoDownsample=True)
        if self.cb_clean.isChecked():
            self.ppg_plot.plot(t, self.ppg_filtered, pen=pg.mkPen('c', width=1), autoDownsample=True)

    def reset_views(self):
        self.ecg_plot.autoRange()
        self.ppg_plot.autoRange()