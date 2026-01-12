import sys, os, logging
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, savgol_filter

# macOS Qt quirk
if sys.platform == "darwin":
    os.environ["QT_MAC_WANTS_LAYER"] = "1"

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QFileDialog, QLabel, QPushButton, QMessageBox, QCheckBox, 
    QComboBox, QSpinBox
)
from PyQt5.QtCore import Qt, pyqtSignal
import pyqtgraph as pg

# --- Custom ViewBox for Drag-to-Select ---
class EditableViewBox(pg.ViewBox):
    # Signal: start_x, current_x, is_finished
    sigDragRegion = pyqtSignal(float, float, bool)

    def __init__(self, *args, **kwds):
        pg.ViewBox.__init__(self, *args, **kwds)
        self.is_editing = False
        self.drag_start_pt = None

    def mouseDragEvent(self, ev, axis=None):
        # Only intercept drag if in editing mode and using Left Button
        if self.is_editing and ev.button() == Qt.LeftButton:
            ev.accept()
            
            # Map mouse screen position to data coordinates
            pos = self.mapSceneToView(ev.scenePos())
            
            if ev.isStart():
                self.drag_start_pt = pos.x()
                self.sigDragRegion.emit(pos.x(), pos.x(), False)
            elif ev.isFinish():
                if self.drag_start_pt is not None:
                    self.sigDragRegion.emit(self.drag_start_pt, pos.x(), True)
                self.drag_start_pt = None
            else: # Moving
                if self.drag_start_pt is not None:
                    self.sigDragRegion.emit(self.drag_start_pt, pos.x(), False)
        else:
            # Otherwise behave like a normal plot (Pan/Zoom)
            pg.ViewBox.mouseDragEvent(self, ev, axis)

# --- Custom axis for plain numbers ---
class PlainAxis(pg.AxisItem):
    def tickStrings(self, values, scale, spacing):
        return [f"{v:.4g}" for v in values]

def setup_logger():
    log = logging.getLogger("mdaq_viewer")
    log.setLevel(logging.INFO)
    if not log.handlers:
        ch = logging.StreamHandler(sys.stdout)
        ch.setFormatter(logging.Formatter("%(message)s"))
        log.addHandler(ch)
    return log

class PerformanceViewer(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("mDAQ Viewer v8: Drag-to-Select Patching")
        self.resize(1280, 800)
        self.log = setup_logger()
        
        # --- Config ---
        self.scalers = {
            "ecg": 1000.0,  # Input mV -> Display µV
            "eda": 1.0,     # Input µS -> Display µS
            "gsr": 1.0,
            "acc_x": 1.0, "acc_y": 1.0, "acc_z": 1.0,
            "gyr_x": 1.0, "gyr_y": 1.0, "gyr_z": 1.0
        }
        
        self.fs = 0.0
        self.region_item = None
        self.current_col = None
        
        self.init_ui()
        
        if len(sys.argv) > 1 and os.path.exists(sys.argv[1]):
            self.load_data(Path(sys.argv[1]))

    def init_ui(self):
        main_widget = QWidget()
        layout = QVBoxLayout()
        layout.setContentsMargins(5,5,5,5)
        
        # --- Row 1: Controls ---
        row1 = QHBoxLayout()
        
        btn_load = QPushButton("📂 Load CSV")
        btn_load.clicked.connect(self.open_file_dialog)
        row1.addWidget(btn_load)
        
        row1.addSpacing(15)
        row1.addWidget(QLabel("Signal:"))
        self.combo_signal = QComboBox()
        self.combo_signal.setMinimumWidth(120)
        self.combo_signal.currentTextChanged.connect(self.on_signal_change)
        row1.addWidget(self.combo_signal)
        
        row1.addSpacing(15)
        row1.addWidget(QLabel("View Rate:"))
        self.spin_rate = QSpinBox()
        self.spin_rate.setRange(10, 2000)
        self.spin_rate.setValue(30) # Default 30Hz for speed
        self.spin_rate.setSuffix(" Hz")
        self.spin_rate.valueChanged.connect(self.refresh_plot)
        row1.addWidget(self.spin_rate)
        
        row1.addSpacing(15)
        self.cb_filter = QCheckBox("Filter (ECG 8-27Hz, EDA <4Hz)")
        self.cb_filter.setChecked(True)
        self.cb_filter.toggled.connect(self.refresh_plot)
        row1.addWidget(self.cb_filter)

        row1.addSpacing(15)
        self.cb_smooth = QCheckBox("Smooth Noise")
        self.cb_smooth.setToolTip("Apply Savitzky-Golay smoothing to remove fuzz")
        self.cb_smooth.toggled.connect(self.refresh_plot)
        row1.addWidget(self.cb_smooth)
        
        row1.addStretch(1)
        layout.addLayout(row1)
        
        # --- Row 2: Tools ---
        row2 = QHBoxLayout()
        
        self.btn_rect = QPushButton("⌕ Zoom Box")
        self.btn_rect.setCheckable(True); self.btn_rect.setChecked(True)
        self.btn_rect.clicked.connect(lambda: self.set_mouse_mode('rect'))
        row2.addWidget(self.btn_rect)
        
        self.btn_pan = QPushButton("✋ Pan")
        self.btn_pan.setCheckable(True)
        self.btn_pan.clicked.connect(lambda: self.set_mouse_mode('pan'))
        row2.addWidget(self.btn_pan)
        
        row2.addSpacing(10)
        btn_fit = QPushButton("↔ Fit View")
        btn_fit.clicked.connect(self.fit_view)
        row2.addWidget(btn_fit)

        # EDA Tools
        row2.addSpacing(30)
        row2.addWidget(QLabel("<b>EDA Doctor:</b>"))
        self.btn_edit = QPushButton("Enable Editing")
        self.btn_edit.setCheckable(True)
        self.btn_edit.setStyleSheet("background-color: #e3f2fd; color: black;")
        self.btn_edit.toggled.connect(self.toggle_edit_mode)
        row2.addWidget(self.btn_edit)
        
        self.btn_patch = QPushButton("✂️ Patch")
        self.btn_patch.setStyleSheet("background-color: #ffcdd2; color: black; font-weight: bold;")
        self.btn_patch.clicked.connect(self.patch_artifact)
        self.btn_patch.setEnabled(False)
        row2.addWidget(self.btn_patch)
        
        row2.addStretch(1)
        layout.addLayout(row2)
        
        # --- Plot ---
        # USE CUSTOM VIEWBOX HERE
        self.vb = EditableViewBox()
        self.vb.sigDragRegion.connect(self.on_drag_region)
        
        self.axis_left = PlainAxis(orientation='left')
        self.plot_widget = pg.PlotWidget(viewBox=self.vb, axisItems={'left': self.axis_left})
        self.plot_widget.setBackground('w')
        self.plot_widget.showGrid(x=True, y=True, alpha=0.3)
        self.plot_widget.getAxis('bottom').setPen('k'); self.plot_widget.getAxis('bottom').setTextPen('k')
        self.plot_widget.getAxis('left').setPen('k'); self.plot_widget.getAxis('left').setTextPen('k')
        
        layout.addWidget(self.plot_widget)
        
        self.lbl_status = QLabel("Ready")
        layout.addWidget(self.lbl_status)
        
        main_widget.setLayout(layout)
        self.setCentralWidget(main_widget)
        
        # Initialize Plot Curve
        self.curve = self.plot_widget.plot(pen=pg.mkPen('b', width=1.5))

    def open_file_dialog(self):
        fname, _ = QFileDialog.getOpenFileName(self, "Open CSV", "", "CSV (*.csv)")
        if fname: self.load_data(Path(fname))

    def load_data(self, path: Path):
        self.lbl_status.setText("Loading...")
        QApplication.processEvents()
        try:
            df = pd.read_csv(path, low_memory=False)
            if "timestamp_ms" not in df.columns: raise ValueError("No timestamp_ms")
            
            # --- 1. Auto-Clean EDA [> 500 only] ---
            # REMOVED the < 0 check completely. Only filtering saturation > 500 or sentinel -99.
            for col in ["eda", "gsr"]:
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors='coerce')
                    
                    # Log range for debug
                    self.log.info(f"{col} Raw Range: Min={df[col].min()}, Max={df[col].max()}")
                    
                    bad_mask = (df[col] > 500) | (df[col] == -99) | (df[col] == -99.0)
                    
                    if bad_mask.sum() > 0:
                        self.log.info(f"Auto-cleaning {col}: {bad_mask.sum()} pts (only > 500 or -99)")
                        df.loc[bad_mask, col] = np.nan
                        df[col] = df[col].interpolate(method='linear', limit_direction='both')

            # --- 2. Time & FS ---
            df["timestamp_ms"] = pd.to_numeric(df["timestamp_ms"], errors='coerce')
            df = df.dropna(subset=["timestamp_ms"])
            df["timestamp_ms"] = df["timestamp_ms"].astype(np.int64)
            
            diffs = np.diff(df["timestamp_ms"].values)
            diffs = diffs[diffs > 0]
            if len(diffs) > 0:
                self.fs = 1000.0 / np.median(diffs)
            else:
                self.fs = 100.0
                
            t0 = df["timestamp_ms"].iloc[0]
            df["relative_time_s"] = (df["timestamp_ms"] - t0) / 1000.0
            
            # Convert numerics
            for c in df.columns:
                if c not in ["label", "relative_time_s", "timestamp_ms"]:
                    df[c] = pd.to_numeric(df[c], errors='coerce')
            
            self.data = df
            
            # Update Combo
            num_cols = [c for c in df.columns if c not in ["label", "relative_time_s", "timestamp_ms"]]
            self.combo_signal.blockSignals(True)
            self.combo_signal.clear()
            self.combo_signal.addItems(sorted(num_cols))
            
            # Smart Default
            default = "ecg" if "ecg" in num_cols else num_cols[0]
            self.combo_signal.setCurrentText(default)
            self.combo_signal.blockSignals(False)
            
            self.lbl_status.setText(f"Loaded {path.name} | Fs: {self.fs:.1f}Hz")
            self.on_signal_change(default)
            
        except Exception as e:
            QMessageBox.critical(self, "Error", str(e))

    def on_signal_change(self, name):
        self.current_col = name
        self.refresh_plot()
        self.fit_view()

    # --- Filtering ---
    def apply_filter(self, sig, col_name):
        if self.fs <= 0: return sig
        nyq = 0.5 * self.fs
        
        # 1. Bandpass / Lowpass Filters
        if col_name == "ecg":
            # Bandpass 8-27 Hz (Order 4)
            b, a = butter(4, [8.0/nyq, 27.0/nyq], btype='band')
            sig = filtfilt(b, a, sig)
            
        elif col_name in ["eda", "gsr"]:
            # Lowpass 4 Hz (Order 4)
            b, a = butter(4, 4.0/nyq, btype='low')
            sig = filtfilt(b, a, sig)
        
        return sig

    def refresh_plot(self):
        if not hasattr(self, 'data') or self.current_col is not None and self.current_col not in self.data.columns:
            return

        col = self.current_col
        
        # 1. Get Full Data
        scaler = self.scalers.get(col, 1.0)
        raw_y = self.data[col].values * scaler
        t = self.data["relative_time_s"].values
        
        # 2. Apply Bandpass Filter (if checked)
        if self.cb_filter.isChecked():
            if np.isnan(raw_y).any():
                y_filled = pd.Series(raw_y).interpolate().fillna(method='bfill').fillna(method='ffill').values
                y_processed = self.apply_filter(y_filled, col)
            else:
                y_processed = self.apply_filter(raw_y, col)
        else:
            y_processed = raw_y

        # 3. Apply Smoothing (Savitzky-Golay) - NEW
        if self.cb_smooth.isChecked() and len(y_processed) > 0:
            # Rigorous smoothing: 
            # Window size ~100ms (aggressive smoothing for heavy noise)
            # Polynomial order 2 (stiffer, less tracking of noise)
            window_len = int(self.fs * 0.10)
            if window_len % 2 == 0: window_len += 1 # Must be odd
            if window_len < 5: window_len = 5
            
            if len(y_processed) > window_len:
                y_processed = savgol_filter(y_processed, window_len, 2)

        # 4. Downsample for Display (Fast Slicing)
        target_hz = self.spin_rate.value()
        if self.fs > target_hz:
            step = int(self.fs / target_hz)
            t_plot = t[::step]
            y_plot = y_processed[::step]
        else:
            t_plot = t
            y_plot = y_processed
            
        # 5. Update Curve
        if col == "ecg": color = "#00AA00" # Green
        elif col in ["eda", "gsr"]: color = "#9C27B0" # Purple
        elif col in ["ir", "red"]: color = "#F44336" # Red
        else: color = 'b'
        
        self.curve.setData(t_plot, y_plot, pen=pg.mkPen(color, width=1.5))
        self.plot_widget.setLabel('left', f"{col.upper()}")
        self.plot_widget.setLabel('bottom', "Time (s)")

    def fit_view(self):
        # Auto Range First
        self.plot_widget.enableAutoRange()
        
        # Then Apply Specific Limits if needed
        col = self.current_col
        if not col: return
        
        if col == "ecg":
            # Snap to +/- 1000 µV
            self.plot_widget.setYRange(-1000, 1000, padding=0)
        # EDA/GSR limits removed to allow full X/Y zooming and auto-scaling

    # --- Mouse Modes ---
    def set_mouse_mode(self, mode):
        # When user clicks Zoom or Pan, ensure Edit is OFF
        if mode in ['rect', 'pan']:
            self.btn_edit.setChecked(False) # this triggers toggle_edit_mode(False)
        
        self.btn_rect.setChecked(mode == 'rect')
        self.btn_pan.setChecked(mode == 'pan')
        
        if mode == 'rect':
            self.vb.setMouseMode(pg.ViewBox.RectMode)
        else:
            self.vb.setMouseMode(pg.ViewBox.PanMode)

    # --- Editing ---
    def toggle_edit_mode(self, active):
        if not self.current_col or self.current_col not in ["eda", "gsr"]:
            if active:
                QMessageBox.warning(self, "Mode Error", "Editing is only available for EDA signals.")
                self.btn_edit.setChecked(False)
            return

        # Toggle the custom ViewBox editing state
        self.vb.is_editing = active
        
        if active:
            # Uncheck others to avoid confusion, but we don't change ViewBox mode
            # The ViewBox intercept logic works regardless of Pan/Rect mode
            self.btn_rect.setChecked(False)
            self.btn_pan.setChecked(False)
            
            # Ensure Region Item exists
            if not self.region_item:
                self.region_item = pg.LinearRegionItem(values=[0, 0], brush=pg.mkBrush(255, 0, 0, 50))
                self.region_item.setZValue(10)
                self.region_item.sigRegionChanged.connect(self.update_region_info)
                self.plot_widget.addItem(self.region_item)
            
            # Hide it initially until drag starts? Or just leave it.
            # We'll leave it as is, maybe reset to 0 width to show it's ready for new input
            self.region_item.setRegion([0, 0])
            self.region_item.setVisible(False)
            
            self.btn_patch.setEnabled(True)
            self.lbl_status.setText("Editing ON: Drag mouse to draw selection box (like Zoom Box).")
        else:
            # Restore default mode (Zoom Box)
            self.set_mouse_mode('rect')
            
            if self.region_item:
                self.plot_widget.removeItem(self.region_item)
                self.region_item = None
            self.btn_patch.setEnabled(False)
            self.lbl_status.setText("Editing OFF.")

    def on_drag_region(self, x_start, x_current, is_finish):
        # Callback from Custom ViewBox
        if not self.region_item: return
        
        self.region_item.setVisible(True)
        mn = min(x_start, x_current)
        mx = max(x_start, x_current)
        self.region_item.setRegion([mn, mx])
        self.lbl_status.setText(f"Selection: {mn:.2f}s - {mx:.2f}s")

    def update_region_info(self):
        if self.region_item:
            mn, mx = self.region_item.getRegion()
            self.lbl_status.setText(f"Selected: {mn:.2f}s - {mx:.2f}s")

    def patch_artifact(self):
        if not self.region_item or not self.current_col: return
        min_x, max_x = self.region_item.getRegion()
        
        mask = (self.data["relative_time_s"] >= min_x) & (self.data["relative_time_s"] <= max_x)
        if not mask.any(): 
            self.lbl_status.setText("No data in selection.")
            return

        col = self.current_col
        # Edit source data
        self.data.loc[mask, col] = np.nan
        self.data[col] = self.data[col].interpolate(method='linear', limit_direction='both')
        
        self.refresh_plot()
        self.lbl_status.setText(f"Patched {col} ({min_x:.1f}s - {max_x:.1f}s)")

if __name__ == "__main__":
    app = QApplication(sys.argv)
    viewer = PerformanceViewer()
    viewer.show()
    sys.exit(app.exec_())