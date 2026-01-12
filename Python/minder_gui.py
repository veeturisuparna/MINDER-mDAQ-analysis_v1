import sys
import os
import numpy as np
import pandas as pd
from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QPushButton, QLabel, QFileDialog, QTableWidget, QTableWidgetItem,
    QHeaderView, QMessageBox, QSplitter, QFrame, QTabWidget, QCheckBox,
    QWizard, QWizardPage, QGroupBox, QFormLayout, QLineEdit, QComboBox, QSpinBox
)
from PyQt5.QtCore import Qt, pyqtSignal
import pyqtgraph as pg

# Import your existing processor
from processor import BioSignalProcessor

# --- Custom Axis for pretty numbers ---
class PlainAxis(pg.AxisItem):
    def tickStrings(self, values, scale, spacing):
        return [f"{v:.2f}" for v in values]

# --- THE WIZARD (Configuration) ---
class ConfigPage(QWizardPage):
    def __init__(self):
        super().__init__()
        self.setTitle("Configuration")
        layout = QVBoxLayout()
        
        # Folder Selection
        file_group = QGroupBox("Data Selection")
        flayout = QFormLayout()
        self.path_edit = QLineEdit()
        btn = QPushButton("Browse Folder...")
        btn.clicked.connect(self.browse)
        flayout.addRow("CSV Folder:", self.create_row(self.path_edit, btn))
        file_group.setLayout(flayout)
        layout.addWidget(file_group)

        # Analysis Settings
        sett_group = QGroupBox("Analysis Settings")
        slayout = QFormLayout()
        
        self.ecg_cb = QComboBox()
        self.ecg_cb.addItems(['pantompkins', 'neurokit', 'elgendi'])
        slayout.addRow("ECG Detector:", self.ecg_cb)
        
        self.ppg_cb = QComboBox()
        self.ppg_cb.addItems(['elgendi', 'bishop'])
        slayout.addRow("PPG Detector:", self.ppg_cb)
        
        self.filt_cb = QComboBox()
        self.filt_cb.addItems(['linear', 'wavelet'])
        slayout.addRow("Filter Method:", self.filt_cb)
        
        sett_group.setLayout(slayout)
        layout.addWidget(sett_group)
        self.setLayout(layout)

    def create_row(self, e, b):
        w = QWidget()
        l = QHBoxLayout(w)
        l.setContentsMargins(0,0,0,0)
        l.addWidget(e)
        l.addWidget(b)
        return w

    def browse(self):
        d = QFileDialog.getExistingDirectory(self, "Select Folder")
        if d: self.path_edit.setText(d)
        self.completeChanged.emit()

    def isComplete(self):
        return bool(self.path_edit.text())

class AnalysisWizard(QWizard):
    def __init__(self):
        super().__init__()
        self.page = ConfigPage()
        self.addPage(self.page)
        self.main_window = None

    def accept(self):
        config = {
            'mdaq_folder': self.page.path_edit.text(),
            'ecg_detector': self.page.ecg_cb.currentText(),
            'ppg_detector': self.page.ppg_cb.currentText(),
            'filter_method': self.page.filt_cb.currentText(),
            'ecg_metrics': ['mean', 'std', 'snr', 'kurtosis'], # Defaults
            'ppg_metrics': ['mean', 'std', 'snr'],
            'sqi_source': 'Clean (Filtered)'
        }
        self.main_window = MainWindow(config)
        self.main_window.show()
        super().accept()

# --- THE MAIN VISUALIZER (The code you wanted) ---
class MainWindow(QMainWindow):
    def __init__(self, config):
        super().__init__()
        self.config = config
        self.processor = BioSignalProcessor(config)
        self.setWindowTitle("BioSignal Visualizer")
        self.resize(1200, 800)
        
        self.current_file_index = 0
        self.files = []
        self.data_loaded = False
        
        # Data Containers
        self.time_array = None
        self.raw_ecg = None
        self.raw_ppg = None
        self.clean_ecg = None
        self.clean_ppg = None
        
        self.init_ui()
        self.load_file_list()

    def init_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        layout = QVBoxLayout(central)

        # 1. Top Control Bar
        top_bar = QHBoxLayout()
        
        self.prev_btn = QPushButton("<< Previous File")
        self.prev_btn.clicked.connect(self.prev_file)
        top_bar.addWidget(self.prev_btn)
        
        self.file_label = QLabel("No file loaded")
        self.file_label.setAlignment(Qt.AlignCenter)
        self.file_label.setStyleSheet("font-weight: bold; font-size: 14px;")
        top_bar.addWidget(self.file_label)
        
        self.next_btn = QPushButton("Next File >>")
        self.next_btn.clicked.connect(self.next_file)
        top_bar.addWidget(self.next_btn)
        
        layout.addLayout(top_bar)
        
        # 2. Checkboxes
        check_layout = QHBoxLayout()
        self.cb_raw = QCheckBox("Show Raw")
        self.cb_raw.stateChanged.connect(self.update_plots)
        check_layout.addWidget(self.cb_raw)
        
        self.cb_clean = QCheckBox("Show Clean")
        self.cb_clean.setChecked(True)
        self.cb_clean.stateChanged.connect(self.update_plots)
        check_layout.addWidget(self.cb_clean)
        
        self.cb_peaks = QCheckBox("Show Peaks")
        self.cb_peaks.setChecked(True)
        self.cb_peaks.stateChanged.connect(self.update_plots)
        check_layout.addWidget(self.cb_peaks)
        
        layout.addLayout(check_layout)

        # 3. Main Plots (Splitter)
        splitter = QSplitter(Qt.Vertical)
        
        # ECG Plot
        self.ecg_plot = pg.PlotWidget(title="ECG Signal")
        self.ecg_plot.showGrid(x=True, y=True)
        self.ecg_plot.addLegend()
        splitter.addWidget(self.ecg_plot)
        
        # PPG Plot
        self.ppg_plot = pg.PlotWidget(title="PPG Signal")
        self.ppg_plot.showGrid(x=True, y=True)
        self.ppg_plot.setXLink(self.ecg_plot) # Sync zooming
        splitter.addWidget(self.ppg_plot)
        
        layout.addWidget(splitter)
        
        # 4. Results Table
        self.table = QTableWidget()
        self.table.setColumnCount(4)
        self.table.setHorizontalHeaderLabels(['Metric', 'ECG Value', 'PPG Value', 'Notes'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setMaximumHeight(150)
        layout.addWidget(self.table)

    def load_file_list(self):
        folder = self.config['mdaq_folder']
        if os.path.exists(folder):
            self.files = [f for f in os.listdir(folder) if f.lower().endswith('.csv')]
            if self.files:
                self.load_current_file()
            else:
                self.file_label.setText("No CSV files found!")

    def load_current_file(self):
        if not self.files: return
        
        filename = self.files[self.current_file_index]
        filepath = os.path.join(self.config['mdaq_folder'], filename)
        self.file_label.setText(f"File ({self.current_file_index+1}/{len(self.files)}): {filename}")
        
        # Use PROCESSOR to load
        raw_ecg, raw_ppg = self.processor.load_data(filepath)
        
        if raw_ecg is None:
            QMessageBox.warning(self, "Error", "Could not load file.")
            return

        self.raw_ecg = raw_ecg
        self.raw_ppg = raw_ppg
        
        # Create Time Array (Assuming 250Hz default from processor)
        self.time_array = np.arange(len(raw_ecg)) / self.processor.fs

        # Process Signals
        self.clean_ecg = self.processor.preprocess_signal(raw_ecg, 'ECG')
        self.clean_ppg = self.processor.preprocess_signal(raw_ppg, 'PPG')
        
        # Detect Peaks
        self.ecg_peaks = self.processor.detect_peaks(self.clean_ecg, 'ECG')
        self.ppg_peaks = self.processor.detect_peaks(self.clean_ppg, 'PPG')
        
        # Calculate SQI
        self.ecg_sqi = self.processor.calculate_sqi(self.clean_ecg, self.config['ecg_metrics'], 'ECG')
        self.ppg_sqi = self.processor.calculate_sqi(self.clean_ppg, self.config['ppg_metrics'], 'PPG')
        
        self.update_plots()
        self.update_table()

    def update_plots(self):
        self.ecg_plot.clear()
        self.ppg_plot.clear()
        
        t = self.time_array
        
        # --- Draw ECG ---
        if self.cb_raw.isChecked():
            self.ecg_plot.plot(t, self.raw_ecg, pen=pg.mkPen('gray', width=1), name="Raw")
        if self.cb_clean.isChecked():
            self.ecg_plot.plot(t, self.clean_ecg, pen=pg.mkPen('g', width=2), name="Clean")
            
        if self.cb_peaks.isChecked() and len(self.ecg_peaks) > 0:
            # Scatter plot for peaks
            scatter = pg.ScatterPlotItem(
                x=t[self.ecg_peaks], 
                y=self.clean_ecg[self.ecg_peaks],
                pen='r', brush='r', size=8
            )
            self.ecg_plot.addItem(scatter)

        # --- Draw PPG ---
        if self.cb_raw.isChecked():
            self.ppg_plot.plot(t, self.raw_ppg, pen=pg.mkPen('gray', width=1))
        if self.cb_clean.isChecked():
            self.ppg_plot.plot(t, self.clean_ppg, pen=pg.mkPen('c', width=2))

        if self.cb_peaks.isChecked() and len(self.ppg_peaks) > 0:
            scatter = pg.ScatterPlotItem(
                x=t[self.ppg_peaks], 
                y=self.clean_ppg[self.ppg_peaks],
                pen='m', brush='m', size=8
            )
            self.ppg_plot.addItem(scatter)

    def update_table(self):
        self.table.setRowCount(0)
        
        # Helper to add row
        def add_row(metric, ecg_val, ppg_val):
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(metric))
            self.table.setItem(r, 1, QTableWidgetItem(f"{ecg_val:.4f}" if isinstance(ecg_val, float) else str(ecg_val)))
            self.table.setItem(r, 2, QTableWidgetItem(f"{ppg_val:.4f}" if isinstance(ppg_val, float) else str(ppg_val)))

        # 1. Peak Counts
        add_row("Detected Beats", len(self.ecg_peaks), len(self.ppg_peaks))
        
        # 2. SQI Metrics
        all_keys = set(self.ecg_sqi.keys()) | set(self.ppg_sqi.keys())
        for k in sorted(all_keys):
            e_val = self.ecg_sqi.get(k, '-')
            p_val = self.ppg_sqi.get(k, '-')
            add_row(k, e_val, p_val)

    def next_file(self):
        if self.current_file_index < len(self.files) - 1:
            self.current_file_index += 1
            self.load_current_file()

    def prev_file(self):
        if self.current_file_index > 0:
            self.current_file_index -= 1
            self.load_current_file()