"""Sequence Interface for Genetic Modeling and Analysis (SIGMA) v1.3"""

import sys
import os
import tempfile
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QTextEdit, QVBoxLayout,
    QHBoxLayout, QWidget, QPushButton, QSplitter, QComboBox,
    QLabel, QTabWidget, QLineEdit, QFormLayout, QGroupBox,
    QSpinBox, QTableWidget, QTableWidgetItem, QHeaderView,
    QFileDialog, QMessageBox
)
from PyQt6.QtWebEngineWidgets import QWebEngineView
from PyQt6.QtCore import Qt, QThread, QUrl
from PyQt6.QtGui import QColor


# Модули SIGMA v1.4
from pdb_finder import LocalPDBFinder
from protein_db import PROTEIN_REGISTRY
from seq_analyzer import SequenceAnalyzer, VALID_DNA_CHARS, VALID_PROTEIN_CHARS
from syntax_tools import SequenceSyntaxHighlighter, highlight_mutations, clear_extra_highlights
from viewer_3d import Protein3DViewer
from protein_metrics import ProteinMetricsCalculator
from batch_scanner import BatchMutationScanner, BatchScanWorker
from chart_viewer import BatchChartBuilder, CHART_METRICS_CONFIG


# Принудительно отключаем черные списки видеокарт Chromium на уровне ОС
os.environ["QTWEBENGINE_CHROMIUM_FLAGS"] = "--ignore-gpu-blocklist --disable-gpu-driver-bug-workarounds"
os.environ["QT_ANGLE_PLATFORM"] = "d3d11"

FREE_INPUT_LABEL = "— Свободный ввод (без эталона) —"


def get_resource_path(relative_path):
    """Динамически определяет путь к ресурсам (работает и в .py, и в собранном .exe)"""
    if hasattr(sys, '_MEIPASS'):
        return os.path.join(sys._MEIPASS, relative_path)
    return os.path.join(os.path.abspath("."), relative_path)


if not hasattr(sys, '_MEIPASS'):
    if not os.path.exists('structures'):
        os.makedirs('structures')


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("SIGMA")
        self.resize(1180, 700)

        # Инициализируем движки анализа, метрик и 3D-визуализации
        self.analyzer = SequenceAnalyzer()
        self.metrics_calc = ProteinMetricsCalculator()
        self.viewer_3d = Protein3DViewer()
        self.current_protein_mutations = []
        self.batch_wt_metrics = None
        self.batch_results = []
        self.batch_worker = None
        self.current_chart_html = ""

        self.setup_ui()

    def _create_readonly_field(self, placeholder: str = "—") -> QLineEdit:
        """Создает аккуратное read-only поле с возможностью копирования текста"""
        field = QLineEdit()
        field.setReadOnly(True)
        field.setPlaceholderText(placeholder)
        field.setStyleSheet("background-color: #f7f7f7; color: #222; padding: 4px 6px;")
        return field

    def setup_ui(self):
        main_widget = QWidget()
        self.setCentralWidget(main_widget)

        window_layout = QVBoxLayout(main_widget)
        window_layout.setContentsMargins(6, 6, 6, 6)

        main_splitter = QSplitter(Qt.Orientation.Horizontal)

        # --- ЛЕВАЯ ЧАСТЬ ---
        left_container = QWidget()
        left_layout = QVBoxLayout(left_container)
        left_layout.setContentsMargins(0, 0, 4, 0)

        # Верхняя панель выбора белка + кнопка сброса (всегда видна над вкладками)
        selector_row = QHBoxLayout()
        self.protein_selector = QComboBox()
        self.protein_selector.addItems(PROTEIN_REGISTRY.keys())
        self.protein_selector.addItem(FREE_INPUT_LABEL)
        self.protein_selector.currentIndexChanged.connect(self.on_protein_selected)

        self.reset_button = QPushButton("Сбросить")
        self.reset_button.setFixedWidth(90)
        self.reset_button.setToolTip("Вернуть эталонные последовательности ДНК и белка")
        self.reset_button.clicked.connect(self.on_protein_selected)

        selector_row.addWidget(self.protein_selector, stretch=1)
        selector_row.addWidget(self.reset_button)

        left_layout.addWidget(QLabel("Выберите эталонный белок или режим свободного ввода:"))
        left_layout.addLayout(selector_row)

        # Вкладки левой панели (не меняют размер 3D-вьюера при переключении)
        self.left_tabs = QTabWidget()

        # === ВКЛАДКА 1: Редакторы ДНК и Белка ===
        text_splitter = QSplitter(Qt.Orientation.Vertical)

        dna_panel = QWidget()
        dna_layout = QVBoxLayout(dna_panel)
        dna_layout.setContentsMargins(4, 6, 4, 4)

        self.dna_editor = QTextEdit()
        self.dna_editor.setPlaceholderText("Введите кодирующую ДНК (только символы A, T, G, C)...")
        self.dna_highlighter = SequenceSyntaxHighlighter(self.dna_editor.document(), VALID_DNA_CHARS)

        self.dna_run_button = QPushButton("Транслировать ДНК и смоделировать 3D")
        self.dna_run_button.clicked.connect(self.run_from_dna)

        dna_layout.addWidget(QLabel("Кодирующая цепь ДНК (низкий уровень):"))
        dna_layout.addWidget(self.dna_editor)
        dna_layout.addWidget(self.dna_run_button)

        protein_panel = QWidget()
        protein_layout = QVBoxLayout(protein_panel)
        protein_layout.setContentsMargins(4, 4, 4, 4)

        self.protein_reader = QTextEdit()
        self.protein_reader.setPlaceholderText("Аминокислотная последовательность (20 стандартных аминокислот)...")
        self.protein_highlighter = SequenceSyntaxHighlighter(self.protein_reader.document(), VALID_PROTEIN_CHARS)

        self.protein_run_button = QPushButton("Анализировать белок и смоделировать 3D")
        self.protein_run_button.clicked.connect(self.run_from_protein)

        protein_layout.addWidget(QLabel("Аминокислотная цепь белка (высокий уровень):"))
        protein_layout.addWidget(self.protein_reader)
        protein_layout.addWidget(self.protein_run_button)

        text_splitter.addWidget(dna_panel)
        text_splitter.addWidget(protein_panel)
        self.left_tabs.addTab(text_splitter, "Последовательности")

        # === ВКЛАДКА 2: Физико-химические метрики ===
        metrics_tab = QWidget()
        metrics_tab_layout = QVBoxLayout(metrics_tab)
        metrics_tab_layout.setContentsMargins(6, 10, 6, 6)

        metrics_group = QGroupBox("Расчетные параметры полипептидной цепи")
        form_layout = QFormLayout(metrics_group)
        form_layout.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        form_layout.setVerticalSpacing(10)

        self.metric_length = self._create_readonly_field()
        self.metric_mw = self._create_readonly_field()
        self.metric_pi = self._create_readonly_field()
        self.metric_instability = self._create_readonly_field()
        self.metric_gravy = self._create_readonly_field()
        self.metric_charge = self._create_readonly_field()
        self.metric_aromaticity = self._create_readonly_field()

        form_layout.addRow("Длина цепи:", self.metric_length)
        form_layout.addRow("Молекулярная масса:", self.metric_mw)
        form_layout.addRow("Изоэлектрическая точка (pI):", self.metric_pi)
        form_layout.addRow("Индекс нестабильности:", self.metric_instability)
        form_layout.addRow("Гидрофобность (Kyte-Doolittle GRAVY):", self.metric_gravy)
        form_layout.addRow("Суммарный заряд (при pH 7.4):", self.metric_charge)
        form_layout.addRow("Ароматичность (Phe+Trp+Tyr):", self.metric_aromaticity)

        metrics_tab_layout.addWidget(metrics_group)
        metrics_tab_layout.addStretch(1)  # Прижимаем карточку к верху вкладки
        self.left_tabs.addTab(metrics_tab, "Физ-хим метрики")

        # === ВКЛАДКА 3: Пакетный скрининг ===
        batch_tab = QWidget()
        batch_layout = QVBoxLayout(batch_tab)
        batch_layout.setContentsMargins(6, 10, 6, 6)

        params_group = QGroupBox("Параметры сканирования домена (1-based)")
        params_row = QHBoxLayout(params_group)

        self.batch_start_spin = QSpinBox()
        self.batch_start_spin.setMinimum(1)
        self.batch_start_spin.setMaximum(9999)
        self.batch_start_spin.setValue(1)

        self.batch_end_spin = QSpinBox()
        self.batch_end_spin.setMinimum(1)
        self.batch_end_spin.setMaximum(9999)
        self.batch_end_spin.setValue(1)

        self.batch_aa_input = QLineEdit()
        self.batch_aa_input.setMaxLength(1)
        self.batch_aa_input.setFixedWidth(42)
        self.batch_aa_input.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.batch_aa_input.setPlaceholderText("A")
        self.batch_aa_input.setText("A")
        self.batch_aa_input.setToolTip("Одна стандартная аминокислота (например: A, W, G, E)")

        params_row.addWidget(QLabel("От:"))
        params_row.addWidget(self.batch_start_spin)
        params_row.addWidget(QLabel("До:"))
        params_row.addWidget(self.batch_end_spin)
        params_row.addSpacing(10)
        params_row.addWidget(QLabel("Заменить на:"))
        params_row.addWidget(self.batch_aa_input)
        params_row.addStretch(1)

        # Кнопки запуска и экспорта (CSV + График)
        batch_actions_row = QHBoxLayout()
        self.batch_run_button = QPushButton("Запустить скрининг")
        self.batch_run_button.clicked.connect(self.run_batch_screening)

        self.batch_export_button = QPushButton("Сохранить в CSV")
        self.batch_export_button.setEnabled(False)
        self.batch_export_button.clicked.connect(self.export_batch_csv)

        self.batch_export_chart_button = QPushButton("Сохранить график")
        self.batch_export_chart_button.setEnabled(False)
        self.batch_export_chart_button.clicked.connect(self.export_batch_chart)

        batch_actions_row.addWidget(self.batch_run_button, stretch=2)
        batch_actions_row.addWidget(self.batch_export_button, stretch=1)
        batch_actions_row.addWidget(self.batch_export_chart_button, stretch=1)

        # Подвкладки: Таблица и Интерактивный график
        self.batch_view_tabs = QTabWidget()

        # Подвкладка 1: Таблица результатов
        self.batch_table = QTableWidget(0, 7)
        self.batch_table.setHorizontalHeaderLabels([
            "Мутация",
            "Масса (Да)",
            "pI",
            "Нестабильность",
            "GRAVY",
            "Заряд (pH 7.4)",
            "Ароматичность"
        ])
        self.batch_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.batch_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.batch_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.batch_table.horizontalHeader().setStretchLastSection(True)

        self.batch_view_tabs.addTab(self.batch_table, "Таблица результатов")

        # Подвкладка 2: График дельт и аномалий
        chart_container = QWidget()
        chart_layout = QVBoxLayout(chart_container)
        chart_layout.setContentsMargins(4, 6, 4, 4)

        metric_select_row = QHBoxLayout()
        metric_select_row.addWidget(QLabel("Метрика для графика:"))

        self.chart_metric_selector = QComboBox()
        for key, cfg in CHART_METRICS_CONFIG.items():
            self.chart_metric_selector.addItem(cfg["label"], userData=key)
        self.chart_metric_selector.currentIndexChanged.connect(self._refresh_batch_chart)

        metric_select_row.addWidget(self.chart_metric_selector, stretch=1)

        self.batch_chart_view = QWebEngineView()
        self.batch_chart_view.page().profile().downloadRequested.connect(self._on_chart_download_requested)
        self.batch_chart_view.setHtml(BatchChartBuilder.build_placeholder_html())

        chart_layout.addLayout(metric_select_row)
        chart_layout.addWidget(self.batch_chart_view, stretch=1)

        self.batch_view_tabs.addTab(chart_container, "График аномалий")

        batch_layout.addWidget(params_group)
        batch_layout.addLayout(batch_actions_row)
        batch_layout.addWidget(self.batch_view_tabs, stretch=1)

        self.left_tabs.addTab(batch_tab, "Пакетный скрининг")

        left_layout.addWidget(self.left_tabs)

        # --- ПРАВАЯ ЧАСТЬ (Интерактивная 3D Графика) ---
        self.graphics_panel = QWebEngineView()
        self.set_placeholder_3d("Ожидание запуска анализа и 3D-моделирования...")

        main_splitter.addWidget(left_container)
        main_splitter.addWidget(self.graphics_panel)
        main_splitter.setSizes([560, 620])

        # --- НИЖНЯЯ ЧАСТЬ (Строка логов) ---
        self.status_log = QLabel("[Система] SIGMA v1.5 готова к работе.")
        self.status_log.setStyleSheet("color: #ddd; background-color: #252525; padding: 6px; font-family: monospace;")
        self.status_log.setFixedHeight(32)

        window_layout.addWidget(main_splitter, stretch=1)
        window_layout.addWidget(self.status_log, stretch=0)

        # Загружаем первый белок при старте
        self.on_protein_selected()

    def _clear_metrics_fields(self):
        """Очищает все read-only поля метрик"""
        for field in (
            self.metric_length, self.metric_mw, self.metric_pi,
            self.metric_instability, self.metric_gravy,
            self.metric_charge, self.metric_aromaticity
        ):
            field.clear()

    def _update_metrics(self, protein_seq: str, wt_protein_seq: str | None = None):
        """Пересчитывает физико-химические метрики (и дельты при наличии эталона)"""
        try:
            res = self.metrics_calc.calculate(protein_seq)
        except Exception:
            self._clear_metrics_fields()
            return

        if res is None:
            self._clear_metrics_fields()
            return

        # Считаем дельты, только если задан эталонный белок (не режим свободного ввода)
        delta = None
        if wt_protein_seq:
            try:
                wt_res = self.metrics_calc.calculate(wt_protein_seq)
                delta = self.metrics_calc.calculate_delta(wt_res, res)
            except Exception:
                delta = None

        fmt = self.metrics_calc.format_delta

        d_len = fmt(delta.length, 0, "а.о.") if delta else ""
        d_mw = (
            f" ({delta.molecular_weight_da:+.2f} Да / {delta.molecular_weight_kda:+.2f} кДа)"
            if delta and (delta.molecular_weight_da != 0 or delta.molecular_weight_kda != 0)
            else ""
        )
        d_pi = fmt(delta.isoelectric_point, 2) if delta else ""
        d_inst = fmt(delta.instability_index, 2) if delta else ""
        d_gravy = fmt(delta.gravy, 3) if delta else ""
        d_charge = fmt(delta.charge_at_ph74, 2) if delta else ""
        d_arom = fmt(delta.aromaticity, 1, "%") if delta else ""

        stability_tag = "стабильный" if res.is_stable else "нестабильный (порог 40)"
        hydro_tag = "гидрофобный" if res.gravy > 0 else ("гидрофильный" if res.gravy < 0 else "нейтральный")

        self.metric_length.setText(f"{res.length} а.о.{d_len}")
        self.metric_mw.setText(f"{res.molecular_weight_da} Да ({res.molecular_weight_kda} кДа){d_mw}")
        self.metric_pi.setText(f"{res.isoelectric_point}{d_pi}")
        self.metric_instability.setText(f"{res.instability_index} — {stability_tag}{d_inst}")
        self.metric_gravy.setText(f"{res.gravy} — {hydro_tag}{d_gravy}")
        self.metric_charge.setText(f"{res.charge_at_ph74:+.2f}{d_charge}")
        self.metric_aromaticity.setText(f"{res.aromaticity} %{d_arom}")

    def run_batch_screening(self):
        """Запускает фоновый пакетный скрининг для выбранного эталонного белка"""
        selected_name = self.protein_selector.currentText()
        if selected_name not in PROTEIN_REGISTRY:
            QMessageBox.warning(
                self,
                "Ограничение режима",
                "Пакетный скрининг доступен только для эталонных белков из локальной БД."
            )
            return

        wt_seq = PROTEIN_REGISTRY[selected_name]["protein"]
        start_pos = self.batch_start_spin.value()
        end_pos = self.batch_end_spin.value()
        target_aa = self.batch_aa_input.text().strip().upper()
        self.batch_aa_input.setText(target_aa)

        is_valid, error_msg = BatchMutationScanner.validate_params(wt_seq, start_pos, end_pos, target_aa)
        if not is_valid:
            QMessageBox.warning(self, "Ошибка параметров скрининга", error_msg)
            return

        self.batch_run_button.setEnabled(False)
        self.batch_export_button.setEnabled(False)
        self.batch_export_chart_button.setEnabled(False)
        self.batch_table.setRowCount(0)
        self.batch_chart_view.setHtml(
            BatchChartBuilder.build_placeholder_html("Выполняется расчет и построение графика...")
        )
        self.status_log.setText(f"[Скрининг] Запуск сканирования позиций {start_pos}..{end_pos} -> {target_aa}...")

        self.batch_worker = BatchScanWorker(wt_seq, start_pos, end_pos, target_aa)
        self.batch_worker.progress_updated.connect(
            lambda cur, total: self.status_log.setText(f"[Скрининг] Обработано позиций: {cur} из {total}...")
        )
        self.batch_worker.scan_finished.connect(self._on_batch_scan_finished)
        self.batch_worker.scan_failed.connect(self._on_batch_scan_failed)
        self.batch_worker.start()

    def _on_batch_scan_finished(self, wt_metrics, results):
        """Заполняет таблицу и строит интерактивный график по результатам сканирования"""
        self.batch_wt_metrics = wt_metrics
        self.batch_results = results
        self.batch_run_button.setEnabled(True)

        # Рассчитываем пороги выбросов (±2σ) по ключевым метрикам для подсветки строк таблицы
        gravy_thresh = BatchChartBuilder.compute_sigma_threshold([r.delta.gravy for r in results])
        inst_thresh = BatchChartBuilder.compute_sigma_threshold([r.delta.instability_index for r in results])

        self.batch_table.setRowCount(len(results))
        fmt = ProteinMetricsCalculator.format_delta
        outlier_count = 0

        for row_idx, item in enumerate(results):
            m = item.metrics
            d = item.delta

            is_critical = (
                (gravy_thresh > 0 and abs(d.gravy) >= gravy_thresh)
                or (inst_thresh > 0 and abs(d.instability_index) >= inst_thresh)
            )
            item.is_outlier = is_critical
            if is_critical:
                outlier_count += 1

            stability_label = "стаб." if m.is_stable else "нестаб."
            row_values = [
                item.mutation_code,
                f"{m.molecular_weight_da}{fmt(d.molecular_weight_da, 2)}",
                f"{m.isoelectric_point}{fmt(d.isoelectric_point, 2)}",
                f"{m.instability_index} ({stability_label}){fmt(d.instability_index, 2)}",
                f"{m.gravy}{fmt(d.gravy, 3)}",
                f"{m.charge_at_ph74}{fmt(d.charge_at_ph74, 2)}",
                f"{m.aromaticity}%{fmt(d.aromaticity, 1, '%')}"
            ]

            for col_idx, val_text in enumerate(row_values):
                cell = QTableWidgetItem(val_text)
                if col_idx == 0:
                    cell.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                if is_critical:
                    cell.setBackground(QColor("#ffebee"))
                self.batch_table.setItem(row_idx, col_idx, cell)

        has_data = len(results) > 0
        self.batch_export_button.setEnabled(has_data)
        self.batch_export_chart_button.setEnabled(has_data)

        # Строим график по выбранной метрике
        self._refresh_batch_chart()

        self.status_log.setText(
            f"[Скрининг] Готово! Проанализировано мутаций: {len(results)} (выбросов >2σ: {outlier_count})."
        )

    def _on_batch_scan_failed(self, error_text: str):
        self.batch_run_button.setEnabled(True)
        self.status_log.setText(f"[Ошибка скрининга] {error_text}")
        QMessageBox.critical(self, "Ошибка скрининга", error_text)

    def export_batch_csv(self):
        """Сохраняет результаты текущего пакетного скрининга в CSV-файл"""
        if not self.batch_results or self.batch_wt_metrics is None:
            return

        selected_name = self.protein_selector.currentText()
        safe_name = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in selected_name).strip("_")
        start_pos = self.batch_start_spin.value()
        end_pos = self.batch_end_spin.value()
        target_aa = self.batch_aa_input.text().strip().upper()

        default_filename = f"SIGMA_scan_{safe_name}_{start_pos}-{end_pos}_to_{target_aa}.csv"
        filepath, _ = QFileDialog.getSaveFileName(
            self,
            "Сохранить отчет пакетного скрининга",
            default_filename,
            "CSV таблицы (*.csv);;Все файлы (*)"
        )

        if not filepath:
            return

        try:
            BatchMutationScanner.export_to_csv(
                filepath=filepath,
                protein_name=selected_name,
                wt_metrics=self.batch_wt_metrics,
                entries=self.batch_results
            )
            self.status_log.setText(f"[Экспорт] Отчет успешно сохранен: {os.path.basename(filepath)}")
        except Exception as exc:
            QMessageBox.critical(self, "Ошибка сохранения CSV", f"Не удалось записать файл:\n{exc}")

    def _refresh_batch_chart(self):
        """Перерисовывает график при смене метрики или завершении скрининга"""
        if not self.batch_results:
            self.current_chart_html = ""
            self.batch_chart_view.setHtml(BatchChartBuilder.build_placeholder_html())
            return

        selected_name = self.protein_selector.currentText()
        target_aa = self.batch_aa_input.text().strip().upper()
        metric_key = self.chart_metric_selector.currentData() or "gravy"

        self.current_chart_html = BatchChartBuilder.build_delta_chart_html(
            protein_name=selected_name,
            target_aa=target_aa,
            entries=self.batch_results,
            metric_key=metric_key,
        )

        # Грузим через локальный временный файл, чтобы обойти лимит setHtml() в 2 МБ
        temp_chart_path = os.path.join(tempfile.gettempdir(), "sigma_batch_chart.html")
        with open(temp_chart_path, "w", encoding="utf-8") as f:
            f.write(self.current_chart_html)

        self.batch_chart_view.setUrl(QUrl.fromLocalFile(temp_chart_path))

    def export_batch_chart(self):
        """Сохраняет текущий график в интерактивный HTML или изображение PNG"""
        if not self.batch_results or not self.current_chart_html:
            return

        selected_name = self.protein_selector.currentText()
        safe_name = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in selected_name).strip("_")
        metric_key = self.chart_metric_selector.currentData() or "gravy"
        target_aa = self.batch_aa_input.text().strip().upper()

        default_filename = f"SIGMA_chart_{safe_name}_{metric_key}_to_{target_aa}.png"
        filepath, selected_filter = QFileDialog.getSaveFileName(
            self,
            "Сохранить график аномалий",
            default_filename,
            "Изображение PNG (*.png);;Интерактивный график HTML (*.html)"
        )

        if not filepath:
            return

        try:
            if filepath.lower().endswith(".html") or "HTML" in selected_filter:
                if not filepath.lower().endswith(".html"):
                    filepath += ".html"
                with open(filepath, "w", encoding="utf-8") as f:
                    f.write(self.current_chart_html)
            else:
                if not filepath.lower().endswith(".png"):
                    filepath += ".png"
                # Переключаемся на вкладку графика перед снимком, чтобы виджет гарантированно был отрисован
                self.batch_view_tabs.setCurrentIndex(1)
                QApplication.processEvents()
                pixmap = self.batch_chart_view.grab()
                pixmap.save(filepath, "PNG")

            self.status_log.setText(f"[Экспорт] График успешно сохранен: {os.path.basename(filepath)}")
        except Exception as exc:
            QMessageBox.critical(self, "Ошибка сохранения графика", f"Не удалось сохранить файл:\n{exc}")

    def _on_chart_download_requested(self, download):
        """Открывает диалог сохранения файла при нажатии на иконку фотоаппарата в Plotly"""
        selected_name = self.protein_selector.currentText()
        safe_name = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in selected_name).strip("_")
        metric_key = self.chart_metric_selector.currentData() or "gravy"
        target_aa = self.batch_aa_input.text().strip().upper()

        default_filename = f"SIGMA_plot_{safe_name}_{metric_key}_to_{target_aa}.png"
        filepath, _ = QFileDialog.getSaveFileName(
            self,
            "Сохранить снимок графика (Plotly)",
            default_filename,
            "Изображение PNG (*.png);;Все файлы (*)"
        )

        if filepath:
            if not filepath.lower().endswith(".png"):
                filepath += ".png"
            download.setDownloadDirectory(os.path.dirname(filepath))
            download.setDownloadFileName(os.path.basename(filepath))
            download.accept()
            self.status_log.setText(f"[Экспорт] Снимок графика сохранен: {os.path.basename(filepath)}")
        else:
            download.cancel()

    def set_placeholder_3d(self, message: str):
        self.graphics_panel.setHtml(
            f"<body style='background-color:#262626; color:#888; display:flex; justify-content:center; "
            f"align-items:center; height:100vh; margin:0; font-family:sans-serif;'>{message}</body>"
        )

    def _get_current_references(self) -> tuple[str, str, str]:
        """Возвращает (имя_белка, эталонная_ДНК, эталонный_белок) для выбранного пункта списка"""
        selected = self.protein_selector.currentText()
        if selected in PROTEIN_REGISTRY:
            data = PROTEIN_REGISTRY[selected]
            return selected, data["dna"], data["protein"]
        return "", "", ""

    def on_protein_selected(self):
        """Подставляет эталонные ДНК и белок или очищает поля в свободном режиме"""
        selected_name = self.protein_selector.currentText()
        self.current_protein_mutations = []
        self.batch_wt_metrics = None
        self.batch_results = []
        self.batch_table.setRowCount(0)
        self.batch_export_button.setEnabled(False)

        self.dna_editor.blockSignals(True)
        self.protein_reader.blockSignals(True)

        if selected_name in PROTEIN_REGISTRY:
            data = PROTEIN_REGISTRY[selected_name]
            wt_protein = data["protein"]
            seq_len = len(wt_protein)

            self.dna_editor.setPlainText(data["dna"])
            self.protein_reader.setPlainText(wt_protein)
            clear_extra_highlights(self.dna_editor)
            clear_extra_highlights(self.protein_reader)
            self._update_metrics(wt_protein)

            # Настраиваем границы пакетного скрининга под длину эталона
            self.batch_start_spin.setMaximum(seq_len)
            self.batch_end_spin.setMaximum(seq_len)
            self.batch_start_spin.setValue(1)
            self.batch_end_spin.setValue(seq_len)
            self.batch_run_button.setEnabled(True)
            self.batch_run_button.setToolTip("Запустить сканирование точечных мутаций по выбранному диапазону")

            self.status_log.setText(f"[Система] Загружен эталон: {selected_name}")
        else:
            self.dna_editor.clear()
            self.protein_reader.clear()
            self._clear_metrics_fields()

            self.batch_run_button.setEnabled(False)
            self.batch_run_button.setToolTip("Пакетный скрининг доступен только для эталонных белков из базы данных")

            self.status_log.setText("[Система] Режим свободного ввода. Вставьте ДНК или белок для поиска в базе.")

        self.dna_editor.blockSignals(False)
        self.protein_reader.blockSignals(False)

    def run_from_dna(self):
        """Обработка нажатия кнопки под окном ДНК"""
        base_name, ref_dna, ref_protein = self._get_current_references()
        raw_dna = self.dna_editor.toPlainText()

        result = self.analyzer.analyze_from_dna(raw_dna, ref_dna, ref_protein)

        if not result.is_valid:
            self._clear_metrics_fields()
            self.status_log.setText(f"[Ошибка валидации] {result.error_message}")
            return

        # Обновляем нижнее поле с белком и подсвечиваем точечные мутации в обоих полях
        self.protein_reader.blockSignals(True)
        self.protein_reader.setPlainText(result.protein_seq)
        self.protein_reader.blockSignals(False)

        highlight_mutations(self.dna_editor, result.dna_mutations, is_protein=False)
        highlight_mutations(self.protein_reader, result.protein_mutations, is_protein=True)

        # Обновляем физико-химические метрики для полученной цепи белка (с дельтой от ref_protein)
        self._update_metrics(result.protein_seq, ref_protein)

        self.current_protein_mutations = result.protein_mutations
        self.status_log.setText(f"[Анализатор ДНК] {result.summary_log}")

        # Проверяем, разрешено ли строить 3D-модель
        if not result.can_render_3d:
            self.graphics_panel.setHtml(self.viewer_3d.build_blocked_html(result.render_block_reason))
            return

        self._start_pdb_search(result.protein_seq, base_name)

    def run_from_protein(self):
        """Обработка нажатия кнопки под окном Белка"""
        base_name, _, ref_protein = self._get_current_references()
        raw_protein = self.protein_reader.toPlainText()

        result = self.analyzer.analyze_from_protein(raw_protein, ref_protein)

        if not result.is_valid:
            self._clear_metrics_fields()
            self.status_log.setText(f"[Ошибка валидации] {result.error_message}")
            return

        # При прямой правке белка сбрасываем подсветку ДНК (так как генетический код вырожден)
        clear_extra_highlights(self.dna_editor)
        highlight_mutations(self.protein_reader, result.protein_mutations, is_protein=True)

        # Обновляем физико-химические метрики (с дельтой от ref_protein)
        self._update_metrics(result.protein_seq, ref_protein)

        self.current_protein_mutations = result.protein_mutations
        self.status_log.setText(f"[Анализатор белка] {result.summary_log}")

        if not result.can_render_3d:
            self.graphics_panel.setHtml(self.viewer_3d.build_blocked_html(result.render_block_reason))
            return

        self._start_pdb_search(result.protein_seq, base_name)

    def _start_pdb_search(self, protein_seq: str, base_name: str):
        """Запускает фоновый поиск файла структуры в отдельном потоке"""
        self.thread = QThread()
        self.finder = LocalPDBFinder(protein_seq, get_resource_path, base_name)
        self.finder.moveToThread(self.thread)

        self.thread.started.connect(self.finder.run)
        self.finder.finished.connect(self.on_search_success)
        self.finder.error.connect(self.on_search_error)
        self.finder.finished.connect(self.thread.quit)
        self.finder.error.connect(self.thread.quit)
        self.finder.finished.connect(self.finder.deleteLater)
        self.finder.error.connect(self.finder.deleteLater)
        self.thread.finished.connect(self.thread.deleteLater)
        self.thread.start()

    def on_search_success(self, file_path: str):
        try:
            html_content = self.viewer_3d.build_protein_html(file_path, self.current_protein_mutations)
            self.graphics_panel.setHtml(html_content)
        except Exception as e:
            self.status_log.setText(f"[Ошибка 3D-рендера] Не удалось построить модель: {str(e)}")

    def on_search_error(self, error_message: str):
        self.status_log.setText(f"[База структур] {error_message}")
        self.set_placeholder_3d(error_message)


if __name__ == "__main__":
    sys.argv.append("--ignore-gpu-blocklist")
    sys.argv.append("--enable-webgl")
    sys.argv.append("--use-gl=desktop")
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())
