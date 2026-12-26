"""Модуль автоматического пакетного скрининга точечных мутаций (SIGMA v1.4)"""

import csv
from dataclasses import dataclass
from PyQt6.QtCore import QThread, pyqtSignal

from protein_metrics import ProteinMetricsCalculator, ProteinMetricsResult, ProteinMetricsDelta
from seq_analyzer import VALID_PROTEIN_CHARS


@dataclass
class BatchMutationEntry:
    """Результат расчета одной точечной мутации в пакетном режиме"""
    position: int               # 1-based позиция
    wild_type_aa: str           # Исходная аминокислота
    mutant_aa: str              # Целевая аминокислота
    mutation_code: str          # Обозначение, например 'A15W'
    mutant_sequence: str        # Полная мутантная последовательность
    metrics: ProteinMetricsResult
    delta: ProteinMetricsDelta
    is_outlier: bool = False    # Флаг статистического выброса (задел под фенотипический ИИ в v1.6)


class BatchMutationScanner:
    """Движок направленного сканирования по диапазону позиций полипептидной цепи"""

    @staticmethod
    def validate_params(wt_seq: str, start_pos: int, end_pos: int, target_aa: str) -> tuple[bool, str]:
        """Проверяет корректность входных параметров перед запуском сканирования"""
        clean_seq = "".join(wt_seq.split()).upper().rstrip("*")
        if not clean_seq:
            return False, "Эталонная последовательность пуста."

        clean_aa = target_aa.strip().upper()
        if len(clean_aa) != 1 or clean_aa not in VALID_PROTEIN_CHARS or clean_aa == "*":
            return False, "Укажите ровно одну стандартную аминокислоту (например, A, W, G, K)."

        seq_len = len(clean_seq)
        if start_pos < 1 or end_pos < 1 or start_pos > seq_len or end_pos > seq_len:
            return False, f"Диапазон позиций должен быть в пределах от 1 до {seq_len}."

        if start_pos > end_pos:
            return False, "Начальная позиция ('От') не может быть больше конечной ('До')."

        return True, ""

    @staticmethod
    def scan(
        wt_seq: str,
        start_pos: int,
        end_pos: int,
        target_aa: str,
        progress_callback=None
    ) -> tuple[ProteinMetricsResult, list[BatchMutationEntry]]:
        """
        Выполняет поочередную замену остатков на target_aa в диапазоне [start_pos, end_pos] (1-based).
        Позиции, где уже стоит target_aa, пропускаются.
        """
        clean_seq = "".join(wt_seq.split()).upper().rstrip("*")
        clean_aa = target_aa.strip().upper()

        wt_metrics = ProteinMetricsCalculator.calculate(clean_seq)
        if wt_metrics is None:
            raise ValueError("Не удалось рассчитать базовые метрики эталонного белка.")

        results: list[BatchMutationEntry] = []
        total_steps = end_pos - start_pos + 1

        for step_idx, pos in enumerate(range(start_pos, end_pos + 1), start=1):
            zero_idx = pos - 1
            wt_aa = clean_seq[zero_idx]

            # Если целевая аминокислота уже стоит на этой позиции — пропускаем
            if wt_aa == clean_aa:
                if progress_callback:
                    progress_callback(step_idx, total_steps)
                continue

            mut_seq = f"{clean_seq[:zero_idx]}{clean_aa}{clean_seq[zero_idx + 1:]}"
            mut_metrics = ProteinMetricsCalculator.calculate(mut_seq)
            delta = ProteinMetricsCalculator.calculate_delta(wt_metrics, mut_metrics)

            if mut_metrics is not None and delta is not None:
                results.append(
                    BatchMutationEntry(
                        position=pos,
                        wild_type_aa=wt_aa,
                        mutant_aa=clean_aa,
                        mutation_code=f"{wt_aa}{pos}{clean_aa}",
                        mutant_sequence=mut_seq,
                        metrics=mut_metrics,
                        delta=delta
                    )
                )

            if progress_callback:
                progress_callback(step_idx, total_steps)

        return wt_metrics, results

    @staticmethod
    def export_to_csv(
            filepath: str,
            protein_name: str,
            wt_metrics: ProteinMetricsResult,
            entries: list[BatchMutationEntry]
    ) -> None:
        """Сохраняет результаты скрининга в CSV (формат под русскую локаль Excel)"""

        def _fmt_num(val: float | int) -> str:
            if isinstance(val, float):
                return str(val).replace(".", ",")
            return str(val)

        headers = [
            "Белок",
            "Позиция",
            "Мутация",
            "Исходная АК",
            "Новая АК",
            "Масса (Да)",
            "Δ Массы (Да)",
            "Масса (кДа)",
            "Δ Массы (кДа)",
            "pI",
            "Δ pI",
            "Индекс нестабильности",
            "Δ Нестабильности",
            "Стабильность",
            "GRAVY",
            "Δ GRAVY",
            "Заряд (pH 7.4)",
            "Δ Заряда (pH 7.4)",
            "Ароматичность (%)",
            "Δ Ароматичности (%)"
        ]

        with open(filepath, mode="w", newline="", encoding="utf-8-sig") as f:
            writer = csv.writer(f, delimiter=";")
            writer.writerow(headers)

            # Первой строкой записываем эталон (Wild-Type)
            writer.writerow([
                protein_name,
                0,
                "WT (Эталон)",
                "-",
                "-",
                _fmt_num(wt_metrics.molecular_weight_da),
                _fmt_num(0.0),
                _fmt_num(wt_metrics.molecular_weight_kda),
                _fmt_num(0.0),
                _fmt_num(wt_metrics.isoelectric_point),
                _fmt_num(0.0),
                _fmt_num(wt_metrics.instability_index),
                _fmt_num(0.0),
                "стабильный" if wt_metrics.is_stable else "нестабильный",
                _fmt_num(wt_metrics.gravy),
                _fmt_num(0.0),
                _fmt_num(wt_metrics.charge_at_ph74),
                _fmt_num(0.0),
                _fmt_num(wt_metrics.aromaticity),
                _fmt_num(0.0)
            ])

            for item in entries:
                m = item.metrics
                d = item.delta
                writer.writerow([
                    protein_name,
                    item.position,
                    item.mutation_code,
                    item.wild_type_aa,
                    item.mutant_aa,
                    _fmt_num(m.molecular_weight_da),
                    _fmt_num(d.molecular_weight_da),
                    _fmt_num(m.molecular_weight_kda),
                    _fmt_num(d.molecular_weight_kda),
                    _fmt_num(m.isoelectric_point),
                    _fmt_num(d.isoelectric_point),
                    _fmt_num(m.instability_index),
                    _fmt_num(d.instability_index),
                    "стабильный" if m.is_stable else "нестабильный",
                    _fmt_num(m.gravy),
                    _fmt_num(d.gravy),
                    _fmt_num(m.charge_at_ph74),
                    _fmt_num(d.charge_at_ph74),
                    _fmt_num(m.aromaticity),
                    _fmt_num(d.aromaticity)
                ])


class BatchScanWorker(QThread):
    """Фоновый поток выполнения пакетного скрининга без блокировки UI"""
    progress_updated = pyqtSignal(int, int)
    scan_finished = pyqtSignal(object, list)   # (wt_metrics, list[BatchMutationEntry])
    scan_failed = pyqtSignal(str)

    def __init__(self, wt_seq: str, start_pos: int, end_pos: int, target_aa: str):
        super().__init__()
        self.wt_seq = wt_seq
        self.start_pos = start_pos
        self.end_pos = end_pos
        self.target_aa = target_aa

    def run(self):
        try:
            wt_metrics, results = BatchMutationScanner.scan(
                wt_seq=self.wt_seq,
                start_pos=self.start_pos,
                end_pos=self.end_pos,
                target_aa=self.target_aa,
                progress_callback=self.progress_updated.emit
            )
            self.scan_finished.emit(wt_metrics, results)
        except Exception as exc:
            self.scan_failed.emit(str(exc))
