"""Модуль расчета физико-химических метрик белков (SIGMA v1.3)"""

from dataclasses import dataclass
from Bio.SeqUtils.ProtParam import ProteinAnalysis


@dataclass
class ProteinMetricsResult:
    length: int
    molecular_weight_da: float
    molecular_weight_kda: float
    isoelectric_point: float
    instability_index: float
    is_stable: bool
    gravy: float
    charge_at_ph74: float
    aromaticity: float


@dataclass
class ProteinMetricsDelta:
    length: int
    molecular_weight_da: float
    molecular_weight_kda: float
    isoelectric_point: float
    instability_index: float
    gravy: float
    charge_at_ph74: float
    aromaticity: float


class ProteinMetricsCalculator:
    """Вычисляет физико-химические характеристики аминокислотной цепи и их дельты"""

    @staticmethod
    def calculate(protein_seq: str) -> ProteinMetricsResult | None:
        # Очищаем последовательность от пробелов, переносов и стоп-символов '*'
        clean_seq = "".join(protein_seq.split()).upper().rstrip("*")
        if not clean_seq:
            return None

        # ProteinAnalysis поддерживает только 20 стандартных аминокислот
        analysed_seq = ProteinAnalysis(clean_seq)

        mw_da = analysed_seq.molecular_weight()
        pi = analysed_seq.isoelectric_point()
        instability = analysed_seq.instability_index()
        gravy = analysed_seq.gravy()
        charge_74 = analysed_seq.charge_at_pH(7.4)
        aromaticity = analysed_seq.aromaticity()

        return ProteinMetricsResult(
            length=len(clean_seq),
            molecular_weight_da=round(mw_da, 2),
            molecular_weight_kda=round(mw_da / 1000.0, 2),
            isoelectric_point=round(pi, 2),
            instability_index=round(instability, 2),
            is_stable=(instability < 40.0),
            gravy=round(gravy, 3),
            charge_at_ph74=round(charge_74, 2),
            aromaticity=round(aromaticity * 100, 1)  # в процентах
        )

    @staticmethod
    def calculate_delta(
        wt: ProteinMetricsResult | None,
        mut: ProteinMetricsResult | None
    ) -> ProteinMetricsDelta | None:
        """Вычисляет разницу (Mutant - Wild-Type) между двумя наборами метрик"""
        if wt is None or mut is None:
            return None

        return ProteinMetricsDelta(
            length=mut.length - wt.length,
            molecular_weight_da=round(mut.molecular_weight_da - wt.molecular_weight_da, 2),
            molecular_weight_kda=round(mut.molecular_weight_kda - wt.molecular_weight_kda, 2),
            isoelectric_point=round(mut.isoelectric_point - wt.isoelectric_point, 2),
            instability_index=round(mut.instability_index - wt.instability_index, 2),
            gravy=round(mut.gravy - wt.gravy, 3),
            charge_at_ph74=round(mut.charge_at_ph74 - wt.charge_at_ph74, 2),
            aromaticity=round(mut.aromaticity - wt.aromaticity, 1)
        )

    @staticmethod
    def format_delta(value: int | float, precision: int = 2, suffix: str = "") -> str:
        """Форматирует ненулевую дельту для вывода в скобках, например: ' (+1.25)'"""
        if value == 0:
            return ""
        fmt = f"{{:+.{precision}f}}" if isinstance(value, float) else "{:+d}"
        unit = f" {suffix}" if suffix else ""
        return f" ({fmt.format(value)}{unit})"
