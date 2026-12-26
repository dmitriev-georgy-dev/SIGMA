"""Модуль интерактивной визуализации дельт пакетного скрининга (SIGMA v1.5)"""

import statistics
import plotly.graph_objects as go
import plotly.io as pio

from batch_scanner import BatchMutationEntry

# Конфигурация доступных метрик для построения графиков
CHART_METRICS_CONFIG = {
    "gravy": {
        "label": "Δ GRAVY (Гидрофобность)",
        "y_title": "Δ GRAVY",
        "attr": "gravy",
        "precision": 3,
        "unit": "",
    },
    "instability": {
        "label": "Δ Индекс нестабильности",
        "y_title": "Δ Индекса нестабильности",
        "attr": "instability_index",
        "precision": 2,
        "unit": "",
    },
    "pi": {
        "label": "Δ Изоэлектрическая точка (pI)",
        "y_title": "Δ pI",
        "attr": "isoelectric_point",
        "precision": 2,
        "unit": "",
    },
    "charge": {
        "label": "Δ Заряд при pH 7.4",
        "y_title": "Δ Заряда",
        "attr": "charge_at_ph74",
        "precision": 2,
        "unit": "",
    },
    "mw": {
        "label": "Δ Молекулярная масса (Да)",
        "y_title": "Δ Массы (Да)",
        "attr": "molecular_weight_da",
        "precision": 2,
        "unit": " Да",
    },
    "aromaticity": {
        "label": "Δ Ароматичность (%)",
        "y_title": "Δ Ароматичности (%)",
        "attr": "aromaticity",
        "precision": 1,
        "unit": "%",
    },
}


class BatchChartBuilder:
    """Генератор интерактивных графиков Plotly с автоматическим выделением выбросов (±2σ)"""

    @staticmethod
    def build_placeholder_html(message: str = "Запустите пакетный скрининг для построения графика") -> str:
        return f"""
        <!DOCTYPE html>
        <html>
        <head><meta charset="utf-8"></head>
        <body style="margin:0; background:#fafafa; color:#666; font-family:sans-serif;
                     display:flex; align-items:center; justify-content:center; height:100vh;">
            <div style="text-align:center; padding:20px;">
                <p style="font-size:14px;">{message}</p>
            </div>
        </body>
        </html>
        """

    @staticmethod
    def compute_sigma_threshold(values: list[float], sigma_multiplier: float = 2.0) -> float:
        """Вычисляет порог статистического выброса (±2σ) относительно нуля (дикого типа)"""
        if len(values) < 2:
            return 0.0
        stdev = statistics.pstdev(values)
        return stdev * sigma_multiplier

    @classmethod
    def build_delta_chart_html(
        cls,
        protein_name: str,
        target_aa: str,
        entries: list[BatchMutationEntry],
        metric_key: str = "gravy",
    ) -> str:
        """Строит интерактивный HTML-график отклонений от дикого типа (WT = 0)"""
        if not entries:
            return cls.build_placeholder_html("Нет данных для отображения графика.")

        cfg = CHART_METRICS_CONFIG.get(metric_key, CHART_METRICS_CONFIG["gravy"])
        attr_name = cfg["attr"]
        precision = cfg["precision"]
        unit = cfg["unit"]

        positions = [item.position for item in entries]
        deltas = [getattr(item.delta, attr_name) for item in entries]
        codes = [item.mutation_code for item in entries]

        threshold = cls.compute_sigma_threshold(deltas, sigma_multiplier=2.0)

        # Разделяем точки на обычные и статистические выбросы (|Δ| >= 2σ)
        normal_x, normal_y, normal_text = [], [], []
        outlier_x, outlier_y, outlier_text = [], [], []

        for pos, val, code in zip(positions, deltas, codes):
            hover_info = (
                f"<b>Мутация: {code}</b><br>"
                f"Позиция: {pos}<br>"
                f"{cfg['y_title']}: {val:+.{precision}f}{unit}"
            )
            if threshold > 0 and abs(val) >= threshold:
                outlier_x.append(pos)
                outlier_y.append(val)
                outlier_text.append(
                    hover_info + "<br><span style='color:#d32f2f'><b>⚠ Статистический выброс (>2σ)</b></span>"
                )
            else:
                normal_x.append(pos)
                normal_y.append(val)
                normal_text.append(hover_info)

        fig = go.Figure()

        # 1. Зона в пределах ±2σ (полупрозрачная заливка и тонкие границы)
        if threshold > 0:
            fig.add_hrect(
                y0=-threshold,
                y1=threshold,
                fillcolor="rgba(46, 125, 50, 0.06)",
                line_width=1,
                line_dash="dot",
                line_color="rgba(46, 125, 50, 0.45)",
                annotation_text=f"Порог ±2σ (±{threshold:.{precision}f})",
                annotation_position="top right",
                annotation_font=dict(size=10, color="#2e7d32"),
            )

        # 2. Тонкая соединительная линия профиля
        fig.add_trace(
            go.Scatter(
                x=positions,
                y=deltas,
                mode="lines",
                line=dict(color="rgba(33, 150, 243, 0.30)", width=1.2),
                hoverinfo="skip",
                showlegend=False,
            )
        )

        # 3. Обычные мутации
        fig.add_trace(
            go.Scatter(
                x=normal_x,
                y=normal_y,
                mode="markers",
                name="Стандартные замены",
                marker=dict(color="#1976d2", size=6, opacity=0.75),
                text=normal_text,
                hovertemplate="%{text}<extra></extra>",
            )
        )

        # 4. Статистические выбросы (>2σ) без нагромождения статичного текста
        if outlier_x:
            fig.add_trace(
                go.Scatter(
                    x=outlier_x,
                    y=outlier_y,
                    mode="markers",
                    name="Выбросы (>2σ)",
                    marker=dict(
                        color="#d32f2f",
                        size=9,
                        symbol="diamond",
                        line=dict(width=1, color="#ffffff"),
                    ),
                    text=outlier_text,
                    hovertemplate="%{text}<extra></extra>",
                )
            )

        # 5. Эталонная линия дикого типа (WT = 0)
        fig.add_hline(
            y=0,
            line_dash="dash",
            line_color="#212121",
            line_width=1.5,
            annotation_text="Эталон (WT = 0)",
            annotation_position="bottom right",
            annotation_font=dict(size=10, color="#212121"),
        )

        short_protein = protein_name.split("(")[0].strip()
        fig.update_layout(
            title=dict(
                text=f"<b>{cfg['label']}</b><br><span style='font-size:11px; color:#555;'>{short_protein} → {target_aa}</span>",
                font=dict(size=13),
                x=0.01,
                y=0.96,
                xanchor="left",
                yanchor="top",
            ),
            xaxis_title="Позиция аминокислоты (1-based)",
            yaxis_title=cfg["y_title"],
            template="plotly_white",
            margin=dict(l=55, r=20, t=82, b=45),
            legend=dict(
                orientation="h",
                yanchor="bottom",
                y=1.01,
                xanchor="left",
                x=0.0,
                font=dict(size=11),
            ),
            hovermode="closest",
        )

        return pio.to_html(fig, full_html=True, include_plotlyjs=True)
