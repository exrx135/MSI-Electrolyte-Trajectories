"""Apply the study's frozen G3 scoring rule to first-day window summaries."""

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Mapping

import numpy as np

from texts import ENGLISH_INDICATORS, TEXT


@dataclass(frozen=True)
class Indicator:
    name: str
    label: str
    token: str
    windows: int
    hours: int
    minimum: int
    default: float
    slider_minimum: float
    slider_maximum: float
    step: float

    @property
    def columns(self):
        return tuple(f'{self.name}_{self.token}{i + 1}' for i in range(self.windows))

    def window(self, index):
        return f'{index * self.hours}–{(index + 1) * self.hours} h'


INDICATORS = (
    Indicator('msi', '改良休克指数 MSI', 'm', 12, 2, 9, 1.20, 0.05, 8.00, 0.01),
    Indicator('sodium', '钠 Na', 't', 4, 6, 2, 140.0, 80.0, 200.0, 0.1),
    Indicator('potassium', '钾 K', 't', 4, 6, 2, 4.0, 0.5, 12.0, 0.1),
    Indicator('chloride', '氯 Cl', 't', 4, 6, 2, 104.0, 50.0, 180.0, 0.1),
    Indicator('bicarbonate', '碳酸氢盐 HCO₃⁻', 't', 4, 6, 2, 24.0, 2.0, 60.0, 0.1),
)
COLUMNS = tuple(column for field in INDICATORS for column in field.columns)
ELECTROLYTE_SLOTS = (1, 4, 7, 10)
CLASSES = ('C1', 'C2', 'C3')
MINIMUM_COUNTS = np.array([field.minimum for field in INDICATORS])
FEATURE_WIDTHS = np.array([field.windows for field in INDICATORS])
FEATURE_STARTS = np.r_[0, FEATURE_WIDTHS.cumsum()[:-1]]
BIT_WEIGHTS = 2 ** np.arange(len(INDICATORS))
MODEL_FILE = Path(__file__).with_name('frozen_parameters.json')


def indicator_label(field: Indicator, language: str) -> str:
    return field.label if language == 'zh' else ENGLISH_INDICATORS[field.name]


def parse_observations(values: Mapping, language: str = 'zh') -> np.ndarray:
    """Retain blank slots and reject nonnumeric or nonpositive observations."""
    words = TEXT[language]
    row = np.full(len(COLUMNS), np.nan)
    for i, column in enumerate(COLUMNS):
        value = values.get(column)
        if value is None:
            continue
        if isinstance(value, str):
            value = value.strip()
            if value.casefold() in {'', 'na', 'n/a', 'nan', 'null'}:
                continue
        if isinstance(value, (bool, np.bool_)):
            raise ValueError(words['need_positive'].format(column=column))
        try:
            number = float(value)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(words['need_positive'].format(column=column)) from exc
        if np.isnan(number):
            continue
        if not np.isfinite(number) or number <= 0:
            raise ValueError(words['need_finite'].format(column=column))
        row[i] = number
    return row


def observation_counts(values: np.ndarray) -> np.ndarray:
    return np.add.reduceat(np.isfinite(values).astype(int), FEATURE_STARTS, axis=-1)


def missing_requirements(counts: np.ndarray, language: str = 'zh') -> str:
    words = TEXT[language]
    return words['list_separator'].join(
        words['missing_windows'].format(label=indicator_label(field, language), count=field.minimum - count)
        for field, count in zip(INDICATORS, counts, strict=True)
        if count < field.minimum
    )


def wide_to_panel(values: np.ndarray) -> np.ndarray:
    panel = np.full((len(values), 12, 5), np.nan)
    panel[:, :, 0] = values[:, :12]
    for marker, start in enumerate(FEATURE_STARTS[1:], 1):
        panel[:, ELECTROLYTE_SLOTS, marker] = values[:, start:start + 4]
    return panel


class FrozenClassifier:
    def __init__(self, path: Path = MODEL_FILE):
        with path.open(encoding='utf-8') as file:
            data = json.load(file)
        if (data['schema'] != 'msi-electrolyte-frozen-v1' or
                data['model'] != 'V318_recovered_V295_G3_S01' or
                data['features'] != [field.name for field in INDICATORS]):
            raise ValueError('冻结模型版本或指标顺序不匹配。')
        self.center = np.asarray(data['center'], dtype=float)
        self.scale = np.asarray(data['scale'], dtype=float)
        priors = np.asarray(data['prior'], dtype=float)
        design = np.asarray(data['design'], dtype=float)
        completion_beta = np.asarray(data['completion_beta'], dtype=float)
        completion_sigma = np.asarray(data['completion_sigma'], dtype=float)
        score_beta = np.asarray(data['score_beta'], dtype=float)
        score_sigma = np.asarray(data['score_sigma'], dtype=float)
        arrays = (self.center, self.scale, priors, design, completion_beta,
                  completion_sigma, score_beta, score_sigma)
        shapes = ((5,), (5,), (3,), (12, 3), (3, 3, 5), (3, 5, 5), (3, 3, 5), (3, 5, 5))
        if (any(a.shape != shape or not np.isfinite(a).all()
                for a, shape in zip(arrays, shapes, strict=True)) or
                np.any(self.scale <= 0) or np.any(priors <= 0) or
                not np.isclose(priors.sum(), 1.0)):
            raise ValueError('冻结模型参数不完整。')
        self.completion_means = design @ completion_beta
        self.score_means = design @ score_beta
        self.inverse_covariance = np.linalg.inv(score_sigma)
        signs, log_determinants = np.linalg.slogdet(score_sigma)
        if np.any(signs <= 0):
            raise ValueError('冻结模型协方差无效。')
        self.log_normalizers = -0.5 * (5 * np.log(2 * np.pi) + log_determinants)
        self.log_priors = np.log(priors)

        # The five-bit mask identifies the measurements present at a given time.
        self.conditioning = []
        for mask in range(1, 31):
            present = np.flatnonzero(mask & BIT_WEIGHTS)
            absent = np.flatnonzero(~(mask & BIT_WEIGHTS).astype(bool))
            weights = np.linalg.solve(
                completion_sigma[:, present[:, None], present],
                completion_sigma[:, present[:, None], absent],
            )
            self.conditioning.append((mask, present, absent, weights))

    def probabilities(self, values: np.ndarray) -> np.ndarray:
        values = np.asarray(values, dtype=float)
        if values.ndim != 2 or values.shape[1] != len(COLUMNS):
            raise ValueError('每行应包含 28 个时间窗字段。')
        if np.any(np.isinf(values) | (values <= 0)):
            raise ValueError('已填写的窗口值必须为有限的正数。')
        if np.any(observation_counts(values) < MINIMUM_COUNTS):
            raise ValueError('有效窗口数未达到研究要求。')
        if not len(values):
            return np.empty((0, len(CLASSES)))

        standardized = (wide_to_panel(values) - self.center) / self.scale
        flat = standardized.reshape(-1, 5)
        observed = np.isfinite(flat)
        masks = observed.astype(int) @ BIT_WEIGHTS
        window_rows = np.tile(np.arange(12), len(values))
        log_scores = np.empty((len(values), 3))
        for k in range(3):
            means = self.completion_means[k, window_rows]
            completed = np.where(observed, flat, means)
            for mask, present, absent, weights in self.conditioning:
                indices = np.flatnonzero(masks == mask)
                if not len(indices):
                    continue
                original = np.ix_(indices, present)
                target = np.ix_(indices, absent)
                completed[target] += (flat[original] - means[original]) @ weights[k]

            with np.errstate(over='ignore', invalid='ignore'):
                diff = completed - self.score_means[k, window_rows]
                quadratic = np.sum((diff @ self.inverse_covariance[k]) * diff, axis=1)
                densities = self.log_normalizers[k] - 0.5 * quadratic
                scores = densities.reshape(-1, 12).sum(axis=1) + self.log_priors[k]
            scores = np.where(np.isnan(scores), -745.1, scores)
            log_scores[:, k] = np.clip(scores, -745.1, 709.782)

        exp_scores = np.exp(log_scores - log_scores.max(axis=1, keepdims=True))
        return exp_scores / exp_scores.sum(axis=1, keepdims=True)

    def synthetic_example(self, trajectory_class: str = 'C2'):
        # Use a fitted class mean rather than any observed patient record.
        means = self.score_means[CLASSES.index(trajectory_class)] * self.scale + self.center
        values = np.r_[means[:, 0], means[list(ELECTROLYTE_SLOTS), 1:].T.ravel()]
        return {key: round(float(value), 3) for key, value in zip(COLUMNS, values, strict=True)}
