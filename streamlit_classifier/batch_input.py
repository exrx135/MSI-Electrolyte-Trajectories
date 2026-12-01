"""Read de-identified window summaries and retain row-level validation outcomes."""

from io import BytesIO, StringIO
from pathlib import Path
from zipfile import BadZipFile

import numpy as np
from openpyxl.utils.exceptions import InvalidFileException
import pandas as pd

from classifier import CLASSES, COLUMNS, FrozenClassifier, missing_requirements, observation_counts, parse_observations
from texts import TEXT


MAX_UPLOAD_BYTES = 10 * 1024 * 1024
MAX_ROWS = 5000
INPUT_KEYS = {'case_id', *COLUMNS}
RESULT_COLUMNS = ('source_row', 'case_id', 'status', 'most_likely_class', 'p_c1', 'p_c2', 'p_c3', 'details')


def template_csv() -> bytes:
    return ('case_id,' + ','.join(COLUMNS) + '\n').encode('utf-8-sig')


def read_upload(filename: str, data: bytes, language: str = 'zh') -> pd.DataFrame:
    words = TEXT[language]
    if not data or len(data) > MAX_UPLOAD_BYTES:
        raise ValueError(words['file_size'])
    extension = Path(filename).suffix.casefold()
    options = {'header': None, 'dtype': object, 'keep_default_na': False, 'nrows': MAX_ROWS + 2}
    try:
        if extension == '.csv':
            try:
                text = data.decode('utf-8-sig')
            except UnicodeDecodeError:
                text = data.decode('gb18030')
            raw = pd.read_csv(StringIO(text), skip_blank_lines=False, **options)
        elif extension == '.xlsx':
            raw = pd.read_excel(BytesIO(data), engine='openpyxl', sheet_name=0, **options)
        else:
            raise ValueError(words['file_type'])
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeError, InvalidFileException,
            BadZipFile, KeyError, OSError) as exc:
        raise ValueError(words['file_unreadable']) from exc

    if raw.empty:
        raise ValueError(words['file_empty'])
    if len(raw) > MAX_ROWS + 1:
        raise ValueError(words['file_rows'].format(maximum=MAX_ROWS))
    headers = [str(value).strip().lstrip('\ufeff').casefold() for value in raw.iloc[0]]
    recognized = [key for key in headers if key in INPUT_KEYS]
    duplicates = sorted({key for key in recognized if recognized.count(key) > 1})
    if duplicates:
        raise ValueError(words['file_duplicates'].format(names=', '.join(duplicates)))
    if not (set(recognized) & set(COLUMNS)):
        raise ValueError(words['file_headers'])
    frame = raw.iloc[1:].copy()
    frame.columns = headers
    frame.index = pd.RangeIndex(start=2, stop=len(raw) + 1, name='source_row')
    frame = frame.loc[:, recognized]
    nonempty = frame.apply(lambda col: col.map(lambda value: pd.notna(value) and str(value).strip() != ''))
    frame = frame.loc[nonempty.any(axis=1)]
    if frame.empty:
        raise ValueError(words['file_no_values'])
    return frame


def score_upload(frame: pd.DataFrame, classifier: FrozenClassifier, language: str = 'zh') -> pd.DataFrame:
    words = TEXT[language]
    results = []
    eligible_indices = []
    eligible = []
    for row_number, record in zip(frame.index, frame.to_dict(orient='records'), strict=True):
        case_id = record.get('case_id', '')
        result = {
            'source_row': int(row_number),
            'case_id': '' if pd.isna(case_id) else str(case_id).strip(),
            'status': '', 'most_likely_class': '',
            'p_c1': np.nan, 'p_c2': np.nan, 'p_c3': np.nan, 'details': '',
        }
        try:
            values = parse_observations(record, language)
            deficient = missing_requirements(observation_counts(values), language)
            if deficient:
                result.update(status=words['incomplete'], details=deficient)
            else:
                result['status'] = words['scored']
                eligible_indices.append(len(results))
                eligible.append(values)
        except ValueError as exc:
            result.update(status=words['invalid'], details=str(exc))
        results.append(result)

    if eligible:
        probabilities = classifier.probabilities(np.vstack(eligible))
        for index, (p1, p2, p3) in zip(eligible_indices, probabilities, strict=True):
            most_likely = CLASSES[int(np.argmax([p1, p2, p3]))]
            results[index].update(most_likely_class=most_likely, p_c1=p1, p_c2=p2, p_c3=p3)
    return pd.DataFrame.from_records(results, columns=RESULT_COLUMNS)


def result_csv(frame: pd.DataFrame) -> bytes:
    result = frame.copy()
    result['case_id'] = result['case_id'].map(
        lambda value: "'" + value if value.startswith(('=', '+', '-', '@')) else value
    )
    return result.to_csv(index=False, float_format='%.10f').encode('utf-8-sig')
