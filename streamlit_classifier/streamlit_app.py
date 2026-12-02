from pathlib import Path
import sys

# Community Cloud starts the script from the repository root.
APP_DIR = str(Path(__file__).resolve().parent)
if APP_DIR not in sys.path:
    sys.path.insert(0, APP_DIR)

import numpy as np
import streamlit as st

from batch_input import read_upload, result_csv, score_upload, template_csv
from classifier import (
    CLASSES, INDICATORS, FrozenClassifier, indicator_label,
    missing_requirements, observation_counts, parse_observations,
)
from texts import TEXT


st.set_page_config(page_title='24-hour sepsis trajectory classifier', layout='wide')
st.markdown(
    '''<style>
    .block-container {max-width: 76rem; padding-top: 2.2rem; padding-bottom: 2.5rem;}
    .st-key-classifier_header [data-testid="stHorizontalBlock"] {
        display: grid;
        grid-template-columns: minmax(0, 1fr) clamp(7rem, 17vw, 10rem);
        gap: 1rem;
        align-items: start;
    }
    .st-key-classifier_header [data-testid="stColumn"] { width: 100%; min-width: 0; }
    .st-key-classifier_header h1 { font-size: clamp(1.4rem, 4vw, 2.5rem); }
    [data-testid="stMetricValue"] { font-variant-numeric: tabular-nums; }
    </style>''',
    unsafe_allow_html=True,
)


@st.cache_resource
def load_model():
    return FrozenClassifier()


def widget_key(mode, column):
    return f'{mode}_{column}'


def set_manual_values(values):
    st.session_state.measurements = dict(values)
    for field in INDICATORS:
        for column in field.columns:
            st.session_state[widget_key('number', column)] = values.get(column)
            st.session_state[widget_key('slider', column)] = values.get(column, field.default)


def update_slot(column, mode, default):
    value = st.session_state[widget_key(mode, column)]
    st.session_state.measurements[column] = value
    if mode == 'number':
        st.session_state[widget_key('slider', column)] = default if value is None else value
    else:
        st.session_state[widget_key('number', column)] = value


def remember_input_method():
    st.session_state.entry_selection = st.session_state.input_method


def format_class_probability(probability):
    if probability > 0.9999:
        return '>99.99%'
    if probability < 0.0001:
        return '<0.01%'
    return f'{probability:.2%}'


def render_class_guide(words):
    with st.expander(words['profiles_title']):
        st.caption(words['profiles_context'])
        st.markdown('\n\n'.join(f"**{label}** {words['profiles'][label]}" for label in CLASSES))


def render_inputs(language, classifier):
    words = TEXT[language]
    st.session_state.setdefault('measurements', {})
    st.subheader(words['inputs'])
    choice, demo, clear = st.columns([1.2, 1.4, 1], vertical_alignment='bottom')
    example_class = choice.selectbox(words['demo_class'], CLASSES, index=1, key='demo_trajectory_class')
    demo.button(words['demo'], on_click=set_manual_values,
                args=(classifier.synthetic_example(example_class),), width='stretch')
    clear.button(words['clear'], on_click=set_manual_values, args=({},), width='stretch')
    st.caption(words['input_tip'])

    measurements = st.session_state.measurements
    for field in INDICATORS:
        label = indicator_label(field, language)
        count = sum(measurements.get(column) not in (None, '') for column in field.columns)
        with st.expander(label, expanded=field.name == 'msi'):
            st.caption(words['filled'].format(label=label, count=count, total=field.windows))
            for start in range(0, field.windows, 2):
                slots = st.columns(2)
                for index, column in enumerate(field.columns[start:start + 2], start):
                    with slots[index - start]:
                        window = field.window(index)
                        current = measurements.get(column)
                        number_key = widget_key('number', column)
                        if number_key not in st.session_state:
                            st.session_state[number_key] = current
                        st.number_input(window, min_value=0.0, value=None, step=field.step,
                                        format='%.3f', key=number_key, on_change=update_slot,
                                        args=(column, 'number', field.default), placeholder=words['blank'])
                        position = field.default if current is None else current
                        slider_key = widget_key('slider', column)
                        if slider_key not in st.session_state:
                            st.session_state[slider_key] = position
                        st.slider(
                            words['slider_label'].format(label=label, window=window),
                            min_value=min(field.slider_minimum, position),
                            max_value=max(field.slider_maximum, position), value=None,
                            step=field.step, key=slider_key,
                            on_change=update_slot, args=(column, 'slider', field.default),
                            label_visibility='collapsed',
                        )


def render_single_result(language, classifier):
    words = TEXT[language]
    with st.container(border=True):
        st.subheader(words['result'])
        try:
            values = parse_observations(st.session_state.measurements, language)
            counts = observation_counts(values)
            deficient = missing_requirements(counts, language)
            if deficient:
                st.info(words['waiting'])
                for field, count in zip(INDICATORS, counts, strict=True):
                    progress = words['counts'].format(
                        label=indicator_label(field, language), count=count, minimum=field.minimum
                    )
                    st.progress(float(min(count / field.minimum, 1.0)),
                                text=progress)
                return
            probs = classifier.probabilities(values[None, :])[0]
        except ValueError as exc:
            st.warning(str(exc))
            return
        st.metric(words['class'], CLASSES[int(probs.argmax())])
        for label, prob in zip(CLASSES, probs, strict=True):
            st.progress(float(prob), text=f'{label} · {format_class_probability(prob)}')
        st.caption(words['probabilities'].format(count=int(np.sum(counts))))


def render_upload(language, classifier):
    words = TEXT[language]
    st.subheader(words['upload_title'])
    st.caption(words['upload_tip'])
    st.download_button(words['template'], template_csv(), file_name='trajectory_template.csv', mime='text/csv')
    uploaded = st.file_uploader(words['uploader'], type=('csv', 'xlsx'), key='window_upload')
    if uploaded is None:
        return
    try:
        frame = read_upload(uploaded.name, uploaded.getvalue(), language)
        results = score_upload(frame, classifier, language)
    except ValueError as exc:
        st.error(str(exc))
        return
    completed = int((results['status'] == words['scored']).sum())
    metrics = st.columns(3)
    metrics[0].metric(words['rows'], len(results))
    metrics[1].metric(words['scored'], completed)
    metrics[2].metric(words['review'], len(results) - completed)
    columns = {key: words[key] for key in ('source_row', 'case_id', 'status', 'details')}
    columns['most_likely_class'] = words['class']
    columns.update({
        f'p_{label.lower()}': st.column_config.NumberColumn(
            words['probability'].format(label=label), format='percent',
        )
        for label in CLASSES
    })
    st.dataframe(
        results,
        hide_index=True,
        width='stretch',
        column_config=columns,
    )
    st.caption(words['table_rounding'])
    st.download_button(words['download'], result_csv(results),
                       file_name='trajectory_classifications.csv', mime='text/csv')


heading, language_choice = st.container(key='classifier_header').columns([5, 1])
languages = {'en': 'English', 'zh': '中文'}
language = language_choice.selectbox(
    'Language', tuple(languages), format_func=languages.__getitem__, key='app_language'
)
words = TEXT[language]
heading.title(words['title'])
st.caption(words['summary'])
st.markdown(words['requirements'])
with st.expander(words['window_guide']):
    st.markdown(words['window_instructions'])

modes = ('direct', 'upload')
st.session_state.setdefault('entry_selection', 'direct')
mode = st.radio(words['mode'], modes, index=modes.index(st.session_state.entry_selection),
                format_func=words.__getitem__, horizontal=True, key='input_method',
                on_change=remember_input_method)
classifier = load_model()
if mode == 'upload':
    render_upload(language, classifier)
    render_class_guide(words)
else:
    left, right = st.columns([3, 2], gap='large')
    with left:
        render_inputs(language, classifier)
    with right:
        render_single_result(language, classifier)
        render_class_guide(words)
