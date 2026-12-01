from pathlib import Path
import sys

# Community Cloud starts the script from the repository root.
APP_DIR = str(Path(__file__).resolve().parent)
if APP_DIR not in sys.path:
    sys.path.insert(0, APP_DIR)

import numpy as np
import streamlit as st

from batch_input import read_upload, result_csv, score_upload, template_csv
from classifier import CLASSES, COLUMNS, INDICATORS, FrozenClassifier, missing_requirements, observation_counts, parse_observations


st.set_page_config(page_title='脓毒症轨迹分型', layout='wide')
st.markdown(
    '''<style>
    .block-container {max-width: 76rem; padding-top: 2.2rem; padding-bottom: 2.5rem;}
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
    for column in COLUMNS:
        for mode in ('number', 'slider'):
            st.session_state.pop(widget_key(mode, column), None)


def update_slot(column, mode):
    st.session_state.measurements[column] = st.session_state[widget_key(mode, column)]
    other = 'slider' if mode == 'number' else 'number'
    st.session_state.pop(widget_key(other, column), None)


def clear_slot(column):
    st.session_state.measurements.pop(column, None)
    for mode in ('number', 'slider'):
        st.session_state.pop(widget_key(mode, column), None)


def render_inputs(mode, classifier):
    st.session_state.setdefault('measurements', {})
    bar = st.columns([2, 1, 1])
    with bar[0]:
        st.subheader('时间窗数据')
    with bar[1]:
        st.button('载入模拟示例', on_click=set_manual_values, args=(classifier.synthetic_example(),), width='stretch')
    with bar[2]:
        st.button('清空录入', on_click=set_manual_values, args=({},), width='stretch')
    if mode == 'slider':
        st.caption('拖动后即录入。滑块停在初始值时，可以点「采用」把它计作已填。')
    else:
        st.caption('按窗填写汇总值，缺测的格子留空。电解质单位为 mmol/L。')

    measurements = st.session_state.measurements
    for field in INDICATORS:
        count = sum(measurements.get(column) not in (None, '') for column in field.columns)
        with st.expander(f'{field.label}　{count}/{field.windows} 已填', expanded=field.name == 'msi'):
            for start in range(0, field.windows, 4):
                slots = st.columns(4)
                for offset, column in enumerate(field.columns[start:start + 4]):
                    with slots[offset]:
                        title = field.window(start + offset)
                        current = measurements.get(column)
                        key = widget_key(mode, column)
                        if mode == 'number':
                            if key not in st.session_state:
                                st.session_state[key] = current
                            st.number_input(title, min_value=0.0, value=None, step=field.step,
                                            format='%.3f', key=key, on_change=update_slot,
                                            args=(column, mode), placeholder='缺测可留空')
                        else:
                            position = field.default if current is None else current
                            st.slider(title, min_value=min(field.slider_minimum, position),
                                      max_value=max(field.slider_maximum, position), value=position,
                                      step=field.step, key=key, on_change=update_slot, args=(column, mode))
                            if current is None:
                                st.button('采用', key=f'use_{column}', on_click=update_slot,
                                          args=(column, mode), help=f'录入 {field.label} {title} 的当前值')
                            else:
                                st.button('清除此窗', key=f'clear_{column}', on_click=clear_slot, args=(column,))


def render_single_result(classifier):
    with st.container(border=True):
        st.subheader('分型结果')
        try:
            values = parse_observations(st.session_state.measurements)
            counts = observation_counts(values)
            deficient = missing_requirements(counts)
            if deficient:
                st.info('达到各指标的窗口数要求后，结果会自动出现。')
                for field, count in zip(INDICATORS, counts, strict=True):
                    st.progress(float(min(count / field.minimum, 1.0)),
                                text=f'{field.label}　已填 {count} 窗，至少 {field.minimum} 窗')
                return
            probs = classifier.probabilities(values[None, :])[0]
        except ValueError as exc:
            st.warning(str(exc))
            return
        st.metric('最可能的轨迹类别', CLASSES[int(probs.argmax())])
        for label, prob in zip(CLASSES, probs, strict=True):
            st.progress(float(prob), text=f'{label}　{prob:.2%}')
        st.caption(f'按冻结模型计算的类别归属概率 · 共 {int(np.sum(counts))} 个有效时间窗值')


def render_upload(classifier):
    st.subheader('表格导入')
    st.caption('每行一例。CSV 或 XLSX 第一行用模板列名，空格代表缺测。Excel 读取第一个工作表。')
    st.download_button('下载 CSV 模板', template_csv(), file_name='trajectory_template.csv', mime='text/csv')
    uploaded = st.file_uploader('上传去标识化的时间窗汇总表', type=('csv', 'xlsx'))
    if uploaded is None:
        return
    try:
        frame = read_upload(uploaded.name, uploaded.getvalue())
        results = score_upload(frame, classifier)
    except ValueError as exc:
        st.error(str(exc))
        return
    completed = int((results['status'] == '已分型').sum())
    metrics = st.columns(3)
    metrics[0].metric('读取行数', len(results))
    metrics[1].metric('已分型', completed)
    metrics[2].metric('待补或核对', len(results) - completed)
    st.dataframe(
        results,
        hide_index=True,
        width='stretch',
        column_config={
            'source_row': '原表行号', 'case_id': '病例代号', 'status': '状态', 'most_likely_class': '最可能类别',
            'p_c1': st.column_config.NumberColumn('C1 概率', format='percent'),
            'p_c2': st.column_config.NumberColumn('C2 概率', format='percent'),
            'p_c3': st.column_config.NumberColumn('C3 概率', format='percent'), 'details': '待核对项',
        },
    )
    st.download_button('下载分型结果 CSV', result_csv(results), file_name='trajectory_classifications.csv', mime='text/csv')


st.title('脓毒症 24 小时轨迹分型')
st.caption('研究用分类工具 · 使用起病后前 24 小时的 MSI 和四种电解质，估计 C1、C2、C3 的归属概率。')
st.markdown('**分型要求**　MSI 至少 9 个两小时窗，钠、钾、氯和碳酸氢盐各至少 2 个六小时窗。')
with st.expander('时间窗数值怎么取？'):
    st.markdown(
        '- 原研究纳入可观察至起病后 24 小时的成人 ICU 脓毒症患者，期间未接受肾脏替代治疗。\n'
        '- MSI 为每小时的心率除以平均动脉压。每个两小时窗取最大的小时 MSI。\n'
        '- 每种电解质取六小时窗内可用测量值的中位数，单位为 mmol/L。\n'
        '- `msi_m1` 至 `msi_m12` 对应 0–2 至 22–24 小时。各电解质的 `t1` 至 `t4` 对应 0–6、6–12、12–18、18–24 小时。'
    )

mode = st.radio('录入方式', ['手动填写', '拖动滑块', '上传表格'], horizontal=True, key='entry_mode')
classifier = load_model()
if mode == '上传表格':
    render_upload(classifier)
else:
    left, right = st.columns([3, 2], gap='large')
    with left:
        render_inputs('number' if mode == '手动填写' else 'slider', classifier)
    with right:
        render_single_result(classifier)
