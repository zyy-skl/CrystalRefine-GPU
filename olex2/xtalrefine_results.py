"""Read the exact final statistics written by the refinement engine to RES."""
import math
import re

PARAMETERS = {
    'R1_gt': 'last_R1', 'wR_ref': 'last_wR2', 'GOOF': 'goof',
    'Peak': 'max_peak', 'Hole': 'max_hole',
    'Shift_max': 'max_shift_over_esd',
}
REQUIRED = ('R1_all', 'R1_gt', 'wR_ref', 'GOOF',
            'Reflections_all', 'Reflections_gt', 'Parameters')
OPTIONAL = ('Peak', 'Hole', 'Shift_max', 'Shift_mean', 'Shift_max_signed',
            'Shift_site_max', 'Shift_u_max', 'Shift_u_signed',
            'Extinction', 'Extinction_su', 'Twin_components',
            'Flack_x', 'Flack_su', 'Flack_joint', 'Flack_quotients',
            'Flack_classical_x', 'Flack_classical_su',
            'Hooft_y', 'Hooft_su',
            'Hooft_pairs', 'Hooft_P2_true', 'Hooft_P2_false',
            'Hooft_P3_true', 'Hooft_P3_false', 'Hooft_P3_twin')
TEXT_OPTIONAL = ('Shift_max_param', 'Shift_max_atom', 'Shift_max_cause',
                 'Shift_site_atom', 'Shift_u_atom')
NATIVE_NUMERIC = REQUIRED + OPTIONAL


def format_with_su(value, su):
    """Match the engine/CIF two significant digit uncertainty formatting."""
    if value is None or su is None or not math.isfinite(value) or not math.isfinite(su):
        return None
    if su <= 1e-12:
        return format(value, '.12g')
    decimals = max(0, min(12, 1 - int(math.floor(math.log10(su)))))
    return ('%.*f(%d)' % (decimals, value, int(math.floor(su * 10**decimals + 0.5))))


def read(path):
    with open(path, 'r', encoding='utf-8-sig') as stream:
        text = stream.read()
    # Only the engine's final footer is authoritative. Old REMs in the input
    # and rounded per-cycle/log values must never override the final results.
    marker = 'REM +++ Tabular Listing of Refinement Information +++'
    if marker not in text or not re.search(r'^REM Refined with (?:XtalRefine|CrystalRefine-GPU)\b', text, re.M):
        raise ValueError('No XtalRefine result statistics in ' + path)
    footer = text.rsplit(marker, 1)[1]
    raw = dict(re.findall(r'^\s*REM\s+(\w+)\s*=\s*([^\r\n]+)', footer, re.M))
    values = {}
    for key in REQUIRED + OPTIONAL:
        try:
            number = float(raw.get(key, 'nan'))
        except ValueError:
            number = float('nan')
        if not math.isfinite(number):
            if key in REQUIRED:
                raise ValueError('Missing or invalid result statistic: ' + key)
            number = None
        values[key] = number
    for key in TEXT_OPTIONAL:
        txt = raw.get(key)
        if txt is not None:
            txt = txt.strip()
        values[key] = txt if txt and txt.lower() != 'n/a' else None
    return values


def native_info(values):
    # Missing shift or map statistics explicitly clear the previous run's data.
    return ';'.join(key + '=' + ('n/a' if values.get(key) is None else format(values[key], '.14g'))
                    for key in sorted(NATIVE_NUMERIC))
